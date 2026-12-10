#pragma once

#include "scan_batch_index.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/file_system.hpp"
#include "duckdb/common/mutex.hpp"
#include "duckdb/common/vector_size.hpp"
#include "duckdb/function/table_function.hpp"

#include <memory>
#include <string>
#include <vector>

namespace duckdb {

// The bind and scan shared by read_mzml, read_mzxml and read_mzml_chromatograms. Each file is read start to end by one
// thread, several files in parallel, files are claimed in increasing order, and a chunk never holds two files'
// records. In a scan of several files each chunk gets a batch index (ScanBatchIndex), so an order-keeping consumer of
// them runs in parallel too.

// A chunk closes before the record whose arrays would take it past this many bytes, 16 a peak or point (ArrayBytes),
// so profile-mode spectra are not held 2,048 at a time; a record past it alone makes a chunk of one.
constexpr uint64_t MASS_SPEC_MAX_CHUNK_BYTES = 64 * 1024 * 1024;

// The table function's bind: the files named by its first argument (a path, a glob or a list of them), none of them
// stdin, each local one existing, and `include_filepath`. `Data` is the reader's bind data, built from those and
// holding its columns' names and types.
template <typename Data>
unique_ptr<FunctionData> BindMassSpec(ClientContext &context, TableFunctionBindInput &input,
                                      vector<LogicalType> &return_types, vector<Identifier> &names) {
	auto &fs = FileSystem::GetFileSystem(context);
	const std::string function_name = input.table_function.GetName().GetIdentifierName();
	auto file_paths = ExpandFilePathsNoStdin(fs, context, input.inputs[0], function_name);
	ScanBatchIndex::KeepForSeveralFiles(input.table_function, file_paths.size());
	bool include_filepath = ParseIncludeFilepathParameter(input.named_parameters);

	auto data = make_uniq<Data>(file_paths, include_filepath);
	for (auto &name : data->names) {
		names.emplace_back(name);
	}
	for (auto &type : data->types) {
		return_types.emplace_back(type);
	}
	return std::move(data);
}

// `Reader` is miint::MzMLReader or miint::MzXMLReader. A finished file's reader is kept until the scan ends (#262).
template <typename Reader>
struct MassSpecGlobalState : public GlobalTableFunctionState {
	mutex lock;
	std::vector<std::unique_ptr<Reader>> readers;
	std::vector<std::string> filepaths;
	size_t next_file_idx = 0;
	idx_t batch_stride;
	FileSystem &fs;

	MassSpecGlobalState(const std::vector<std::string> &paths, FileSystem &fs)
	    : readers(paths.size()), filepaths(paths), batch_stride(ScanBatchIndex::Stride(paths.size())), fs(fs) {
	}

	// One thread per file.
	idx_t MaxThreads() const override {
		return MaxValue<idx_t>(filepaths.size(), 1);
	}
};

struct MassSpecLocalState : public LocalTableFunctionState {
	size_t current_file_idx = 0;
	bool has_file = false;
	// The chunks emitted from the file claimed last, and the batch index of the chunk just emitted, which
	// get_partition_data reads after Execute returns it.
	idx_t file_chunks = 0;
	idx_t batch_index = 0;
};

// Fill `output` with the calling thread's next batch: up to STANDARD_VECTOR_SIZE records of the file it is reading,
// capped at MASS_SPEC_MAX_CHUNK_BYTES, with its batch index. A thread with no file, or whose file is finished, claims
// the next file no thread has taken; once every file is taken, `output` is left empty. `read(reader, n, max_bytes)`
// returns a batch of up to n records, capped at max_bytes, empty at the end of the file, and `write(output, batch,
// filepath)` fills `output` from it.
template <typename Reader, typename Read, typename Write>
void ScanMassSpecFiles(TableFunctionInput &data_p, DataChunk &output, Read &&read, Write &&write) {
	auto &global = data_p.global_state->Cast<MassSpecGlobalState<Reader>>();
	auto &local = data_p.local_state->Cast<MassSpecLocalState>();

	while (true) {
		if (!local.has_file) {
			lock_guard<mutex> read_lock(global.lock);

			if (global.next_file_idx >= global.filepaths.size()) {
				output.SetChildCardinality(0);
				return;
			}

			local.current_file_idx = global.next_file_idx;
			global.next_file_idx++;
			local.has_file = true;
			local.file_chunks = 0;
		}

		// Safe without lock: each thread claims an exclusive file index via next_file_idx++
		// under the lock above, so no two threads access the same reader slot.
		auto &reader = global.readers[local.current_file_idx];
		const auto &filepath = global.filepaths[local.current_file_idx];
		if (!reader) {
			reader = std::make_unique<Reader>(global.fs, filepath);
		}

		auto batch = read(*reader, STANDARD_VECTOR_SIZE, MASS_SPEC_MAX_CHUNK_BYTES);
		if (batch.empty()) {
			local.has_file = false;
			continue;
		}

		local.batch_index = ScanBatchIndex::Index(local.current_file_idx, local.file_chunks++, global.batch_stride);
		write(output, batch, filepath);
		return;
	}
}

// The table function's get_partition_data: the batch index of the chunk just emitted.
inline OperatorPartitionData GetMassSpecPartitionData(ClientContext &context, TableFunctionGetPartitionInput &input) {
	return ScanBatchIndex::PartitionData(input, input.local_state->Cast<MassSpecLocalState>().batch_index);
}

} // namespace duckdb
