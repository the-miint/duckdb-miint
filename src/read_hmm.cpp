#include "read_hmm.hpp"
#include "function_reference.hpp"

#include "HmmerProfile.hpp"
#include "hmm_columns.hpp"
#include "table_function_common.hpp"

#include <string_view>

namespace duckdb {

namespace {

namespace hmmer = miint::hmmer;

// The smallest models HMMER ships, of one to six match states (testsuite/M1.hmm, and the
// HMMER2 ecori model in testsuite/i15-hmmconvert.pl), take 1.3 to 1.5 KB, and a Pfam model
// tens of KB, so 1000 bytes a model errs high, as EstimateFileScanCardinality wants.
unique_ptr<NodeStatistics> ReadHmmCardinality(ClientContext &context, const FunctionData *bind_data) {
	constexpr idx_t BYTES_PER_MODEL = 1000;
	return EstimateFileScanCardinality(bind_data->Cast<LineScanData>().file_paths, BYTES_PER_MODEL);
}

} // namespace

unique_ptr<FunctionData> ReadHmmTableFunction::Bind(ClientContext &context, TableFunctionBindInput &input,
                                                    vector<LogicalType> &return_types, vector<Identifier> &names) {
	hmm_columns::Declare(return_types, names);
	return BindLineScan(context, input, names, return_types);
}

unique_ptr<LocalTableFunctionState> ReadHmmTableFunction::InitLocal(ExecutionContext &context,
                                                                    TableFunctionInitInput &input,
                                                                    GlobalTableFunctionState *global_state) {
	return make_uniq<LocalState>();
}

// Each model is a record: its lines from the first that HMMER doesn't skip, which holds its
// format tag, through the next whose first word is "//", which HMMER reads as its end. The blank
// and comment lines before a model are left out, so HMMER's line numbers count from the record's
// first line. Text after the last "//" that isn't blank or comment is a model too: one cut off
// before its "//" then fails in HMMER, as it should, rather than being dropped.
//
// A record is read early when it can't be a model: when its first line holds no format tag
// (HMMER rejects it from that line alone), or when it has outgrown hmmer::MAX_RECORD_BYTES
// (ParseProfile rejects it). Reading on to a "//" would otherwise hold all of a file that isn't
// HMMER's, a FASTA file say, in memory.
//
// As ScanLines does, each thread reads its files one at a time, start to end, and a chunk holds
// one file's rows only, which FinishLineScanChunk relies on.
void ReadHmmTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &data = data_p.bind_data->Cast<LineScanData>();
	auto &global = data_p.global_state->Cast<LineScanGlobalState>();
	auto &local = data_p.local_state->Cast<LocalState>();

	idx_t row = 0;
	idx_t chunk_bytes = 0;

	auto read_model = [&]() {
		local.models_read++;
		hmmer::ProfileHmm model;
		try {
			model = hmmer::ParseProfile(local.record);
		} catch (const hmmer::ProfileParseError &e) {
			const uint64_t line = local.record_start + static_cast<uint64_t>(e.Line()) - 1;
			throw InvalidInputException(data.function_name + ": " + local.file->path + ": model " +
			                            std::to_string(local.models_read) + " (line " + std::to_string(line) +
			                            "): " + e.what());
		}
		hmm_columns::WriteRow(output, row, model);
		row++;
		chunk_bytes += local.record.size();
		local.record.clear();
	};

	while (row < STANDARD_VECTOR_SIZE && chunk_bytes < LINE_SCAN_MAX_CHUNK_BYTES) {
		// One chunk can take seconds without returning to DuckDB, which checks between chunks:
		// HMMER calibrates a HMMER2 model as it reads it, a millisecond or more a model, and a
		// chunk can hold thousands; blank and comment lines can run on across files. So a cancel
		// is noticed on every line, and max_execution_time every 256 lines (InterruptCheck()
		// reads the clock once in 256 calls), a few models at most.
		context.InterruptCheck();
		if (!local.file) {
			if (row > 0 || !ClaimNextFile(context, data, global, local)) {
				break;
			}
			local.record.clear();
			local.models_read = 0;
		}

		std::string_view line;
		if (!local.file->lines.Next(line)) {
			if (!local.record.empty()) {
				read_model();
			}
			local.file.reset();
			continue;
		}
		const auto word = hmmer::FirstWord(line);
		const bool first_line = local.record.empty();
		if (first_line) {
			if (hmmer::IsBlankOrComment(word)) {
				continue;
			}
			local.record_start = local.file->lines.LineNumber();
		}
		local.record.append(line);
		local.record.push_back('\n');
		if ((first_line && !hmmer::IsFormatTag(word)) || hmmer::IsModelEnd(word) ||
		    local.record.size() > hmmer::MAX_RECORD_BYTES) {
			read_model();
		}
	}
	FinishLineScanChunk(data, global, local, output, row);
}

void ReadHmmTableFunction::Register(ExtensionLoader &loader) {
	auto function = MakeLineScanFunction("read_hmm", Execute, Bind, InitLocal);
	function.cardinality = ReadHmmCardinality;
	::miint::reference::Register(loader, std::move(function));
}

} // namespace duckdb
