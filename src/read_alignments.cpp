#include "read_alignments.hpp"
#include "catalog_utils.hpp"
#include "reference_table_reader.hpp"
#include "remote_file_helper.hpp"
#include "table_function_common.hpp"
#include "SAMReader.hpp"
#include "SAMRecord.hpp"
#include "duckdb/catalog/catalog.hpp"
#include "duckdb/catalog/catalog_entry/table_catalog_entry.hpp"
#include "duckdb/catalog/catalog_entry/view_catalog_entry.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/common/vector_size.hpp"
#include "duckdb/parser/parsed_data/create_table_function_info.hpp"
#include "function_reference.hpp"
#include "miint_named_parameter.hpp"

namespace duckdb {

unique_ptr<FunctionData> ReadAlignmentsTableFunction::Bind(ClientContext &context, TableFunctionBindInput &input,
                                                           vector<LogicalType> &return_types,
                                                           vector<Identifier> &names) {
	FileSystem &fs = FileSystem::GetFileSystem(context);

	std::vector<std::string> sam_paths;
	// The name the query called, read_alignments or read_sam, for the errors below.
	const std::string function_name = input.table_function.GetName().GetIdentifierName();

	if (input.inputs[0].IsNull()) {
		throw InvalidInputException(function_name + ": first argument cannot be NULL");
	}
	// Handle VARCHAR (single path, potentially a glob) or VARCHAR[] (array of literal paths)
	if (input.inputs[0].type().id() == LogicalTypeId::VARCHAR) {
		// Single string - could be a glob pattern
		sam_paths = ExpandGlobPattern(fs, context, input.inputs[0].ToString());
	} else if (input.inputs[0].type().id() == LogicalTypeId::LIST) {
		sam_paths = ExpandPathList(fs, input.inputs[0], function_name);
	} else {
		throw InvalidInputException(function_name + ": first argument must be VARCHAR or VARCHAR[]");
	}

	// Check if any path is stdin
	bool has_stdin = false;
	for (const auto &path : sam_paths) {
		if (IsStdinPath(path)) {
			has_stdin = true;
			break;
		}
	}

	// Error if stdin is used with multiple files
	if (has_stdin && sam_paths.size() > 1) {
		throw InvalidInputException("Cannot use stdin (/dev/stdin or -) with multiple files");
	}

	// Validate all files exist (skip stdin and remote paths)
	for (const auto &path : sam_paths) {
		if (!IsStdinPath(path) && !miint::RemoteFileHelper::IsRemotePath(path) && !fs.FileExists(path)) {
			throw IOException("File not found: " + path);
		}
	}

	// Parse reference_lengths parameter (optional VARCHAR - table name)
	std::optional<std::string> reference_lengths_table;
	auto ref_param = input.named_parameters.find("reference_lengths");
	if (ref_param != input.named_parameters.end() && !ref_param->second.IsNull()) {
		const auto &table_value = ref_param->second;

		if (table_value.type().id() != LogicalTypeId::VARCHAR) {
			throw InvalidInputException("reference_lengths must be a VARCHAR (table name)");
		}

		reference_lengths_table = table_value.ToString();
		RejectCTERelationName(input, reference_lengths_table.value());

		// Validate table or view exists (use TABLE_ENTRY lookup which returns either)
		EntryLookupInfo lookup_info(CatalogType::TABLE_ENTRY,
		                            QualifiedName(Identifier(reference_lengths_table.value())), QueryErrorContext());
		auto entry = Catalog::GetEntry(context, lookup_info, OnEntryNotFound::RETURN_NULL);
		if (!entry) {
			throw InvalidInputException("Table or view '%s' does not exist", reference_lengths_table.value());
		}
		if (entry->type != CatalogType::TABLE_ENTRY && entry->type != CatalogType::VIEW_ENTRY) {
			throw InvalidInputException("'%s' is not a table or view", reference_lengths_table.value());
		}
	}

	// Parse include_filepath parameter (optional BOOLEAN, default false)
	bool include_filepath = false;
	auto fp_param = input.named_parameters.find("include_filepath");
	if (fp_param != input.named_parameters.end() && !fp_param->second.IsNull()) {
		include_filepath = fp_param->second.GetValue<bool>();
	}

	// Parse include_seq_qual parameter (optional BOOLEAN, default false)
	bool include_seq_qual = false;
	auto seq_param = input.named_parameters.find("include_seq_qual");
	if (seq_param != input.named_parameters.end() && !seq_param->second.IsNull()) {
		include_seq_qual = seq_param->second.GetValue<bool>();
	}

	uint64_t max_batch_bytes = ParseMaxBatchBytesParameter(input.named_parameters);

	ScanBatchIndex::KeepForSeveralFiles(input.table_function, sam_paths.size());

	auto data = duckdb::make_uniq<Data>(sam_paths, reference_lengths_table, include_filepath, include_seq_qual,
	                                    max_batch_bytes);
	for (auto &name : data->names) {
		names.emplace_back(name);
	}
	for (auto &type : data->types) {
		return_types.emplace_back(type);
	}
	return data;
}

unique_ptr<GlobalTableFunctionState> ReadAlignmentsTableFunction::InitGlobal(ClientContext &context,
                                                                             TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<Data>();
	auto &fs = FileSystem::GetFileSystem(context);

	// Read reference table if provided
	std::optional<std::unordered_map<std::string, uint64_t>> reference_lengths;
	if (data.reference_lengths_table.has_value()) {
		reference_lengths = ReadReferenceTable(context, data.reference_lengths_table.value());
	}

	// Check if reading from stdin (single file that is a stdin path)
	bool reading_from_stdin = (data.sam_paths.size() == 1 && IsStdinPath(data.sam_paths[0]));

	// For local files, pre-check header consistency (cheap — kernel caches the file).
	// For remote files, skip the probe to avoid a double HTTP request.
	// Remote files are validated during SAMReader construction instead.
	if (!reading_from_stdin) {
		bool first_file_has_header = false;
		for (size_t i = 0; i < data.sam_paths.size(); i++) {
			const auto &path = data.sam_paths[i];
			if (miint::RemoteFileHelper::IsRemotePath(path)) {
				continue; // Validated at SAMReader construction time
			}

			auto test_fp = miint::sam_open_through(fs, path);
			if (!test_fp) {
				throw IOException("Failed to open SAM file: " + path);
			}
			miint::SAMHeaderPtr test_hdr(sam_hdr_read(test_fp.get()));
			bool has_header = (test_hdr && test_hdr->n_targets > 0);

			if (i == 0) {
				first_file_has_header = has_header;

				if (!has_header && !reference_lengths.has_value()) {
					throw IOException("File lacks a header, and no reference information provided");
				}
				if (has_header && reference_lengths.has_value()) {
					const htsFormat *fmt = hts_get_format(test_fp.get());
					const char *format_name = (fmt && fmt->format == bam) ? "BAM" : "SAM";
					throw IOException(std::string(format_name) +
					                  " file has header, but reference_lengths parameter was provided");
				}
			} else {
				if (has_header != first_file_has_header) {
					if (first_file_has_header) {
						throw IOException("Inconsistent headers across files: '" + data.sam_paths[0] +
						                  "' has header, '" + data.sam_paths[i] + "' does not");
					} else {
						throw IOException("Inconsistent headers across files: '" + data.sam_paths[0] +
						                  "' lacks header, '" + data.sam_paths[i] + "' has header");
					}
				}
			}
		}
	}

	return duckdb::make_uniq<GlobalState>(data.sam_paths, fs, reference_lengths, data.include_seq_qual);
}

unique_ptr<LocalTableFunctionState> ReadAlignmentsTableFunction::InitLocal(ExecutionContext &context,
                                                                           TableFunctionInitInput &input,
                                                                           GlobalTableFunctionState *global_state) {
	return duckdb::make_uniq<LocalState>();
}

void ReadAlignmentsTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind_data = data_p.bind_data->Cast<Data>();
	auto &global_state = data_p.global_state->Cast<GlobalState>();
	auto &local_state = data_p.local_state->Cast<LocalState>();

	miint::SAMRecordBatch batch;
	std::string current_filepath;

	// Loop until we get data or run out of files
	while (true) {
		// If this thread doesn't have a file, claim one
		if (!local_state.has_file) {
			{
				lock_guard<mutex> lock(global_state.lock);

				// Check if all files exhausted
				if (global_state.next_file_idx >= global_state.filepaths.size()) {
					output.SetChildCardinality(0);
					return;
				}

				// Claim next available file index
				local_state.current_file_idx = global_state.next_file_idx;
				global_state.next_file_idx++;
				local_state.has_file = true;
				local_state.file_chunks = 0;
			} // Lock released before I/O

			// Open reader without holding the lock — safe because this thread
			// has exclusive ownership of the claimed file index, and readers is
			// sized once, in GlobalState's constructor
			global_state.OpenReader(local_state.current_file_idx);
		}

		// Read from claimed file (no lock needed - exclusive access)
		batch =
		    global_state.readers[local_state.current_file_idx]->read(STANDARD_VECTOR_SIZE, bind_data.max_batch_bytes);
		current_filepath = global_state.filepaths[local_state.current_file_idx];

		// If this file is exhausted, release it and try to claim another
		if (batch.empty()) {
			local_state.has_file = false;
			continue;
		}

		// Got data, break out of loop
		break;
	}

	// Files are claimed in increasing order, and a chunk never spans two, as ScanBatchIndex requires.
	local_state.batch_index =
	    ScanBatchIndex::Index(local_state.current_file_idx, local_state.file_chunks++, global_state.batch_stride);

	// Set result vectors by directly copying from SOA batch
	size_t field_idx = 0;
	SetResultVectorString(output.data[field_idx++], batch.read_ids);
	SetResultVectorUInt16(output.data[field_idx++], batch.flags);
	SetResultVectorString(output.data[field_idx++], batch.references);
	SetResultVectorInt64(output.data[field_idx++], batch.positions);
	SetResultVectorInt64(output.data[field_idx++], batch.stop_positions);
	SetResultVectorUInt8(output.data[field_idx++], batch.mapqs);
	SetResultVectorString(output.data[field_idx++], batch.cigars);
	SetResultVectorString(output.data[field_idx++], batch.mate_references);
	SetResultVectorInt64(output.data[field_idx++], batch.mate_positions);
	SetResultVectorInt64(output.data[field_idx++], batch.template_lengths);
	SetResultVectorInt64Nullable(output.data[field_idx++], batch.tag_as_values, batch.tag_as_valid);
	SetResultVectorInt64Nullable(output.data[field_idx++], batch.tag_xs_values, batch.tag_xs_valid);
	SetResultVectorInt64Nullable(output.data[field_idx++], batch.tag_ys_values, batch.tag_ys_valid);
	SetResultVectorInt64Nullable(output.data[field_idx++], batch.tag_xn_values, batch.tag_xn_valid);
	SetResultVectorInt64Nullable(output.data[field_idx++], batch.tag_xm_values, batch.tag_xm_valid);
	SetResultVectorInt64Nullable(output.data[field_idx++], batch.tag_xo_values, batch.tag_xo_valid);
	SetResultVectorInt64Nullable(output.data[field_idx++], batch.tag_xg_values, batch.tag_xg_valid);
	SetResultVectorInt64Nullable(output.data[field_idx++], batch.tag_nm_values, batch.tag_nm_valid);
	SetResultVectorStringNullable(output.data[field_idx++], batch.tag_yt_values);
	SetResultVectorStringNullable(output.data[field_idx++], batch.tag_md_values);
	SetResultVectorStringNullable(output.data[field_idx++], batch.tag_sa_values);

	// Set SEQUENCE and QUAL columns if requested
	if (bind_data.include_seq_qual) {
		SetResultVectorString(output.data[field_idx++], batch.sequences);
		SetResultVectorListUInt8(output.data[field_idx++], batch.quals, 33);
	}

	// Set filepath column if requested
	if (bind_data.include_filepath) {
		SetResultVectorFilepath(output.data[field_idx++], current_filepath);
	}

	output.SetChildCardinality(batch.size());
}

OperatorPartitionData ReadAlignmentsTableFunction::GetPartitionData(ClientContext &context,
                                                                    TableFunctionGetPartitionInput &input) {
	return ScanBatchIndex::PartitionData(input, input.local_state->Cast<LocalState>().batch_index);
}

TableFunction ReadAlignmentsTableFunction::GetFunction() {
	auto tf = TableFunction("read_alignments", {LogicalType::ANY}, Execute, Bind, InitGlobal, InitLocal);
	tf.GetSignature().GetParameter(0).SetName("filename");
	AddNamedParameter(tf, "reference_lengths", LogicalType::ANY);
	AddNamedParameter(tf, "include_filepath", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "include_seq_qual", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "max_batch_bytes", LogicalType::VARCHAR);
	tf.get_partition_data = GetPartitionData;
	return tf;
}

void ReadAlignmentsTableFunction::Register(ExtensionLoader &loader) {
	CreateTableFunctionInfo info(GetFunction());
	info.on_conflict = OnCreateConflict::ALTER_ON_CONFLICT;
	::miint::reference::Describe(info);
	loader.RegisterFunction(std::move(info));

	// Register backward compatibility alias: the same function under its older name, documented by the same fragment
	auto read_sam_alias = GetFunction();
	read_sam_alias.name = "read_sam";
	CreateTableFunctionInfo alias_info(std::move(read_sam_alias));
	alias_info.on_conflict = OnCreateConflict::ALTER_ON_CONFLICT;
	::miint::reference::Describe(alias_info);
	loader.RegisterFunction(std::move(alias_info));
}

}; // namespace duckdb
