#include "read_hmm.hpp"

#include "HmmerProfile.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/common/vector/list_vector.hpp"
#include "duckdb/common/vector/struct_vector.hpp"

#include <algorithm>
#include <optional>
#include <string_view>
#include <vector>

namespace duckdb {

namespace {

namespace hmmer = miint::hmmer;

enum Column : idx_t {
	NAME,
	ACCESSION,
	DESCRIPTION,
	LENGTH,
	ALPHABET,
	FORMAT,
	MAX_INSTANCE_LENGTH,
	SEQUENCE_COUNT,
	EFFECTIVE_SEQUENCE_COUNT,
	CHECKSUM,
	GATHERING_THRESHOLD_SEQUENCE,
	GATHERING_THRESHOLD_DOMAIN,
	TRUSTED_CUTOFF_SEQUENCE,
	TRUSTED_CUTOFF_DOMAIN,
	NOISE_CUTOFF_SEQUENCE,
	NOISE_CUTOFF_DOMAIN,
	CONSENSUS,
	MSV_MU,
	MSV_LAMBDA,
	VITERBI_MU,
	VITERBI_LAMBDA,
	FORWARD_TAU,
	FORWARD_LAMBDA,
	MATCH_EMISSIONS,
	INSERT_EMISSIONS,
	TRANSITIONS,
	NODE0_INSERT_EMISSIONS,
	NODE0_TRANSITIONS,
	COMPOSITION,
	ALIGNMENT_MAP,
	REFERENCE_ANNOTATION,
	MODEL_MASK,
	CONSENSUS_STRUCTURE,
	COLUMN_COUNT
};

struct ColumnSpec {
	const char *name;
	LogicalType type;
};

// One node's transitions: a field per HMMER transition, in HMMER's order.
LogicalType TransitionsType() {
	child_list_t<LogicalType> fields;
	for (const char *name : {"mm", "mi", "md", "im", "ii", "dm", "dd"}) {
		fields.emplace_back(name, LogicalType::FLOAT);
	}
	return LogicalType::STRUCT(std::move(fields));
}

// In Column's order.
const ColumnSpec *Columns() {
	static const ColumnSpec columns[] = {
	    {"hmm_name", LogicalType::VARCHAR},
	    {"hmm_accession", LogicalType::VARCHAR},
	    {"hmm_description", LogicalType::VARCHAR},
	    {"hmm_length", LogicalType::BIGINT},
	    {"alphabet", LogicalType::VARCHAR},
	    {"format", LogicalType::VARCHAR},
	    {"max_instance_length", LogicalType::BIGINT},
	    {"sequence_count", LogicalType::BIGINT},
	    {"effective_sequence_count", LogicalType::FLOAT},
	    {"checksum", LogicalType::UINTEGER},
	    {"gathering_threshold_sequence", LogicalType::FLOAT},
	    {"gathering_threshold_domain", LogicalType::FLOAT},
	    {"trusted_cutoff_sequence", LogicalType::FLOAT},
	    {"trusted_cutoff_domain", LogicalType::FLOAT},
	    {"noise_cutoff_sequence", LogicalType::FLOAT},
	    {"noise_cutoff_domain", LogicalType::FLOAT},
	    {"consensus", LogicalType::VARCHAR},
	    {"msv_mu", LogicalType::FLOAT},
	    {"msv_lambda", LogicalType::FLOAT},
	    {"viterbi_mu", LogicalType::FLOAT},
	    {"viterbi_lambda", LogicalType::FLOAT},
	    {"forward_tau", LogicalType::FLOAT},
	    {"forward_lambda", LogicalType::FLOAT},
	    {"match_emissions", LogicalType::LIST(LogicalType::LIST(LogicalType::FLOAT))},
	    {"insert_emissions", LogicalType::LIST(LogicalType::LIST(LogicalType::FLOAT))},
	    {"transitions", LogicalType::LIST(TransitionsType())},
	    {"node0_insert_emissions", LogicalType::LIST(LogicalType::FLOAT)},
	    {"node0_transitions", TransitionsType()},
	    {"composition", LogicalType::LIST(LogicalType::FLOAT)},
	    {"alignment_map", LogicalType::LIST(LogicalType::INTEGER)},
	    {"reference_annotation", LogicalType::VARCHAR},
	    {"model_mask", LogicalType::VARCHAR},
	    {"consensus_structure", LogicalType::VARCHAR},
	};
	static_assert(sizeof(columns) / sizeof(columns[0]) == COLUMN_COUNT, "one ColumnSpec per Column");
	return columns;
}

void SetOptionalString(Vector &vec, idx_t row, const std::optional<std::string> &value) {
	if (!value) {
		FlatVector::ValidityMutable(vec).SetInvalid(row);
		return;
	}
	SetString(vec, row, *value);
}

template <class T>
void SetNumber(Vector &vec, idx_t row, const std::optional<T> &value) {
	if (!value) {
		FlatVector::ValidityMutable(vec).SetInvalid(row);
		return;
	}
	FlatVector::GetDataMutable<T>(vec)[row] = *value;
}

// Row <row> of a list column: <values>, appended to the list's child.
template <class T>
void SetList(Vector &vec, idx_t row, const std::vector<T> &values) {
	const idx_t offset = ListVector::GetListSize(vec);
	ListVector::Reserve(vec, offset + values.size());
	auto data = FlatVector::GetDataMutable<T>(ListVector::GetChildMutable(vec));
	std::copy(values.begin(), values.end(), data + offset);
	ListVector::SetListSize(vec, offset + values.size());
	FlatVector::GetDataMutable<list_entry_t>(vec)[row] = list_entry_t(offset, values.size());
}

template <class T>
void SetOptionalList(Vector &vec, idx_t row, const std::optional<std::vector<T>> &values) {
	if (!values) {
		FlatVector::ValidityMutable(vec).SetInvalid(row);
		return;
	}
	SetList(vec, row, *values);
}

// Row <row> of a list-of-lists column: one inner list of <width> values per
// node, from <values>, which holds the nodes' values one node after another.
void SetNodeLists(Vector &vec, idx_t row, const std::vector<float> &values, idx_t width) {
	const idx_t nodes = width == 0 ? 0 : values.size() / width;
	const idx_t node_offset = ListVector::GetListSize(vec);
	ListVector::Reserve(vec, node_offset + nodes);
	auto &node_lists = ListVector::GetChildMutable(vec);
	const idx_t value_offset = ListVector::GetListSize(node_lists);
	ListVector::Reserve(node_lists, value_offset + values.size());

	auto entries = FlatVector::GetDataMutable<list_entry_t>(node_lists);
	auto data = FlatVector::GetDataMutable<float>(ListVector::GetChildMutable(node_lists));
	std::copy(values.begin(), values.end(), data + value_offset);
	for (idx_t k = 0; k < nodes; k++) {
		entries[node_offset + k] = list_entry_t(value_offset + k * width, width);
	}
	ListVector::SetListSize(node_lists, value_offset + values.size());
	ListVector::SetListSize(vec, node_offset + nodes);
	FlatVector::GetDataMutable<list_entry_t>(vec)[row] = list_entry_t(node_offset, nodes);
}

// Entry <at> of a transitions STRUCT vector.
void SetTransitions(Vector &vec, idx_t at, const hmmer::NodeTransitions &t) {
	auto &fields = StructVector::GetEntries(vec);
	const float values[] = {t.mm, t.mi, t.md, t.im, t.ii, t.dm, t.dd};
	for (idx_t field = 0; field < fields.size(); field++) {
		FlatVector::GetDataMutable<float>(fields[field])[at] = values[field];
	}
}

void SetTransitionsList(Vector &vec, idx_t row, const std::vector<hmmer::NodeTransitions> &transitions) {
	const idx_t offset = ListVector::GetListSize(vec);
	ListVector::Reserve(vec, offset + transitions.size());
	auto &nodes = ListVector::GetChildMutable(vec);
	for (idx_t k = 0; k < transitions.size(); k++) {
		SetTransitions(nodes, offset + k, transitions[k]);
	}
	ListVector::SetListSize(vec, offset + transitions.size());
	FlatVector::GetDataMutable<list_entry_t>(vec)[row] = list_entry_t(offset, transitions.size());
}

void WriteRow(DataChunk &output, idx_t row, const hmmer::ProfileHeader &h) {
	auto &out = output.data;
	SetString(out[NAME], row, h.name);
	SetOptionalString(out[ACCESSION], row, h.accession);
	SetOptionalString(out[DESCRIPTION], row, h.description);
	FlatVector::GetDataMutable<int64_t>(out[LENGTH])[row] = h.length;
	SetString(out[ALPHABET], row, h.alphabet);
	SetString(out[FORMAT], row, h.format);
	SetNumber(out[MAX_INSTANCE_LENGTH], row, h.max_instance_length);
	SetNumber(out[SEQUENCE_COUNT], row, h.sequence_count);
	SetNumber(out[EFFECTIVE_SEQUENCE_COUNT], row, h.effective_sequence_count);
	SetNumber(out[CHECKSUM], row, h.checksum);
	SetNumber(out[GATHERING_THRESHOLD_SEQUENCE], row, h.gathering_threshold_sequence);
	SetNumber(out[GATHERING_THRESHOLD_DOMAIN], row, h.gathering_threshold_domain);
	SetNumber(out[TRUSTED_CUTOFF_SEQUENCE], row, h.trusted_cutoff_sequence);
	SetNumber(out[TRUSTED_CUTOFF_DOMAIN], row, h.trusted_cutoff_domain);
	SetNumber(out[NOISE_CUTOFF_SEQUENCE], row, h.noise_cutoff_sequence);
	SetNumber(out[NOISE_CUTOFF_DOMAIN], row, h.noise_cutoff_domain);
	SetString(out[CONSENSUS], row, h.consensus);
	SetNumber(out[MSV_MU], row, h.msv_mu);
	SetNumber(out[MSV_LAMBDA], row, h.msv_lambda);
	SetNumber(out[VITERBI_MU], row, h.viterbi_mu);
	SetNumber(out[VITERBI_LAMBDA], row, h.viterbi_lambda);
	SetNumber(out[FORWARD_TAU], row, h.forward_tau);
	SetNumber(out[FORWARD_LAMBDA], row, h.forward_lambda);
	const auto width = static_cast<idx_t>(h.alphabet_size);
	SetNodeLists(out[MATCH_EMISSIONS], row, h.match_emissions, width);
	SetNodeLists(out[INSERT_EMISSIONS], row, h.insert_emissions, width);
	SetTransitionsList(out[TRANSITIONS], row, h.transitions);
	SetList(out[NODE0_INSERT_EMISSIONS], row, h.node0_insert_emissions);
	SetTransitions(out[NODE0_TRANSITIONS], row, h.node0_transitions);
	SetOptionalList(out[COMPOSITION], row, h.composition);
	SetOptionalList(out[ALIGNMENT_MAP], row, h.alignment_map);
	SetOptionalString(out[REFERENCE_ANNOTATION], row, h.reference_annotation);
	SetOptionalString(out[MODEL_MASK], row, h.model_mask);
	SetOptionalString(out[CONSENSUS_STRUCTURE], row, h.consensus_structure);
}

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
	const ColumnSpec *columns = Columns();
	for (idx_t i = 0; i < COLUMN_COUNT; i++) {
		names.emplace_back(columns[i].name);
		return_types.emplace_back(columns[i].type);
	}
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
// one file's rows only, so the filepath column is constant.
void ReadHmmTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &data = data_p.bind_data->Cast<LineScanData>();
	auto &global = data_p.global_state->Cast<LineScanGlobalState>();
	auto &local = data_p.local_state->Cast<LocalState>();

	idx_t row = 0;
	idx_t chunk_bytes = 0;
	std::string chunk_path = local.file ? local.file->path : std::string();

	auto read_model = [&]() {
		local.models_read++;
		hmmer::ProfileHeader header;
		try {
			header = hmmer::ParseProfile(local.record);
		} catch (const hmmer::ProfileParseError &e) {
			const uint64_t line = local.record_start + static_cast<uint64_t>(e.Line()) - 1;
			throw InvalidInputException(data.function_name + ": " + local.file->path + ": model " +
			                            std::to_string(local.models_read) + " (line " + std::to_string(line) +
			                            "): " + e.what());
		}
		WriteRow(output, row, header);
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
			chunk_path = local.file->path;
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
	if (data.include_filepath && row > 0) {
		SetResultVectorFilepath(output.data[output.ColumnCount() - 1], chunk_path);
	}
	output.SetChildCardinality(row);
}

void ReadHmmTableFunction::Register(ExtensionLoader &loader) {
	auto function = MakeLineScanFunction("read_hmm", Execute, Bind, InitLocal);
	function.cardinality = ReadHmmCardinality;
	loader.RegisterFunction(function);
}

} // namespace duckdb
