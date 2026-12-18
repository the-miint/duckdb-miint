#include "search_sequences_hmmsearch.hpp"

#include "HmmerModel.hpp"
#include "HmmerSearch.hpp"
#include "function_reference.hpp"
#include "hmmer_table_common.hpp"
#include "id_column_utils.hpp"
#include "miint_named_parameter.hpp"
#include "sequence_table_reader.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/vector/flat_vector.hpp"

#include <algorithm>
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace duckdb {

namespace {

using hmmer_table::Parameter;
using miint::hmmer::DomainHit;
using miint::hmmer::Model;
using miint::hmmer::RangeWork;

constexpr const char *FN = "search_sequences_hmmsearch";

// The output's columns; read_id's type is the sequences table's.
struct OutputColumn {
	const char *name;
	LogicalType type;
};
std::vector<OutputColumn> OutputColumns(const LogicalType &read_id_type) {
	return {
	    {"hmm_name", LogicalType::VARCHAR},
	    {"hmm_accession", LogicalType::VARCHAR},
	    {"read_id", read_id_type},
	    {"sequence_bit_score", LogicalType::DOUBLE},
	    {"sequence_bias", LogicalType::DOUBLE},
	    {"sequence_log_pvalue", LogicalType::DOUBLE},
	    {"sequence_pvalue", LogicalType::DOUBLE},
	    {"sequence_evalue", LogicalType::DOUBLE},
	    {"sequence_included", LogicalType::BOOLEAN},
	    {"domain_count", LogicalType::INTEGER},
	    {"domain_index", LogicalType::INTEGER},
	    {"domain_bit_score", LogicalType::DOUBLE},
	    {"domain_bias", LogicalType::DOUBLE},
	    {"domain_log_pvalue", LogicalType::DOUBLE},
	    {"domain_pvalue", LogicalType::DOUBLE},
	    {"domain_i_evalue", LogicalType::DOUBLE},
	    {"domain_c_evalue", LogicalType::DOUBLE},
	    {"domain_reported", LogicalType::BOOLEAN},
	    {"domain_included", LogicalType::BOOLEAN},
	    {"domain_mean_posterior", LogicalType::DOUBLE},
	    {"hmm_start", LogicalType::BIGINT},
	    {"hmm_stop", LogicalType::BIGINT},
	    {"position", LogicalType::BIGINT},
	    {"stop_position", LogicalType::BIGINT},
	    {"envelope_position", LogicalType::BIGINT},
	    {"envelope_stop_position", LogicalType::BIGINT},
	};
}

struct BindData : public TableFunctionData {
	std::string sequences;
	std::string models;
	SequenceTableSchema schema;
	miint::hmmer::SearchOptions options;
};

struct GlobalState : public GlobalTableFunctionState {
	// Null when the models table has no rows: nothing is searched, and the
	// sequences are not read.
	std::unique_ptr<miint::hmmer::SearchModels> models;
	std::unique_ptr<QuerySequenceStream> stream;

	// As hmmsearch, the search knows Z and domZ only once every sequence is
	// searched. Each task hands its rows here when the sequences run out; once
	// all have, the scan thresholds them and outputs them all.
	hmmer_table::SearchTasks tasks;
	std::vector<DomainHit> hits;
	std::vector<std::string> read_ids; // by DomainHit::sequence

	// The scan's own; it runs on one thread.
	bool thresholded = false;
	idx_t emitted = 0;
};

miint::hmmer::SearchOptions ParseOptions(TableFunctionBindInput &input) {
	miint::hmmer::SearchOptions options;
	const auto real = [&input](const char *name, std::optional<double> &out) {
		if (const Value *value = Parameter(FN, input, name)) {
			out = value->GetValue<double>();
		}
	};
	const auto boolean = [&input](const char *name, std::optional<bool> &out) {
		if (const Value *value = Parameter(FN, input, name)) {
			out = value->GetValue<bool>();
		}
	};
	real("z", options.z);
	real("domain_z", options.domain_z);
	if (const Value *value = Parameter(FN, input, "seed")) {
		options.seed = value->GetValue<int32_t>();
	}
	real("max_evalue", options.max_evalue);
	real("min_bit_score", options.min_bit_score);
	real("include_max_evalue", options.include_max_evalue);
	real("include_min_bit_score", options.include_min_bit_score);
	if (const Value *value = Parameter(FN, input, "cutoff")) {
		options.cutoff = hmmer_table::ParseCutoff(FN, *value);
	}
	boolean("max_sensitivity", options.max_sensitivity);
	real("msv_threshold", options.msv_threshold);
	real("viterbi_threshold", options.viterbi_threshold);
	real("forward_threshold", options.forward_threshold);
	boolean("bias_filter", options.bias_filter);
	boolean("null2", options.null2);
	try {
		miint::hmmer::CheckSearchOptions(options);
	} catch (const std::invalid_argument &e) {
		throw BinderException("%s: %s", FN, e.what());
	}
	return options;
}

// Searches batches of sequences until they run out, or another task fails,
// keeping this task's rows and the read_id of each sequence they are of.
void SearchUntilDone(ClientContext &context, GlobalState &gstate, miint::hmmer::Searcher &searcher,
                     std::vector<DomainHit> &hits, std::vector<std::string> &read_ids) {
	// Before each model too: against many models, one sequence takes seconds.
	const std::function<void()> check = [&context] {
		context.InterruptCheck();
	};
	while (true) {
		auto batch = gstate.stream->FetchSubBatch();
		if (batch.empty()) {
			return;
		}
		for (idx_t s = 0; s < batch.size(); s++) {
			context.BlockingInterruptCheck();
			if (gstate.tasks.failed) {
				return;
			}
			// The stream gives a NULL sequence2 as empty.
			if (batch.is_paired && !batch.sequences2[s].empty()) {
				throw InvalidInputException("%s: sequence '%s' has a sequence2; a search takes one sequence per row",
				                            FN, batch.read_ids[s]);
			}
			const size_t before = hits.size();
			try {
				searcher.Search(batch.sequences1[s], read_ids.size(), hits, check);
			} catch (const miint::hmmer::SequenceError &e) {
				throw InvalidInputException("%s: sequence '%s' %s", FN, batch.read_ids[s], e.what());
			} catch (const Exception &) {
				throw; // the check's: a cancel or the deadline, not the sequence's
			} catch (const std::runtime_error &e) {
				throw InvalidInputException("%s: sequence '%s': %s", FN, batch.read_ids[s], e.what());
			}
			if (hits.size() > before) {
				read_ids.push_back(std::move(batch.read_ids[s]));
			}
		}
	}
}

// A task's rows, and the read_id of each sequence they are of.
struct TaskRows {
	std::vector<DomainHit> hits;
	std::vector<std::string> read_ids;
};

// One of the search's tasks: searches until the sequences run out, then hands
// its rows to the search.
class HmmsearchTask : public hmmer_table::SearchTask<TaskRows> {
public:
	HmmsearchTask(ClientContext &context, GlobalState &gstate)
	    : hmmer_table::SearchTask<TaskRows>(gstate.tasks), context(context), gstate(gstate) {
	}

private:
	TaskRows Search() override {
		miint::hmmer::Searcher searcher(*gstate.models);
		TaskRows rows;
		SearchUntilDone(context, gstate, searcher, rows.hits, rows.read_ids);
		return rows;
	}

	void HandOver(TaskRows &rows) override {
		const auto offset = static_cast<uint64_t>(gstate.read_ids.size());
		for (auto &hit : rows.hits) {
			hit.sequence += offset;
			gstate.hits.push_back(std::move(hit));
		}
		for (auto &read_id : rows.read_ids) {
			gstate.read_ids.push_back(std::move(read_id));
		}
	}

	ClientContext &context;
	GlobalState &gstate;
};

} // namespace

unique_ptr<FunctionData> SearchSequencesHmmsearchTableFunction::Bind(ClientContext &context,
                                                                     TableFunctionBindInput &input,
                                                                     vector<LogicalType> &return_types,
                                                                     vector<Identifier> &names) {
	auto data = make_uniq<BindData>();
	data->sequences = hmmer_table::RelationName(FN, input, 0, "sequences");
	data->models = hmmer_table::RelationName(FN, input, 1, "models");

	// read_id and sequence1 are searched; sequence2 is read only to refuse a
	// row that has one.
	data->schema = ValidateSequenceTableSchema(context, data->sequences, /*allow_bigint=*/true);
	data->schema.has_qual1 = false;
	data->schema.has_qual2 = false;

	hmmer_table::CheckModelsTable(FN, context, data->models, hmmer_table::ModelColumns::HMMSEARCH);

	data->options = ParseOptions(input);

	vector<string> column_names;
	for (const auto &column : OutputColumns(data->schema.id_type)) {
		column_names.push_back(column.name);
		return_types.push_back(column.type);
	}
	names = StringsToIdentifiers(column_names);
	return std::move(data);
}

unique_ptr<GlobalTableFunctionState> SearchSequencesHmmsearchTableFunction::InitGlobal(ClientContext &context,
                                                                                       TableFunctionInitInput &input) {
	auto &bind = input.bind_data->Cast<BindData>();
	auto gstate = make_uniq<GlobalState>();

	std::vector<Model> models = hmmer_table::ReadModels(FN, context, bind.models, hmmer_table::ModelColumns::HMMSEARCH);
	if (models.empty()) {
		return std::move(gstate);
	}
	const idx_t model_count = models.size();
	try {
		gstate->models = make_uniq<miint::hmmer::SearchModels>(
		    std::move(models), bind.options,
		    [&context](size_t n, const RangeWork &work) { hmmer_table::ForEachItem(context, n, work); });
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: models table '%s': %s", FN, bind.models, e.what());
	}
	// A batch is a task's unit of work. With many models, a sequence is much
	// work, so batches are smaller and still spread over the tasks.
	const idx_t batch_size = std::max<idx_t>(1, STANDARD_VECTOR_SIZE / model_count);
	gstate->stream = make_uniq<QuerySequenceStream>(context, bind.sequences, bind.schema, batch_size);
	return std::move(gstate);
}

void SearchSequencesHmmsearchTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p,
                                                    DataChunk &output) {
	auto &bind = data_p.bind_data->Cast<BindData>();
	auto &gstate = data_p.global_state->Cast<GlobalState>();
	if (!gstate.models) {
		output.SetChildCardinality(0);
		return;
	}

	if (hmmer_table::StartSearchTasks(context, data_p, gstate.tasks,
	                                  [&] { return make_uniq<HmmsearchTask>(context, gstate); })) {
		return;
	}
	if (!gstate.thresholded) {
		hmmer_table::CheckSearched(FN, gstate.tasks);
		gstate.models->Threshold(gstate.stream->RowsDelivered(), gstate.hits);
		gstate.thresholded = true;
	}

	const idx_t count = std::min<idx_t>(STANDARD_VECTOR_SIZE, gstate.hits.size() - gstate.emitted);
	const LogicalType &read_id_type = bind.schema.id_type;
	auto score = [&output](idx_t column) {
		return FlatVector::GetDataMutable<double>(output.data[column]);
	};
	auto integer = [&output](idx_t column) {
		return FlatVector::GetDataMutable<int32_t>(output.data[column]);
	};
	auto bigint = [&output](idx_t column) {
		return FlatVector::GetDataMutable<int64_t>(output.data[column]);
	};
	for (idx_t row = 0; row < count; row++) {
		const DomainHit &hit = gstate.hits[gstate.emitted + row];
		SetResultTextCell(output.data[0], row, gstate.models->Name(hit.model));
		const char *accession = gstate.models->Accession(hit.model);
		SetResultTextCell(output.data[1], row,
		                  accession ? std::optional<std::string_view>(accession) : std::optional<std::string_view>());
		EmitIdCell(output.data[2], row, gstate.read_ids[hit.sequence], read_id_type);
		score(3)[row] = hit.sequence_bit_score;
		score(4)[row] = hit.sequence_bias;
		score(5)[row] = hit.sequence_log_pvalue;
		score(6)[row] = hit.sequence_pvalue;
		score(7)[row] = hit.sequence_evalue;
		FlatVector::GetDataMutable<bool>(output.data[8])[row] = hit.sequence_included;
		integer(9)[row] = hit.domain_count;
		integer(10)[row] = hit.domain_index;
		score(11)[row] = hit.domain_bit_score;
		score(12)[row] = hit.domain_bias;
		score(13)[row] = hit.domain_log_pvalue;
		score(14)[row] = hit.domain_pvalue;
		score(15)[row] = hit.domain_i_evalue;
		score(16)[row] = hit.domain_c_evalue;
		FlatVector::GetDataMutable<bool>(output.data[17])[row] = hit.domain_reported;
		FlatVector::GetDataMutable<bool>(output.data[18])[row] = hit.domain_included;
		score(19)[row] = hit.domain_mean_posterior;
		bigint(20)[row] = hit.hmm_start;
		bigint(21)[row] = hit.hmm_stop;
		bigint(22)[row] = hit.position;
		bigint(23)[row] = hit.stop_position;
		bigint(24)[row] = hit.envelope_position;
		bigint(25)[row] = hit.envelope_stop_position;
	}
	gstate.emitted += count;
	output.SetChildCardinality(count);
}

TableFunction SearchSequencesHmmsearchTableFunction::GetFunction() {
	TableFunction tf("search_sequences_hmmsearch", {LogicalType::VARCHAR, LogicalType::VARCHAR}, Execute, Bind,
	                 InitGlobal);
	tf.GetSignature().GetParameter(0).SetName("sequences");
	tf.GetSignature().GetParameter(1).SetName("models");
	AddNamedParameter(tf, "z", LogicalType::DOUBLE);
	AddNamedParameter(tf, "domain_z", LogicalType::DOUBLE);
	AddNamedParameter(tf, "seed", LogicalType::INTEGER);
	AddNamedParameter(tf, "max_evalue", LogicalType::DOUBLE);
	AddNamedParameter(tf, "min_bit_score", LogicalType::DOUBLE);
	AddNamedParameter(tf, "include_max_evalue", LogicalType::DOUBLE);
	AddNamedParameter(tf, "include_min_bit_score", LogicalType::DOUBLE);
	AddNamedParameter(tf, "cutoff", LogicalType::VARCHAR);
	AddNamedParameter(tf, "max_sensitivity", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "msv_threshold", LogicalType::DOUBLE);
	AddNamedParameter(tf, "viterbi_threshold", LogicalType::DOUBLE);
	AddNamedParameter(tf, "forward_threshold", LogicalType::DOUBLE);
	AddNamedParameter(tf, "bias_filter", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "null2", LogicalType::BOOLEAN);
	return tf;
}

void SearchSequencesHmmsearchTableFunction::Register(ExtensionLoader &loader) {
	::miint::reference::Register(loader, GetFunction());
}

} // namespace duckdb
