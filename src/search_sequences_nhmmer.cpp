#include "search_sequences_nhmmer.hpp"

#include "HmmerLongTarget.hpp"
#include "HmmerModel.hpp"
#include "function_reference.hpp"
#include "hmmer_table_common.hpp"
#include "id_column_utils.hpp"
#include "miint_named_parameter.hpp"
#include "sequence_table_reader.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/vector/flat_vector.hpp"

#include <algorithm>
#include <deque>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace duckdb {

namespace {

using hmmer_table::Parameter;
using miint::hmmer::LongTargetHit;
using miint::hmmer::LongTargetOptions;
using miint::hmmer::Model;
using miint::hmmer::RangeWork;
using miint::hmmer::Strand;

constexpr const char *FN = "search_sequences_nhmmer";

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
	    {"bit_score", LogicalType::DOUBLE},
	    {"bias", LogicalType::DOUBLE},
	    {"log_pvalue", LogicalType::DOUBLE},
	    {"pvalue", LogicalType::DOUBLE},
	    {"evalue", LogicalType::DOUBLE},
	    {"included", LogicalType::BOOLEAN},
	    {"mean_posterior", LogicalType::DOUBLE},
	    {"hmm_start", LogicalType::BIGINT},
	    {"hmm_stop", LogicalType::BIGINT},
	    {"position", LogicalType::BIGINT},
	    {"stop_position", LogicalType::BIGINT},
	    {"envelope_position", LogicalType::BIGINT},
	    {"envelope_stop_position", LogicalType::BIGINT},
	    {"strand", LogicalType::VARCHAR},
	};
}

struct BindData : public TableFunctionData {
	std::string sequences;
	std::string models;
	SequenceTableSchema schema;
	LongTargetOptions options;
};

// A target, held until each of its blocks is searched.
struct Target {
	std::string read_id;
	std::string residues;
	uint64_t index; // its place in the order the targets were read
};

// One block of a target.
struct Piece {
	std::shared_ptr<const Target> target;
	size_t block;
};

// A task's unit of work, its pieces searched in turn: one block of a long
// target, so that the tasks share a long target's blocks, or a batch of short
// targets, a block each.
using Unit = std::vector<Piece>;

struct GlobalState : public GlobalTableFunctionState {
	// Null when the models table has no rows: nothing is searched, and the
	// sequences are not read.
	std::unique_ptr<miint::hmmer::LongTargetModels> models;
	std::unique_ptr<QuerySequenceStream> stream;

	// The work no task has taken yet (NextUnit), and the targets read so far.
	std::mutex work_lock;
	std::deque<Unit> units;
	uint64_t targets = 0;  // how many
	uint64_t residues = 0; // their summed length

	// As nhmmer, the search knows N only once every target is searched. Each
	// task hands its rows here when the work runs out; once all have, the scan
	// finishes them and outputs them all.
	hmmer_table::SearchTasks tasks;
	std::vector<LongTargetHit> hits;
	std::unordered_map<uint64_t, std::string> read_ids; // by LongTargetHit::sequence

	// The scan's own; it runs on one thread.
	bool finished = false;
	idx_t emitted = 0;
};

Strand ParseStrand(const Value &value) {
	const std::string strand = StringValue::Get(value);
	if (strand == "both") {
		return Strand::BOTH;
	}
	if (strand == "plus") {
		return Strand::PLUS;
	}
	if (strand == "minus") {
		return Strand::MINUS;
	}
	throw BinderException("%s: strand must be 'both', 'plus' or 'minus' (got '%s')", FN, strand);
}

LongTargetOptions ParseOptions(TableFunctionBindInput &input) {
	LongTargetOptions options;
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
	if (const Value *value = Parameter(FN, input, "strand")) {
		options.strand = ParseStrand(*value);
	}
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
		miint::hmmer::CheckLongTargetOptions(options);
	} catch (const std::invalid_argument &e) {
		throw BinderException("%s: %s", FN, e.what());
	}
	return options;
}

// The next unit of work, or none once every target has been read and every
// unit taken. When no unit is left, reads the next batch of targets, checks
// each, and queues their units, all under the lock: so a task finds no work
// only when no other is about to queue some, and the targets are numbered in
// the order they are read, as nhmmer numbers them. Where hits tie, HMMER's sort
// of a model's hits depends on that order (LongTargetModels::Finish).
std::optional<Unit> NextUnit(GlobalState &gstate) {
	std::lock_guard<std::mutex> guard(gstate.work_lock);
	if (gstate.units.empty()) {
		auto batch = gstate.stream->FetchSubBatch();
		Unit short_targets;
		for (idx_t s = 0; s < batch.size(); s++) {
			// The stream gives a NULL sequence2 as empty.
			if (batch.is_paired && !batch.sequences2[s].empty()) {
				throw InvalidInputException("%s: sequence '%s' has a sequence2; a search takes one sequence per row",
				                            FN, batch.read_ids[s]);
			}
			const size_t length = batch.sequences1[s].size();
			try {
				miint::hmmer::CheckTargetLength(length);
			} catch (const miint::hmmer::SequenceError &e) {
				throw InvalidInputException("%s: sequence '%s' %s", FN, batch.read_ids[s], e.what());
			}
			auto target = std::make_shared<const Target>(
			    Target {std::move(batch.read_ids[s]), std::move(batch.sequences1[s]), gstate.targets++});
			gstate.residues += length;
			const size_t blocks = gstate.models->Blocks(static_cast<int64_t>(length));
			if (blocks == 1) {
				short_targets.push_back({std::move(target), 0});
				continue;
			}
			for (size_t block = 0; block < blocks; block++) {
				gstate.units.push_back({{target, block}});
			}
		}
		if (!short_targets.empty()) {
			gstate.units.push_back(std::move(short_targets));
		}
	}
	if (gstate.units.empty()) {
		return std::nullopt;
	}
	Unit unit = std::move(gstate.units.front());
	gstate.units.pop_front();
	return unit;
}

// A task's rows, and the read_id of each target they are of.
struct TaskRows {
	std::vector<LongTargetHit> hits;
	std::vector<std::pair<uint64_t, std::string>> read_ids; // by target index
};

// One of the search's tasks: searches units until none is left, or another
// task fails, then hands its rows to the search.
class NhmmerTask : public hmmer_table::SearchTask<TaskRows> {
public:
	NhmmerTask(ClientContext &context, GlobalState &gstate)
	    : hmmer_table::SearchTask<TaskRows>(gstate.tasks), context(context), gstate(gstate) {
	}

private:
	TaskRows Search() override {
		miint::hmmer::LongTargetSearcher searcher(*gstate.models);
		TaskRows rows;
		// Before each block: against many models, a block is seconds of work,
		// and a long target is many blocks.
		const std::function<void()> check = [this] {
			context.BlockingInterruptCheck();
		};
		while (!gstate.tasks.failed) {
			std::optional<Unit> unit = NextUnit(gstate);
			if (!unit) {
				break;
			}
			for (const Piece &piece : *unit) {
				if (gstate.tasks.failed) {
					break;
				}
				const Target &target = *piece.target;
				const size_t before = rows.hits.size();
				try {
					searcher.Search(target.residues, target.index, piece.block, rows.hits, check);
				} catch (const miint::hmmer::SequenceError &e) {
					throw InvalidInputException("%s: sequence '%s' %s", FN, target.read_id, e.what());
				} catch (const Exception &) {
					throw; // the check's: a cancel or the deadline, not the target's
				} catch (const std::runtime_error &e) {
					throw InvalidInputException("%s: sequence '%s': %s", FN, target.read_id, e.what());
				}
				if (rows.hits.size() > before) {
					rows.read_ids.emplace_back(target.index, target.read_id);
				}
			}
		}
		return rows;
	}

	void HandOver(TaskRows &rows) override {
		gstate.hits.insert(gstate.hits.end(), rows.hits.begin(), rows.hits.end());
		for (auto &read_id : rows.read_ids) {
			gstate.read_ids.emplace(read_id.first, std::move(read_id.second));
		}
	}

	ClientContext &context;
	GlobalState &gstate;
};

} // namespace

unique_ptr<FunctionData> SearchSequencesNhmmerTableFunction::Bind(ClientContext &context, TableFunctionBindInput &input,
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

	hmmer_table::CheckModelsTable(FN, context, data->models, hmmer_table::ModelColumns::NHMMER);

	data->options = ParseOptions(input);

	vector<string> column_names;
	for (const auto &column : OutputColumns(data->schema.id_type)) {
		column_names.push_back(column.name);
		return_types.push_back(column.type);
	}
	names = StringsToIdentifiers(column_names);
	return std::move(data);
}

unique_ptr<GlobalTableFunctionState> SearchSequencesNhmmerTableFunction::InitGlobal(ClientContext &context,
                                                                                    TableFunctionInitInput &input) {
	auto &bind = input.bind_data->Cast<BindData>();
	auto gstate = make_uniq<GlobalState>();

	std::vector<Model> models = hmmer_table::ReadModels(FN, context, bind.models, hmmer_table::ModelColumns::NHMMER);
	if (models.empty()) {
		return std::move(gstate);
	}
	const idx_t model_count = models.size();
	try {
		gstate->models = make_uniq<miint::hmmer::LongTargetModels>(
		    std::move(models), bind.options,
		    [&context](size_t n, const RangeWork &work) { hmmer_table::ForEachItem(context, n, work); });
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: models table '%s': %s", FN, bind.models, e.what());
	}
	// A batch of short targets is a task's unit of work, at most a block's
	// residues: no more work than a block of a long target, which comes as a
	// batch of its own. With many models, a target is much work, so batches
	// have fewer rows and still spread over the tasks.
	const idx_t batch_size = std::max<idx_t>(1, STANDARD_VECTOR_SIZE / model_count);
	gstate->stream = make_uniq<QuerySequenceStream>(context, bind.sequences, bind.schema, batch_size,
	                                                NumericCast<idx_t>(bind.options.block_length));
	return std::move(gstate);
}

void SearchSequencesNhmmerTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p,
                                                 DataChunk &output) {
	auto &bind = data_p.bind_data->Cast<BindData>();
	auto &gstate = data_p.global_state->Cast<GlobalState>();
	if (!gstate.models) {
		output.SetChildCardinality(0);
		return;
	}

	if (hmmer_table::StartSearchTasks(context, data_p, gstate.tasks,
	                                  [&] { return make_uniq<NhmmerTask>(context, gstate); })) {
		return;
	}
	if (!gstate.finished) {
		hmmer_table::CheckSearched(FN, gstate.tasks);
		gstate.models->Finish(gstate.residues, gstate.hits);
		gstate.finished = true;
	}

	const idx_t count = std::min<idx_t>(STANDARD_VECTOR_SIZE, gstate.hits.size() - gstate.emitted);
	const LogicalType &read_id_type = bind.schema.id_type;
	auto score = [&output](idx_t column) {
		return FlatVector::GetDataMutable<double>(output.data[column]);
	};
	auto bigint = [&output](idx_t column) {
		return FlatVector::GetDataMutable<int64_t>(output.data[column]);
	};
	for (idx_t row = 0; row < count; row++) {
		const LongTargetHit &hit = gstate.hits[gstate.emitted + row];
		SetResultTextCell(output.data[0], row, gstate.models->Name(hit.model));
		const char *accession = gstate.models->Accession(hit.model);
		SetResultTextCell(output.data[1], row,
		                  accession ? std::optional<std::string_view>(accession) : std::optional<std::string_view>());
		EmitIdCell(output.data[2], row, gstate.read_ids.at(hit.sequence), read_id_type);
		score(3)[row] = hit.bit_score;
		score(4)[row] = hit.bias;
		score(5)[row] = hit.log_pvalue;
		score(6)[row] = hit.pvalue;
		score(7)[row] = hit.evalue;
		FlatVector::GetDataMutable<bool>(output.data[8])[row] = hit.included;
		score(9)[row] = hit.mean_posterior;
		bigint(10)[row] = hit.hmm_start;
		bigint(11)[row] = hit.hmm_stop;
		bigint(12)[row] = hit.position;
		bigint(13)[row] = hit.stop_position;
		bigint(14)[row] = hit.envelope_position;
		bigint(15)[row] = hit.envelope_stop_position;
		SetResultTextCell(output.data[16], row, std::string_view(&hit.strand, 1));
	}
	gstate.emitted += count;
	output.SetChildCardinality(count);
}

TableFunction SearchSequencesNhmmerTableFunction::GetFunction() {
	TableFunction tf("search_sequences_nhmmer", {LogicalType::VARCHAR, LogicalType::VARCHAR}, Execute, Bind,
	                 InitGlobal);
	tf.GetSignature().GetParameter(0).SetName("sequences");
	tf.GetSignature().GetParameter(1).SetName("models");
	AddNamedParameter(tf, "z", LogicalType::DOUBLE);
	AddNamedParameter(tf, "strand", LogicalType::VARCHAR);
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

void SearchSequencesNhmmerTableFunction::Register(ExtensionLoader &loader) {
	::miint::reference::Register(loader, GetFunction());
}

} // namespace duckdb
