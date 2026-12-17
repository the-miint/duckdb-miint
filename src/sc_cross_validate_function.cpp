#include "sc_cross_validate_function.hpp"

#include "catalog_utils.hpp"
#include "id_column_utils.hpp"
#include "sc_common.hpp"
#include "unifrac_function_common.hpp"
#include "sc_coo_builder.hpp"
#include "sc_rf_common.hpp"

#include "duckdb/common/string_util.hpp"
#include "duckdb/main/connection.hpp"

#include <algorithm>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "sc.h"
#include "miint_named_parameter.hpp"

namespace duckdb {

namespace {

// Everything shared with fit -- input scanning, validation, forest-parameter
// parsing -- lives in sc_rf_common.
using sc_rf::ApplyDefaults;
using sc_rf::ParseForestParameter;
using sc_rf::RegisterTrainingParameters;
using sc_rf::ResolveTargetColumn;
using sc_rf::ScanTrainingInput;
using sc_rf::ScTrainingInput;
using sc_rf::ValidateForestParameters;

//! q2's `cv` default, and sklearn's for cross_val_score.
constexpr int64_t kDefaultCvFolds = 5;

using sc_rf::kSampleIdColumn;

struct ScCvData : public TableFunctionData, public ScTrainingInput {
	bool classification = false;
	//! `fold_column :=`: the metadata column whose values are the folds; empty
	//! for sc's own (stratified) folds over `params.cv`.
	string fold_column;
	//! sc's thread count, resolved from `threads` at bind.
	int32_t threads = 1;
	sc_rf_params_t params {};
};

struct ScCvGlobalState : public GlobalTableFunctionState {
	std::vector<std::string> sample_ids;
	//! OOF prediction per sample, in sample_ids order. One of the two is filled.
	std::vector<std::string> labels;
	std::vector<double> values;
	//! The targets the folds were scored against, same order. Already read to
	//! hand to sc, so carrying them costs nothing and spares every caller a join
	//! back to the metadata relation to score or plot the result.
	std::vector<std::string> actual_labels;
	std::vector<double> actual_values;
	//! OOF class probabilities, row-major n_samples x n_classes, in `classes`
	//! order. Empty for a regressor. Flat rather than one Value per sample so the
	//! rows are built only as they are emitted.
	std::vector<double> proba;
	size_t n_classes = 0;
	//! Constant for the whole run, so every row repeats them.
	Value classes;
	Value fold_scores;
	double mean_score = 0;
	double std_score = 0;

	size_t cursor = 0;
	bool done_setup = false;
};

//! Fail at bind, not after the scan, when `fold_column` is not a metadata column.
void RequireFoldColumn(Connection &conn, const ScCvData &bind) {
	auto probe = conn.Query("SELECT * FROM " + SQLIdentifier::ToString(bind.metadata_relation) + " LIMIT 0");
	if (probe->HasError()) {
		throw InvalidInputException("%s: metadata relation '%s' could not be read: %s", bind.caller,
		                            bind.metadata_relation, probe->GetError());
	}
	for (const auto &name : probe->GetNames()) {
		if (StringUtil::CIEquals(name.GetIdentifierName(), bind.fold_column)) {
			return;
		}
	}
	throw InvalidInputException("%s: metadata relation '%s' has no column '%s' for fold_column", bind.caller,
	                            bind.metadata_relation, bind.fold_column);
}

unique_ptr<FunctionData> ScCvBind(ClientContext &context, TableFunctionBindInput &input,
                                  vector<LogicalType> &return_types, vector<Identifier> &names, bool classification) {
	auto data = make_uniq<ScCvData>();
	data->caller = classification ? "cross_validate_classifier" : "cross_validate_regressor";
#if defined(__EMSCRIPTEN__) && !defined(__wasm_exception_handling__)
	// Without wasm-native exceptions the Rust glue unwinds through duckdb-wasm's
	// JS invoke_* path, where cross-validation traps or returns wrong scores.
	throw NotImplementedException("%s needs a DuckDB-Wasm build with wasm-native exceptions (wasm_eh), and this one "
	                              "has none",
	                              data->caller);
#endif
	data->classification = classification;
	data->data_relation = input.inputs[0].GetValue<string>();
	data->metadata_relation = input.inputs[1].GetValue<string>();
	RejectCTERelationName(input, data->data_relation);
	RejectCTERelationName(input, data->metadata_relation);
	if (data->data_relation.empty() || data->metadata_relation.empty()) {
		throw InvalidInputException("%s: data and metadata relation names must not be empty", data->caller);
	}

	ApplyDefaults(data->params, classification);
	auto &params = data->params;
	// `n_folds` says what the number is; `cv` is the name q2-sample-classifier,
	// scikit-learn's cross_val_score and sc's C struct use. Both are accepted, and
	// giving both is an error rather than a silent choice.
	bool n_folds_given = false;
	bool cv_given = false;
	params.cv = kDefaultCvFolds;
	int32_t requested_threads = 0;
	for (auto &kv : input.named_parameters) {
		const auto &k = kv.first;
		const auto &v = kv.second;
		miint::RequireNotNull(k.GetIdentifierName(), v, data->caller);
		if (ParseForestParameter(k.GetIdentifierName(), v, classification, data->caller, params)) {
			continue;
		}
		if (k == "target_column") {
			data->target_column = v.GetValue<string>();
		} else if (k == "fold_column") {
			data->fold_column = v.GetValue<string>();
			// Empty would read as "no fold column" everywhere below and silently fall
			// back to sc's stratified folds.
			if (data->fold_column.empty()) {
				throw InvalidInputException("%s: fold_column must name a metadata column", data->caller);
			}
		} else if (k == "n_folds" || k == "cv") {
			(k == "cv" ? cv_given : n_folds_given) = true;
			params.cv = v.GetValue<int64_t>();
			// One fold has nothing to hold out: the model would be scored on the
			// data it was fit on, which is the thing cross-validation exists to
			// avoid.
			if (params.cv < 2) {
				throw InvalidInputException("%s: n_folds must be >= 2 (got %lld)", data->caller, (int64_t)params.cv);
			}
		} else if (k == "parameter_tuning") {
			params.parameter_tuning = v.GetValue<bool>();
		} else if (k == "threads") {
			requested_threads = v.GetValue<int32_t>();
		} else {
			throw InternalException("%s: named parameter '%s' is registered but not read", data->caller, k);
		}
	}
	data->threads = unifrac_internal::ResolveThreadsParameter(context, requested_threads, data->caller);
	if (n_folds_given && cv_given) {
		throw InvalidInputException("%s: pass n_folds or cv, not both -- cv is the q2-sample-classifier (QIIME 2) and "
		                            "scikit-learn spelling of n_folds",
		                            data->caller);
	}
	if (!data->fold_column.empty()) {
		if (n_folds_given || cv_given) {
			throw InvalidInputException("%s: pass n_folds (or cv) or fold_column, not both -- the fold column's "
			                            "values are the folds",
			                            data->caller);
		}
		if (StringUtil::CIEquals(data->fold_column, data->target_column)) {
			throw InvalidInputException("%s: fold_column '%s' is the target column", data->caller, data->fold_column);
		}
		if (StringUtil::CIEquals(data->fold_column, kSampleIdColumn)) {
			throw InvalidInputException("%s: fold_column is '%s', which makes every sample its own fold; give the "
			                            "samples that belong together one fold value",
			                            data->caller, kSampleIdColumn);
		}
		// The tuning search inside each training fold draws sc's stratified folds,
		// which would split the groups the fold column keeps together.
		if (params.parameter_tuning) {
			throw InvalidInputException("%s: pass fold_column or parameter_tuning, not both -- the tuning search's "
			                            "inner folds would split the fold column's groups",
			                            data->caller);
		}
	}
	{
		auto conn = MakeReadOnlyHelperConnection(context);
		if (!data->fold_column.empty()) {
			RequireFoldColumn(conn, *data);
		}
		data->target_column =
		    ResolveTargetColumn(conn, data->metadata_relation, data->target_column, data->caller, data->fold_column);
	}
	ValidateForestParameters(params, data->caller);

	// No model comes out, so there is nothing to name and nothing to store: the
	// per-fold forests exist only to be scored. The prediction column follows the
	// task, exactly as in predict.
	{
		auto conn = MakeReadOnlyHelperConnection(context);
		data->id_types = miint::ProbeIdTypes(conn, data->data_relation, data->caller);
	}
	names = {"sample_id", "prediction", "actual"};
	const auto target_type = classification ? LogicalType::VARCHAR : LogicalType::DOUBLE;
	return_types = {data->id_types.sample_id, target_type, target_type};
	if (classification) {
		// Positional, not a map: probabilities[i] is the probability of classes[i],
		// and `classes` is the same list on every row, so a whole column reads as
		// one matrix. The regressor has no classes to be probable, and the task is
		// fixed by which function was called, so its schema lacks these
		// rather than carrying two always-NULL columns.
		names.push_back("probabilities");
		return_types.push_back(LogicalType::LIST(LogicalType::DOUBLE));
		names.push_back("classes");
		return_types.push_back(LogicalType::LIST(LogicalType::VARCHAR));
	}
	for (const auto &n : {"metric", "mean_score", "std_score", "fold_scores"}) {
		names.push_back(n);
	}
	return_types.push_back(LogicalType::VARCHAR);
	return_types.push_back(LogicalType::DOUBLE);
	return_types.push_back(LogicalType::DOUBLE);
	return_types.push_back(LogicalType::LIST(LogicalType::DOUBLE));
	return std::move(data);
}

//! Each sample's fold from `fold_column`: its distinct values, in the column
//! type's order, are folds 0..k-1. Read before the counts scan, as the targets
//! are, so a NULL or a single fold fails before it.
struct FoldColumn {
	std::unordered_map<std::string, int64_t> fold_of;
	int64_t n_folds = 0;
};

FoldColumn ReadFolds(Connection &conn, const ScCvData &bind) {
	const auto rel = SQLIdentifier::ToString(bind.metadata_relation);
	const auto col = SQLIdentifier::ToString(bind.fold_column);
	auto result = conn.Query(std::string("SELECT ") + kSampleIdColumn + ", " + col +
	                         " IS NULL, dense_rank() OVER (ORDER BY " + col + ") - 1 FROM " + rel);
	if (result->HasError()) {
		throw InvalidInputException("%s: could not read fold_column '%s' from '%s': %s", bind.caller, bind.fold_column,
		                            bind.metadata_relation, result->GetError());
	}
	FoldColumn folds;
	while (auto chunk = result->Fetch()) {
		for (idx_t row = 0; row < chunk->size(); row++) {
			// This read now meets the metadata rows before ScanTargets does, so it
			// refuses a NULL or repeated sample id in ScanTargets' own words.
			const auto id = chunk->data[0].GetValue(row);
			if (id.IsNull()) {
				throw InvalidInputException("%s: NULL in metadata relation '%s' (sample_id and %s must be "
				                            "non-NULL)",
				                            bind.caller, bind.metadata_relation, bind.target_column);
			}
			const auto sample = id.ToString();
			if (chunk->data[1].GetValue(row).GetValue<bool>()) {
				throw InvalidInputException("%s: fold_column '%s' is NULL for sample '%s'", bind.caller,
				                            bind.fold_column, sample);
			}
			const auto fold = chunk->data[2].GetValue(row).GetValue<int64_t>();
			if (!folds.fold_of.emplace(sample, fold).second) {
				throw InvalidInputException(
				    "%s: sample '%s' has more than one %s in metadata relation '%s'; deduplicate it first", bind.caller,
				    sample, bind.target_column, bind.metadata_relation);
			}
			folds.n_folds = std::max(folds.n_folds, fold + 1);
		}
	}
	if (folds.n_folds < 2) {
		throw InvalidInputException("%s: fold_column '%s' has %lld distinct value; cross-validation needs at least 2 "
		                            "folds",
		                            bind.caller, bind.fold_column, (int64_t)folds.n_folds);
	}
	return folds;
}

//! The folds in `sample_ids` order. The target scan required the metadata to
//! hold exactly these samples, but the fold column came from a separate read,
//! and a relation that is not deterministic (a sample, a LIMIT without ORDER BY)
//! can return other rows each time: the fold read must hold the same samples
//! too, or a fold could be empty or uncounted.
std::vector<int64_t> MapFolds(const FoldColumn &read, const ScCvData &bind,
                              const std::vector<std::string> &sample_ids) {
	std::vector<int64_t> folds;
	folds.reserve(sample_ids.size());
	for (const auto &s : sample_ids) {
		const auto it = read.fold_of.find(s);
		if (it == read.fold_of.end()) {
			throw InvalidInputException("%s: sample '%s' was not in '%s' when its fold_column was read; the metadata "
			                            "relation returned different rows on different reads",
			                            bind.caller, s, bind.metadata_relation);
		}
		folds.push_back(it->second);
	}
	if (read.fold_of.size() != sample_ids.size()) {
		throw InvalidInputException("%s: reading fold_column '%s' returned %llu samples but '%s' has %llu; the "
		                            "metadata relation returned different rows on different reads",
		                            bind.caller, bind.fold_column, (uint64_t)read.fold_of.size(), bind.data_relation,
		                            (uint64_t)sample_ids.size());
	}
	return folds;
}

unique_ptr<GlobalTableFunctionState> ScCvInitGlobal(ClientContext &, TableFunctionInitInput &) {
	return make_uniq<ScCvGlobalState>();
}

//! Scan both relations, run the folds, and keep what the rows need.
void RunCrossValidation(ClientContext &context, const ScCvData &bind, ScCvGlobalState &gstate) {
	auto conn = MakeReadOnlyHelperConnection(context);

	FoldColumn fold_read;
	if (!bind.fold_column.empty()) {
		fold_read = ReadFolds(conn, bind);
	}
	miint::OwnedArrowArray targets;
	std::unique_ptr<miint::ScCooTable> table;
	if (bind.classification) {
		table = ScanTrainingInput(context, conn, bind, gstate.actual_labels);
		miint::ExportUtf8(*targets.array(), *targets.schema(), gstate.actual_labels);
	} else {
		table = ScanTrainingInput(context, conn, bind, gstate.actual_values);
		miint::ExportFloat64(*targets.array(), *targets.schema(), gstate.actual_values);
	}
	gstate.sample_ids = table->SampleIds();

	const auto n_samples = gstate.sample_ids.size();
	std::vector<int64_t> folds;
	int64_t n_folds = bind.params.cv;
	if (!bind.fold_column.empty()) {
		folds = MapFolds(fold_read, bind, gstate.sample_ids);
		n_folds = fold_read.n_folds;
	} else if (static_cast<size_t>(bind.params.cv) > n_samples) {
		// Caught here rather than in sc, where the message would name a matrix rather
		// than the relation the user passed.
		throw InvalidInputException("%s: n_folds is %lld but '%s' has only %llu samples; a fold cannot be empty",
		                            bind.caller, (int64_t)bind.params.cv, bind.data_relation, (uint64_t)n_samples);
	}

	miint::ScContext ctx;
	miint::OpenScContext(bind.threads, bind.caller, ctx);

	sc_cv_result_t res {};
	const auto st =
	    folds.empty() ? sc_cross_validate(ctx.ptr, table->get(), targets.array(), targets.schema(), &bind.params, &res)
	                  : sc_cross_validate_folds(ctx.ptr, table->get(), targets.array(), targets.schema(), &bind.params,
	                                            folds.data(), static_cast<int64_t>(folds.size()), &res);
	// Every field, including the probabilities and classes a regressor's rows do
	// not use: unclaimed arrays would leak.
	miint::OwnedArrowArray predictions, proba, classes, fold_scores;
	miint::TakeArray(res.predictions, res.predictions_schema, predictions);
	miint::TakeArray(res.proba, res.proba_schema, proba);
	miint::TakeArray(res.classes, res.classes_schema, classes);
	miint::TakeArray(res.fold_scores, res.fold_scores_schema, fold_scores);
	if (st != SC_OK) {
		miint::ThrowSc(bind.caller, ctx.ptr, st);
	}

	if (bind.classification) {
		gstate.labels = predictions.ReadUtf8("sc_cross_validate predictions");
		// The OOF probability behind each prediction, which is what ROC curves,
		// calibration and "which samples was it least sure about" need. sc aligns
		// the class array to the probability columns; that order is carried into
		// every row rather than re-derived here.
		const auto class_labels = classes.ReadUtf8("sc_cross_validate classes");
		gstate.n_classes = class_labels.size();
		gstate.proba =
		    miint::ReadProbaMatrix(proba, gstate.n_classes, gstate.sample_ids.size(), "sc_cross_validate proba");
		duckdb::vector<Value> class_values;
		class_values.reserve(class_labels.size());
		for (const auto &c : class_labels) {
			class_values.push_back(Value(c));
		}
		gstate.classes = Value::LIST(LogicalType::VARCHAR, std::move(class_values));
	} else {
		gstate.values = predictions.ReadFloat64("sc_cross_validate predictions");
	}
	const auto scores = fold_scores.ReadFloat64("sc_cross_validate fold_scores");
	const auto n_predictions = bind.classification ? gstate.labels.size() : gstate.values.size();
	if (n_predictions != n_samples || scores.size() != static_cast<size_t>(n_folds)) {
		throw InternalException("sc_cross_validate: %llu predictions and %llu fold scores for %llu samples over "
		                        "%lld folds",
		                        (uint64_t)n_predictions, (uint64_t)scores.size(), (uint64_t)n_samples,
		                        (int64_t)n_folds);
	}
	duckdb::vector<Value> fold_values;
	fold_values.reserve(scores.size());
	for (const auto s : scores) {
		fold_values.push_back(Value::DOUBLE(s));
	}
	gstate.fold_scores = Value::LIST(LogicalType::DOUBLE, std::move(fold_values));
	gstate.mean_score = res.mean_score;
	gstate.std_score = res.std_score;
}

void ScCvExecute(ClientContext &context, TableFunctionInput &input, DataChunk &output) {
	auto &gstate = input.global_state->Cast<ScCvGlobalState>();
	const auto &bind = input.bind_data->Cast<ScCvData>();
	if (!gstate.done_setup) {
		gstate.done_setup = true;
		RunCrossValidation(context, bind, gstate);
	}

	const auto metric = bind.classification ? "accuracy" : "mse";
	const size_t total = gstate.sample_ids.size();
	idx_t n = 0;
	while (n < STANDARD_VECTOR_SIZE && gstate.cursor < total) {
		const auto i = gstate.cursor++;
		EmitIdCell(output.data[0], n, gstate.sample_ids[i], bind.id_types.sample_id);
		output.data[1].SetValue(n, bind.classification ? Value(gstate.labels[i]) : Value::DOUBLE(gstate.values[i]));
		output.data[2].SetValue(n, bind.classification ? Value(gstate.actual_labels[i])
		                                               : Value::DOUBLE(gstate.actual_values[i]));
		// The probability columns exist only for a classifier, so everything after
		// them shifts by two.
		idx_t col = 3;
		if (bind.classification) {
			duckdb::vector<Value> row;
			row.reserve(gstate.n_classes);
			for (size_t c = 0; c < gstate.n_classes; c++) {
				row.push_back(Value::DOUBLE(gstate.proba[i * gstate.n_classes + c]));
			}
			output.data[col++].SetValue(n, Value::LIST(LogicalType::DOUBLE, std::move(row)));
			output.data[col++].SetValue(n, gstate.classes);
		}
		output.data[col++].SetValue(n, Value(metric));
		output.data[col++].SetValue(n, Value::DOUBLE(gstate.mean_score));
		output.data[col++].SetValue(n, Value::DOUBLE(gstate.std_score));
		output.data[col].SetValue(n, gstate.fold_scores);
		n++;
	}
	output.SetChildCardinality(n);
}

TableFunction MakeCvFunction(const char *name, table_function_bind_t bind) {
	TableFunction fn(name, {LogicalType::VARCHAR, LogicalType::VARCHAR}, ScCvExecute, bind, ScCvInitGlobal);
	RegisterTrainingParameters(fn);
	AddNamedParameter(fn, "n_folds", LogicalType::BIGINT);
	AddNamedParameter(fn, "cv", LogicalType::BIGINT);
	AddNamedParameter(fn, "fold_column", LogicalType::VARCHAR);
	AddNamedParameter(fn, "parameter_tuning", LogicalType::BOOLEAN);
	return fn;
}

unique_ptr<FunctionData> ScCvClassifierBind(ClientContext &context, TableFunctionBindInput &input,
                                            vector<LogicalType> &return_types, vector<Identifier> &names) {
	return ScCvBind(context, input, return_types, names, /*classification=*/true);
}
unique_ptr<FunctionData> ScCvRegressorBind(ClientContext &context, TableFunctionBindInput &input,
                                           vector<LogicalType> &return_types, vector<Identifier> &names) {
	return ScCvBind(context, input, return_types, names, /*classification=*/false);
}

} // namespace

void ScCrossValidateFunction::Register(ExtensionLoader &loader) {
	loader.RegisterFunction(MakeCvFunction("cross_validate_classifier", ScCvClassifierBind));
	loader.RegisterFunction(MakeCvFunction("cross_validate_regressor", ScCvRegressorBind));
}

} // namespace duckdb
