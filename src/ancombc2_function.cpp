#include "ancombc2.hpp"
#include "ancombc2_function.hpp"

#include "catalog_utils.hpp"
#include "function_reference.hpp"
#include "id_column_utils.hpp"
#include "miint_named_parameter.hpp"
#include "miint_streaming_query.hpp"
#include "unifrac_function_common.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/common/sql_identifier.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/common/types/uuid.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/main/connection.hpp"
#include "duckdb/main/extension/extension_loader.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace duckdb {

namespace {

using miint::ancombc::Design;
using miint::ancombc::Factor;
using miint::ancombc::Options;
using miint::ancombc::PAdjust;
using unifrac_internal::ProbeFeatureTableIdType;
using unifrac_internal::ReadFeatureTable;

constexpr const char *kCaller = "ancombc2";

//! A covariate as bind resolved it: categorical (text, ENUM or BOOLEAN) or numeric.
struct Covariate {
	std::string name;
	bool categorical = false;
	//! An ENUM's levels in declared order; empty for text, ordered by value instead.
	std::vector<std::string> enum_levels;
	LogicalType type;
};

struct Ancombc2BindData : public TableFunctionData {
	std::string counts_relation;
	std::string metadata_relation;
	std::vector<Covariate> covariates;
	Options options;
	LogicalType feature_id_type = LogicalType::VARCHAR;
};

//! One output row.
struct Row {
	std::string feature_id;
	std::string term;
	//! empty with has_level false: no level (the intercept, a numeric covariate)
	std::string level, reference;
	bool has_level = false;
	double log_fc, se, w, p_value, q_value;
	bool significant;
};

struct Ancombc2GlobalState : public GlobalTableFunctionState {
	std::vector<Row> rows;
	idx_t cursor = 0;
	idx_t MaxThreads() const override {
		return 1;
	}
};

PAdjust ParsePAdjust(const std::string &text) {
	const auto m = StringUtil::Lower(text);
	if (m == "holm" || m == "holm-bonferroni") {
		return PAdjust::Holm;
	}
	if (m == "bh" || m == "benjamini-hochberg" || m == "fdr_bh") {
		return PAdjust::BenjaminiHochberg;
	}
	if (m == "bonferroni" || m == "bonf") {
		return PAdjust::Bonferroni;
	}
	if (m == "by" || m == "benjamini-yekutieli" || m == "fdr_by") {
		return PAdjust::BenjaminiYekutieli;
	}
	throw InvalidInputException("%s: p_adjust must be 'holm', 'bh', 'bonferroni' or 'by' (got '%s')", kCaller, text);
}

//! The coding a column of `type` gets; false when it is neither categorical nor numeric.
bool TryResolveCovariate(const std::string &name, const LogicalType &type, Covariate &c) {
	c.name = name;
	c.type = type;
	switch (type.id()) {
	case LogicalTypeId::VARCHAR:
	case LogicalTypeId::BOOLEAN:
		c.categorical = true;
		return true;
	case LogicalTypeId::ENUM:
		c.categorical = true;
		for (idx_t i = 0; i < EnumType::GetSize(type); ++i) {
			c.enum_levels.push_back(EnumType::GetString(type, i).GetString());
		}
		return true;
	default:
		return type.IsNumeric();
	}
}

void RequireIdType(const std::string &relation, const char *column, const LogicalType &type) {
	if (!IsAllowedIdType(type)) {
		throw BinderException("%s: column '%s' of %s must be %s, but it is %s", kCaller, column, relation,
		                      AllowedIdTypeList(), type.ToString());
	}
}

//! The counts are read as text. A feature_id column whose type has changed since bind (a
//! view over a rewritten file, under a prepared statement) can hold text the bound type
//! does not parse; refuse it before the ids are sorted and emitted in that type.
void CheckFeatureIdsParse(const std::vector<std::string> &ids, const LogicalType &type, const std::string &relation) {
	for (const auto &id : ids) {
		bool parses = true;
		if (type.id() == LogicalTypeId::BIGINT) {
			try {
				parses = ::miint::ParseIdAsInt64(id).has_value();
			} catch (const std::exception &) {
				parses = false;
			}
		} else if (type.id() == LogicalTypeId::UUID) {
			hugeint_t value;
			parses = UUID::FromString(id, value);
		}
		if (!parses) {
			throw InvalidInputException("%s: column 'feature_id' of counts relation '%s' was %s when the statement was "
			                            "bound but now holds '%s'; run or prepare it again",
			                            kCaller, relation, type.ToString(), id);
		}
	}
}

Covariate ResolveCovariate(const std::string &name, const LogicalType &type) {
	Covariate c;
	if (!TryResolveCovariate(name, type, c)) {
		throw BinderException("%s: covariate '%s' is %s; it must be VARCHAR, ENUM or BOOLEAN (categorical) or a "
		                      "number (numeric)",
		                      kCaller, name, type.ToString());
	}
	return c;
}

unique_ptr<FunctionData> Ancombc2Bind(ClientContext &context, TableFunctionBindInput &input,
                                      vector<LogicalType> &return_types, vector<Identifier> &names) {
	auto data = make_uniq<Ancombc2BindData>();
	for (idx_t i = 0; i < 2; ++i) {
		if (input.inputs[i].IsNull()) {
			throw BinderException("%s: argument %llu must not be NULL", kCaller, static_cast<uint64_t>(i + 1));
		}
	}
	data->counts_relation = input.inputs[0].GetValue<string>();
	data->metadata_relation = input.inputs[1].GetValue<string>();
	RejectCTERelationName(input, data->counts_relation);
	RejectCTERelationName(input, data->metadata_relation);

	std::vector<std::string> requested;
	bool covariates_given = false;
	for (const auto &kv : input.named_parameters) {
		const auto key = kv.first.GetIdentifierName();
		if (kv.second.IsNull()) {
			throw BinderException("%s: %s must not be NULL", kCaller, key);
		}
		if (key == "covariates") {
			covariates_given = true;
			for (const auto &v : ListValue::GetChildren(kv.second)) {
				if (v.IsNull()) {
					throw BinderException("%s: covariates must not contain NULL", kCaller);
				}
				requested.push_back(v.GetValue<string>());
			}
		} else if (key == "pseudocount") {
			data->options.pseudocount = kv.second.GetValue<double>();
		} else if (key == "p_adjust") {
			data->options.p_adjust = ParsePAdjust(kv.second.GetValue<string>());
		} else if (key == "alpha") {
			data->options.alpha = kv.second.GetValue<double>();
		} else if (key == "var_quantile") {
			data->options.var_quantile = kv.second.GetValue<double>();
		} else if (key == "max_iter") {
			data->options.max_iter = kv.second.GetValue<int32_t>();
		} else if (key == "tol") {
			data->options.tol = kv.second.GetValue<double>();
		}
	}
	try {
		miint::ancombc::ValidateOptions(data->options);
	} catch (const std::invalid_argument &e) {
		throw BinderException("%s: %s", kCaller, e.what());
	}

	// Ids take the id types, as in the other feature-table functions: feature_id comes back
	// in its own type and is ordered by it; sample_id is matched between the relations by
	// its text.
	LogicalType counts_sample_id_type;
	ProbeFeatureTableIdType(context, data->counts_relation, kCaller, &counts_sample_id_type, &data->feature_id_type);
	const std::string counts_named = "counts relation '" + data->counts_relation + "'";
	RequireIdType(counts_named, "feature_id", data->feature_id_type);
	RequireIdType(counts_named, "sample_id", counts_sample_id_type);
	const auto meta_cols = GetTableOrViewColumns(context, data->metadata_relation, "Metadata table");
	if (!HasColumn(meta_cols, "sample_id")) {
		throw BinderException("%s: metadata relation '%s' has no 'sample_id' column", kCaller, data->metadata_relation);
	}
	const auto find = [&](const std::string &name) -> idx_t {
		for (idx_t i = 0; i < meta_cols.names.size(); ++i) {
			if (StringUtil::CIEquals(meta_cols.names[i], name)) {
				return i;
			}
		}
		throw BinderException("%s: metadata relation '%s' has no column '%s'", kCaller, data->metadata_relation, name);
	};
	if (!covariates_given) {
		for (idx_t i = 0; i < meta_cols.names.size(); ++i) {
			if (StringUtil::Lower(meta_cols.names[i]) != "sample_id") {
				requested.push_back(meta_cols.names[i]);
			}
		}
	}
	if (requested.empty()) {
		throw BinderException("%s: the model needs at least one covariate; the metadata has none besides sample_id",
		                      kCaller);
	}
	RequireIdType("metadata relation '" + data->metadata_relation + "'", "sample_id",
	              meta_cols.types[find("sample_id")]);
	std::set<std::string> seen;
	for (const auto &name : requested) {
		const idx_t i = find(name);
		if (StringUtil::Lower(meta_cols.names[i]) == "sample_id") {
			throw BinderException("%s: sample_id cannot be a covariate", kCaller);
		}
		if (!seen.insert(StringUtil::Lower(meta_cols.names[i])).second) {
			throw BinderException("%s: covariate '%s' is listed twice", kCaller, name);
		}
		data->covariates.push_back(ResolveCovariate(meta_cols.names[i], meta_cols.types[i]));
	}

	names = {"feature_id", "term", "level", "reference", "log_fc", "se", "w", "p_value", "q_value", "significant"};
	return_types = {data->feature_id_type, LogicalType::VARCHAR, LogicalType::VARCHAR, LogicalType::VARCHAR,
	                LogicalType::DOUBLE,   LogicalType::DOUBLE,  LogicalType::DOUBLE,  LogicalType::DOUBLE,
	                LogicalType::DOUBLE,   LogicalType::BOOLEAN};
	return std::move(data);
}

//! The metadata: each sample's covariate values, as text (categorical) or DOUBLE.
struct Metadata {
	std::vector<std::string> samples;
	//! [covariate][sample]
	std::vector<std::vector<std::string>> text;
	std::vector<std::vector<double>> number;
};

//! Read once, at execution, streamed. The covariates are read as they are, not cast, so a
//! column whose type no longer gives the coding Bind chose (a view over a rewritten file,
//! under a prepared statement) is refused rather than coded the old way. Unlike
//! ReadWideMetadata, which casts every column to text, skips a NULL sample_id and keeps
//! a NULL value as the level '', a NULL here is an error: '' would be a level of the
//! model, a numeric covariate has no value for NULL, and a sample left out of the
//! metadata must also be left out of the counts.
Metadata ReadMetadata(ClientContext &context, const Ancombc2BindData &data) {
	auto conn = MakeReadOnlyHelperConnection(context);
	std::string sql = "SELECT sample_id::VARCHAR";
	for (const auto &c : data.covariates) {
		sql += ", " + SQLIdentifier::ToString(c.name);
	}
	sql += " FROM " + SQLIdentifier::ToString(data.metadata_relation);
	auto stream = SubmitStream(conn, sql);
	if (stream->HasError()) {
		throw InvalidInputException("%s: metadata relation '%s' could not be read: %s", kCaller, data.metadata_relation,
		                            stream->GetError());
	}
	const size_t k = data.covariates.size();
	const std::string named = "metadata relation '" + data.metadata_relation + "'";
	for (size_t c = 0; c < k; ++c) {
		const auto &bound = data.covariates[c];
		const auto &read_type = stream->GetTypes()[c + 1];
		Covariate now;
		if (!TryResolveCovariate(bound.name, read_type, now) || now.categorical != bound.categorical ||
		    now.enum_levels != bound.enum_levels) {
			// the coding differs only when the type does, so this throws
			CheckBoundType(kCaller, named, bound.name, read_type, bound.type);
			throw InternalException("%s: covariate '%s' is coded differently from Bind's, but its type is the same",
			                        kCaller, bound.name);
		}
	}
	Metadata m;
	m.text.resize(k);
	m.number.resize(k);
	while (auto chunk = stream->Fetch()) {
		if (chunk->size() == 0) {
			break;
		}
		context.InterruptCheck();
		for (idx_t r = 0; r < chunk->size(); ++r) {
			const auto sid = chunk->GetValue(0, r);
			if (sid.IsNull()) {
				throw InvalidInputException("%s: metadata relation '%s' has a NULL sample_id", kCaller,
				                            data.metadata_relation);
			}
			m.samples.push_back(sid.GetValue<string>());
			for (size_t c = 0; c < k; ++c) {
				const auto v = chunk->GetValue(c + 1, r);
				if (v.IsNull()) {
					throw InvalidInputException(
					    "%s: covariate '%s' is NULL for sample '%s'; leave such samples out of both tables", kCaller,
					    data.covariates[c].name, m.samples.back());
				}
				// ToString is the cast to VARCHAR: an ENUM's label, 'true' or 'false'
				if (data.covariates[c].categorical) {
					m.text[c].push_back(v.ToString());
				} else {
					m.number[c].push_back(v.GetValue<double>());
				}
			}
		}
	}
	// A read that fails part-way ends the stream like a finished one; only the error tells.
	if (stream->HasError()) {
		throw InvalidInputException("%s: metadata relation '%s' could not be read: %s", kCaller, data.metadata_relation,
		                            stream->GetError());
	}
	return m;
}

unique_ptr<GlobalTableFunctionState> Ancombc2InitGlobal(ClientContext &context, TableFunctionInitInput &input) {
	const auto &data = input.bind_data->Cast<Ancombc2BindData>();
	auto gstate = make_uniq<Ancombc2GlobalState>();

	const Metadata meta = ReadMetadata(context, data);
	// samples in id order, so the fit does not depend on how the relation was scanned
	std::vector<size_t> order(meta.samples.size());
	for (size_t i = 0; i < order.size(); ++i) {
		order[i] = i;
	}
	std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return meta.samples[a] < meta.samples[b]; });
	std::unordered_map<std::string, size_t> sample_pos;
	for (size_t i = 0; i < order.size(); ++i) {
		if (!sample_pos.emplace(meta.samples[order[i]], i).second) {
			throw InvalidInputException("%s: sample '%s' appears more than once in metadata relation '%s'", kCaller,
			                            meta.samples[order[i]], data.metadata_relation);
		}
	}
	const size_t n = order.size();
	if (n == 0) {
		throw InvalidInputException("%s: metadata relation '%s' has no samples", kCaller, data.metadata_relation);
	}

	// zero cells are left out by the reader, as read_biom leaves them out
	const auto cells = ReadFeatureTable(context, data.counts_relation, kCaller);
	// features in their id type's order, so the fit does not depend on how the relation was
	// scanned: text by its bytes, BIGINT by value
	std::unordered_map<std::string, size_t> feature_pos;
	std::vector<std::string> features;
	for (const auto &cell : cells) {
		if (feature_pos.emplace(cell.feature_id, 0).second) {
			features.push_back(cell.feature_id);
		}
	}
	CheckFeatureIdsParse(features, data.feature_id_type, data.counts_relation);
	SortIdsInTypeOrder(features, data.feature_id_type);
	for (size_t f = 0; f < features.size(); ++f) {
		feature_pos[features[f]] = f;
	}
	if (features.empty()) {
		throw InvalidInputException("%s: counts relation '%s' has no nonzero counts", kCaller, data.counts_relation);
	}
	Eigen::MatrixXd counts =
	    Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(n), static_cast<Eigen::Index>(features.size()));
	std::vector<bool> has_counts(n, false);
	for (const auto &cell : cells) {
		const auto it = sample_pos.find(cell.sample_id);
		if (it == sample_pos.end()) {
			throw InvalidInputException("%s: sample '%s' is in counts relation '%s' but not in metadata relation '%s'",
			                            kCaller, cell.sample_id, data.counts_relation, data.metadata_relation);
		}
		auto &slot =
		    counts(static_cast<Eigen::Index>(it->second), static_cast<Eigen::Index>(feature_pos.at(cell.feature_id)));
		if (slot != 0) {
			throw InvalidInputException("%s: counts relation '%s' has more than one value for sample '%s', "
			                            "feature '%s'",
			                            kCaller, data.counts_relation, cell.sample_id, cell.feature_id);
		}
		slot = cell.count;
		has_counts[it->second] = true;
	}
	for (size_t i = 0; i < n; ++i) {
		if (!has_counts[i]) {
			throw InvalidInputException("%s: sample '%s' has no nonzero counts in counts relation '%s'", kCaller,
			                            meta.samples[order[i]], data.counts_relation);
		}
	}

	// the design: an intercept, then each covariate's columns
	Design design;
	std::vector<std::string> col_term = {"Intercept"}, col_level = {""}, col_reference = {""};
	std::vector<bool> col_has_level = {false};
	std::vector<std::vector<double>> columns = {std::vector<double>(n, 1.0)};
	for (size_t c = 0; c < data.covariates.size(); ++c) {
		const auto &cov = data.covariates[c];
		if (!cov.categorical) {
			std::vector<double> col(n);
			for (size_t i = 0; i < n; ++i) {
				col[i] = meta.number[c][order[i]];
				if (!std::isfinite(col[i])) {
					throw InvalidInputException("%s: covariate '%s' is not finite for sample '%s'", kCaller, cov.name,
					                            meta.samples[order[i]]);
				}
			}
			columns.push_back(std::move(col));
			col_term.push_back(cov.name);
			col_level.emplace_back();
			col_reference.emplace_back();
			col_has_level.push_back(false);
			continue;
		}
		std::set<std::string> present(meta.text[c].begin(), meta.text[c].end());
		std::vector<std::string> levels;
		if (!cov.enum_levels.empty()) {
			for (const auto &l : cov.enum_levels) {
				if (present.count(l)) {
					levels.push_back(l);
				}
			}
		} else {
			// text sorts by its bytes (code points); false before true
			levels.assign(present.begin(), present.end());
		}
		if (levels.size() < 2) {
			throw InvalidInputException("%s: covariate '%s' has fewer than 2 levels among the samples", kCaller,
			                            cov.name);
		}
		Factor factor;
		factor.start = columns.size();
		factor.n_levels = levels.size();
		std::unordered_map<std::string, size_t> level_pos;
		for (size_t l = 0; l < levels.size(); ++l) {
			level_pos.emplace(levels[l], l);
		}
		for (size_t i = 0; i < n; ++i) {
			factor.level.push_back(level_pos.at(meta.text[c][order[i]]));
		}
		for (size_t l = 1; l < levels.size(); ++l) {
			std::vector<double> col(n);
			for (size_t i = 0; i < n; ++i) {
				col[i] = factor.level[i] == l ? 1.0 : 0.0;
			}
			columns.push_back(std::move(col));
			col_term.push_back(cov.name);
			col_level.push_back(levels[l]);
			col_reference.push_back(levels[0]);
			col_has_level.push_back(true);
		}
		design.factors.push_back(std::move(factor));
	}
	const auto p = static_cast<Eigen::Index>(columns.size());
	design.x.resize(static_cast<Eigen::Index>(n), p);
	for (Eigen::Index j = 0; j < p; ++j) {
		for (size_t i = 0; i < n; ++i) {
			design.x(static_cast<Eigen::Index>(i), j) = columns[j][i];
		}
		design.names.push_back(col_has_level[j] ? col_term[j] + "=" + col_level[j] : col_term[j]);
	}

	miint::ancombc::Result fit;
	try {
		fit = miint::ancombc::Ancombc2(counts, design, data.options);
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: %s", kCaller, e.what());
	}

	gstate->rows.reserve(features.size() * static_cast<size_t>(p));
	for (size_t f = 0; f < features.size(); ++f) {
		const auto fi = static_cast<Eigen::Index>(f);
		for (Eigen::Index j = 0; j < p; ++j) {
			gstate->rows.push_back({features[f], col_term[j], col_level[j], col_reference[j], col_has_level[j],
			                        fit.log_fc(fi, j), fit.se(fi, j), fit.w(fi, j), fit.p_value(fi, j),
			                        fit.q_value(fi, j), fit.significant(fi, j)});
		}
	}
	return std::move(gstate);
}

void Ancombc2Execute(ClientContext &, TableFunctionInput &data_p, DataChunk &output) {
	auto &g = data_p.global_state->Cast<Ancombc2GlobalState>();
	const auto &bind = data_p.bind_data->Cast<Ancombc2BindData>();
	const idx_t count = MinValue<idx_t>(STANDARD_VECTOR_SIZE, g.rows.size() - g.cursor);
	auto &level = output.data[2];
	auto &reference = output.data[3];
	auto log_fc = FlatVector::GetDataMutable<double>(output.data[4]);
	auto se = FlatVector::GetDataMutable<double>(output.data[5]);
	auto w = FlatVector::GetDataMutable<double>(output.data[6]);
	auto p_value = FlatVector::GetDataMutable<double>(output.data[7]);
	auto q_value = FlatVector::GetDataMutable<double>(output.data[8]);
	auto significant = FlatVector::GetDataMutable<bool>(output.data[9]);
	for (idx_t r = 0; r < count; ++r) {
		const auto &row = g.rows[g.cursor + r];
		EmitIdCell(output.data[0], r, row.feature_id, bind.feature_id_type);
		output.data[1].SetValue(r, Value(row.term));
		if (row.has_level) {
			level.SetValue(r, Value(row.level));
			reference.SetValue(r, Value(row.reference));
		} else {
			level.SetValue(r, Value(LogicalType::VARCHAR));
			reference.SetValue(r, Value(LogicalType::VARCHAR));
		}
		log_fc[r] = row.log_fc;
		se[r] = row.se;
		w[r] = row.w;
		p_value[r] = row.p_value;
		q_value[r] = row.q_value;
		significant[r] = row.significant;
	}
	g.cursor += count;
	output.SetChildCardinality(count);
}

} // namespace

void RegisterAncombc2(ExtensionLoader &loader) {
	TableFunction fn("ancombc2", {LogicalType::VARCHAR, LogicalType::VARCHAR}, Ancombc2Execute, Ancombc2Bind,
	                 Ancombc2InitGlobal);
	AddNamedParameter(fn, "covariates", LogicalType::LIST(LogicalType::VARCHAR));
	AddNamedParameter(fn, "pseudocount", LogicalType::DOUBLE);
	AddNamedParameter(fn, "p_adjust", LogicalType::VARCHAR);
	AddNamedParameter(fn, "alpha", LogicalType::DOUBLE);
	AddNamedParameter(fn, "var_quantile", LogicalType::DOUBLE);
	AddNamedParameter(fn, "max_iter", LogicalType::INTEGER);
	AddNamedParameter(fn, "tol", LogicalType::DOUBLE);
	fn.order_preservation_type = OrderPreservationType::NO_ORDER;
	::miint::reference::Register(loader, std::move(fn));
}

} // namespace duckdb
