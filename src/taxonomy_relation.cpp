#include "taxonomy_relation.hpp"

#include "id_column_utils.hpp"
#include "tree_function_utils.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/common/exception/binder_exception.hpp"
#include "duckdb/common/sql_identifier.hpp"

#include <utility>

namespace duckdb {

namespace {

// How errors name the relation read, which is one of the two and never both.
const char *KindText(miint::TaxonomyRelation relation) {
	if (relation == miint::TaxonomyRelation::kTaxonomyAndPins) {
		throw InternalException("a taxonomy relation is read as the taxonomy or as the pins, not both");
	}
	return miint::RelationText(relation);
}

} // namespace

TaxonomyColumns BindTaxonomyColumns(const char *fn, const std::string &taxonomy, const TableOrViewColumns &columns,
                                    miint::TaxonomyRelation relation) {
	const char *kind = KindText(relation);
	TaxonomyColumns out;
	if (!FindColumnType(columns, "feature_id", out.id_type)) {
		throw BinderException("%s: %s '%s' has no 'feature_id' column", fn, kind, taxonomy);
	}
	if (!IsAllowedIdType(out.id_type)) {
		throw BinderException("%s: feature_id must be %s, but it is %s in %s '%s'; cast it", fn, AllowedIdTypeList(),
		                      out.id_type.ToString(), kind, taxonomy);
	}
	for (size_t r = 0; r < out.rank_types.size(); r++) {
		const char *column = miint::kLineageRanks[r].column;
		if (!FindColumnType(columns, column, out.rank_types[r])) {
			throw BinderException("%s: %s '%s' has no '%s' column", fn, kind, taxonomy, column);
		}
		if (out.rank_types[r].id() != LogicalTypeId::VARCHAR) {
			throw BinderException("%s: column '%s' of %s '%s' is %s; the rank columns must be VARCHAR", fn, column,
			                      kind, taxonomy, out.rank_types[r].ToString());
		}
	}
	return out;
}

void ReadTaxonomy(ClientContext &context, const char *fn, const std::string &taxonomy, const TaxonomyColumns &columns,
                  std::vector<miint::TaxonomyRow> &rows, std::vector<bool> &id_null, miint::TaxonomyRelation relation) {
	const char *kind = KindText(relation);
	constexpr size_t kRanks = miint::kLineageRanks.size();
	std::vector<std::pair<std::string, LogicalType>> read {{SQLIdentifier::ToString("feature_id"), columns.id_type}};
	for (size_t r = 0; r < kRanks; r++) {
		read.emplace_back(SQLIdentifier::ToString(miint::kLineageRanks[r].column), columns.rank_types[r]);
	}
	std::vector<std::string> ids;
	std::vector<bool> nulls;
	ReadRelation(
	    context, fn, taxonomy, read,
	    [&](DataChunk &chunk) {
		    ExtractIdColumnAsStrings(chunk, 0, columns.id_type, ids, nulls);
		    std::array<UnifiedVectorFormat, kRanks> ranks;
		    for (size_t r = 0; r < kRanks; r++) {
			    chunk.data[r + 1].ToUnifiedFormat(ranks[r]);
		    }
		    for (idx_t i = 0; i < chunk.size(); i++) {
			    miint::TaxonomyRow row {std::move(ids[i]), {}};
			    for (size_t r = 0; r < kRanks; r++) {
				    const auto idx = ranks[r].sel->get_index(i);
				    if (ranks[r].validity.RowIsValid(idx)) {
					    row.ranks[r] = UnifiedVectorFormat::GetData<string_t>(ranks[r])[idx].GetString();
				    }
			    }
			    rows.push_back(std::move(row));
			    id_null.push_back(nulls[i]);
		    }
	    },
	    kind);
}

} // namespace duckdb
