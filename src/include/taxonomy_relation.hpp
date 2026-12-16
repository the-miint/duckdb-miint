#pragma once

#include "TaxonomyStore.hpp"
#include "catalog_utils.hpp"

#include "duckdb/main/client_context.hpp"

#include <array>
#include <string>
#include <vector>

// A taxonomy passed to a table function by name: feature_id and the shared lineage schema's eight
// rank columns (taxonomy_lineage).

namespace duckdb {

struct TaxonomyColumns {
	// VARCHAR, BIGINT or UUID.
	LogicalType id_type;
	// The rank columns' types as bound, in kLineageRanks order: all VARCHAR, with any collation,
	// so that ReadRelation's type check matches what the read returns. Names are compared as
	// bytes whatever the collation, as tax2tree and the files it reads do.
	std::array<LogicalType, miint::kLineageRanks.size()> rank_types;
};

// Checks that `columns` include feature_id, of an id type, and the eight rank columns, VARCHAR,
// matched by name in any order and case; throws BinderException naming `fn` otherwise, and the
// relation as "<RelationText(relation)> '<taxonomy>'" (tree_decorate's pins have the taxonomy's
// schema). `relation` is one relation, kTaxonomy or kPins. Other columns are not read, so a table
// that carries more than a taxonomy can be used as it is; a misspelled rank column is reported as
// that rank's column missing.
TaxonomyColumns BindTaxonomyColumns(const char *fn, const std::string &taxonomy, const TableOrViewColumns &columns,
                                    miint::TaxonomyRelation relation = miint::TaxonomyRelation::kTaxonomy);

// The taxonomy's rows, in the relation's order, ids as text (ReadRelation, whose type-change error
// names it as BindTaxonomyColumns does). A NULL id is "" with id_null set, since its text cannot
// tell it from an empty VARCHAR id.
void ReadTaxonomy(ClientContext &context, const char *fn, const std::string &taxonomy, const TaxonomyColumns &columns,
                  std::vector<miint::TaxonomyRow> &rows, std::vector<bool> &id_null,
                  miint::TaxonomyRelation relation = miint::TaxonomyRelation::kTaxonomy);

} // namespace duckdb
