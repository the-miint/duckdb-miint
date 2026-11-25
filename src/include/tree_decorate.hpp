#pragma once

#include "duckdb/function/table_function.hpp"
#include "duckdb/main/extension/extension_loader.hpp"

namespace duckdb {

// tax2tree's decoration as table functions (miint::Decorate and miint::EmitLineages):
//
//   tree_decorate(tree, taxonomy, min_count := ..., bad_name_tokens := ...)
//   tree_decorate_diagnostics(tree, taxonomy, ...)   the same arguments
//   tree_decorate_scores(tree, taxonomy, ...)        the same arguments
//   tree_lineages(tree, allow_repeated_ranks := ...)
//
// tree_decorate returns every row of the tree with its node_index, branch_length, edge_id and
// parent_index, its tips' names, and in `label` the decoration of each internal node (NULL where
// none was placed); internal names are replaced. The diagnostics and scores report what decorating
// the same inputs passes over and places. tree_lineages gives each tip of a labeled tree its lineage.
class TreeDecorateFunctions {
public:
	static void Register(ExtensionLoader &loader);
};

} // namespace duckdb
