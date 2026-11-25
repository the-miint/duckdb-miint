#pragma once

#include "duckdb/function/table_function.hpp"
#include "duckdb/main/extension/extension_loader.hpp"

namespace duckdb {

// tax2tree's decoration as table functions (miint::Decorate and miint::EmitLineages):
//
//   tree_decorate(tree, taxonomy, min_count := 2, bad_name_tokens := NULL)
//   tree_decorate_diagnostics(tree, taxonomy, ...)   the same arguments
//   tree_decorate_scores(tree, taxonomy, ...)        the same arguments
//   tree_lineages(tree, allow_repeated_ranks := false)
//
// tree_decorate returns the tree with a label on each internal node; the diagnostics and scores
// report what the same run did; tree_lineages gives each tip of a labeled tree its lineage.
class TreeDecorateFunctions {
public:
	static void Register(ExtensionLoader &loader);
};

} // namespace duckdb
