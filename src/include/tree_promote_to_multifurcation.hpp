#pragma once

#include "duckdb/main/extension/extension_loader.hpp"

namespace duckdb {

// tree_promote_to_multifurcation(tree, fragments, ignore_missing := false)
//
// tax2tree's promote_to_multifurcation (miint::PromoteToMultifurcation) on a tree with placements
// resolved into it: a node's label moves to its unlabeled parent when the parent has two children
// and the other holds only fragments, the tips named by `fragments`' fragment_id column. Returns
// every row of the tree with its node_index, branch_length, edge_id and parent_index, and labels
// moved within the column they were read from: `label` when the tree has one, else a VARCHAR
// tree's internal names.
class TreePromoteToMultifurcationTableFunction {
public:
	static void Register(ExtensionLoader &loader);
};

} // namespace duckdb
