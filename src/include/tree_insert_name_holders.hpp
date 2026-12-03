#pragma once

#include "duckdb/main/extension/extension_loader.hpp"

namespace duckdb {

// tree_insert_name_holders(tree)
//
// A name-holder above every tip of a tree (miint::NewickTree::insert_name_holders): an unnamed
// node with branch length 0, a NULL edge_id and a NULL label, in the tip's place under its parent,
// so a tip's taxon (a strain, say) has an internal node to be named on. Each tip keeps its name,
// branch length and edge_id. The input's nodes keep their order, renumbered densely, and each
// holder is numbered right after its tip. Output schema matches read_newick (without filepath),
// with `name` in the tree's id type and the tree's `label` column, when it has one, last.
class TreeInsertNameHoldersTableFunction {
public:
	static void Register(ExtensionLoader &loader);
};

} // namespace duckdb
