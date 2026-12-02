#pragma once

#include "duckdb/main/extension/extension_loader.hpp"

namespace duckdb {

// tree_reroot(tree, tips, allow_nonmonophyletic := false, ignore_missing := false)
//
// The tree rooted on the edge above the LCA of the tips named in `tips`, or, when that LCA is the
// root, on the edge above the LCA of every other tip (miint::NewickTree::reroot). Tip-to-tip path
// lengths and the unrooted splits are kept; names stay on nodes, and the nodes on the reversed path
// lose theirs. `tips` is a relation with a `name` column of an id type, matched to tip names by
// text. Output schema matches read_newick (without filepath), with `name` in the tree's id type and
// the tree's `label` column, when it has one, last.
class TreeRerootTableFunction {
public:
	static void Register(ExtensionLoader &loader);
};

} // namespace duckdb
