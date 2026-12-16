#pragma once

#include "duckdb/main/extension/extension_loader.hpp"

namespace duckdb {

// Register `rpca(feature_table)`, `phylo_rpca(feature_table, tree)` and
// `rpca_distances(fit)`: Robust Aitchison PCA and phylogenetic RPCA (gemelli's),
// a fit's biplot and the sample weights its distances come from, in one long
// relation. Depends only on the Eigen-backed core (src/rpca_core.cpp), so it is
// registered unconditionally. Wasm-safe: single-threaded, no I/O.
void RegisterRpca(ExtensionLoader &loader);

} // namespace duckdb
