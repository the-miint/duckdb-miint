#pragma once

#include "duckdb/main/extension/extension_loader.hpp"

namespace duckdb {

// Register the RPCA table functions (src/reference/diversity/rpca.md). They use
// only the DuckDB-free core in rpca_core.cpp (Eigen), so they are registered
// unconditionally, and run single-threaded.
void RegisterRpca(ExtensionLoader &loader);

} // namespace duckdb
