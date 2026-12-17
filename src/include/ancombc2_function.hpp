#pragma once

namespace duckdb {

class ExtensionLoader;

//! Register the ancombc2 table function (docs/diversity.md, "ANCOM-BC2").
void RegisterAncombc2(ExtensionLoader &loader);

} // namespace duckdb
