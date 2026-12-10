#pragma once

#include "duckdb/parser/parsed_data/create_function_info.hpp"

#include <string>
#include <vector>

// The function reference compiled from the fragments under src/reference/: what .manual and duckdb_functions() show
// for each documented name. scripts/generate-reference.py writes the data at configure time; only
// function_reference.cpp reads it.
namespace miint::reference {

// Gives `info` the reference entry of its function's name: the fragment's summary followed by the URL of its section,
// the fragment's marked examples, and its group as the category. The entry has no parameter types, so DuckDB shows it
// on every overload. A name without a fragment is left as it is; the coverage test reports it unless
// src/reference/_undocumented.txt lists it.
void Describe(duckdb::CreateFunctionInfo &info);

// For the coverage test (test/cpp/test_function_reference_coverage.cpp).
// The group of a documented function, or nullptr when no fragment documents the name as a function.
const char *FunctionGroup(const std::string &name);
// The COPY formats that have a fragment.
std::vector<std::string> CopyFormats();
// The public names not yet documented: src/reference/_undocumented.txt.
std::vector<std::string> Undocumented();

} // namespace miint::reference
