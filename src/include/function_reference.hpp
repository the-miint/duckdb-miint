#pragma once

#include "duckdb/parser/parsed_data/create_function_info.hpp"

#include <set>
#include <string>
#include <vector>

namespace duckdb {
class ExtensionLoader;
class ScalarFunction;
class ScalarFunctionSet;
class TableFunction;
} // namespace duckdb

// The function reference compiled from the fragments under src/reference/: what .manual and duckdb_functions() show
// for each documented name. scripts/generate-reference.py writes the data at configure time; only
// function_reference.cpp reads it.
namespace miint::reference {

// Gives `info` the reference entry of its function's name: the fragment's summary followed by the URL of its section,
// the fragment's marked examples, and its group as the category. The entry has no parameter types, so DuckDB shows it
// on every overload. A name without a fragment is left as it is; the coverage test reports it unless
// src/reference/_undocumented.txt lists it.
void Describe(duckdb::CreateFunctionInfo &info);

// Registers a function as ExtensionLoader::RegisterFunction does, with ALTER_ON_CONFLICT, after giving it its
// reference entry (Describe). Register native functions through these; the [reference] test fails a documented name
// registered without its description. Macros are described by register_macro (miint_macros.hpp).
void Register(duckdb::ExtensionLoader &loader, duckdb::ScalarFunction function);
void Register(duckdb::ExtensionLoader &loader, duckdb::ScalarFunctionSet functions);
void Register(duckdb::ExtensionLoader &loader, duckdb::TableFunction function);

// Lookups for tests that check the catalog against the reference.
// The group of a documented function, or nullptr when no fragment documents the name as a function.
const char *FunctionGroup(const std::string &name);
// The COPY formats that have a fragment.
std::vector<std::string> CopyFormats();
// The public names not yet documented: src/reference/_undocumented.txt.
std::vector<std::string> Undocumented();

// A documented function or COPY format, and the libraries its fragment requires (<!-- manual:requires ... -->), as
// the library column of miint_versions() names them.
struct DocumentedName {
	std::string name;
	std::vector<std::string> libraries;
};
// Every documented function and COPY format.
std::vector<DocumentedName> DocumentedNames();
// The reverse coverage check: each name in `documented` that `registered` lacks, unless one of the libraries it
// requires is absent from `libraries`, the build's miint_versions(). A build that has every library a name requires
// registers the name, so its absence means a registration was dropped or renamed.
std::set<std::string> MissingDocumented(const std::vector<DocumentedName> &documented,
                                        const std::set<std::string> &registered,
                                        const std::set<std::string> &libraries);
// Its companion: each name in `documented` that `registered` has, though a library it requires is absent from
// `libraries`. A build that registers a name has every library the name needs, so such a library is misspelled or not
// needed; a misspelled one would excuse the name's absence from every build.
std::set<std::string> RegisteredWithAbsentLibrary(const std::vector<DocumentedName> &documented,
                                                  const std::set<std::string> &registered,
                                                  const std::set<std::string> &libraries);

} // namespace miint::reference
