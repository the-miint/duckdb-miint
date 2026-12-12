#include "function_reference.hpp"

#include "duckdb/main/extension/extension_loader.hpp"
#include "duckdb/parser/parsed_data/create_scalar_function_info.hpp"
#include "duckdb/parser/parsed_data/create_table_function_info.hpp"

// Generated in the build tree by cmake/function_reference.cmake.
#include "miint_reference_data.hpp"

#include <algorithm>
#include <map>

namespace miint::reference {

namespace {

const data::Function *FindFunction(const std::string &name) {
	auto found = std::find_if(data::functions.begin(), data::functions.end(),
	                          [&](const data::Function &function) { return name == function.name; });
	return found == data::functions.end() ? nullptr : &*found;
}

// INFO is the Create*FunctionInfo for FUNCTIONS, as ExtensionLoader::RegisterFunction builds it.
template <class INFO, class FUNCTIONS>
void RegisterDescribed(duckdb::ExtensionLoader &loader, FUNCTIONS functions) {
	INFO info(std::move(functions));
	info.on_conflict = duckdb::OnCreateConflict::ALTER_ON_CONFLICT;
	Describe(info);
	loader.RegisterFunction(std::move(info));
}

bool HasEveryLibrary(const DocumentedName &name, const std::set<std::string> &libraries) {
	return std::all_of(name.libraries.begin(), name.libraries.end(),
	                   [&](const std::string &library) { return libraries.count(library) > 0; });
}

} // namespace

void Describe(duckdb::CreateFunctionInfo &info) {
	auto function = FindFunction(info.GetFunctionName().GetIdentifierName());
	if (!function) {
		return;
	}
	duckdb::FunctionDescription description;
	description.description = function->description;
	description.examples.assign(function->examples, function->examples + function->example_count);
	description.categories = {function->group};
	info.descriptions.push_back(std::move(description));
}

void Register(duckdb::ExtensionLoader &loader, duckdb::ScalarFunction function) {
	RegisterDescribed<duckdb::CreateScalarFunctionInfo>(loader, std::move(function));
}

void Register(duckdb::ExtensionLoader &loader, duckdb::ScalarFunctionSet functions) {
	RegisterDescribed<duckdb::CreateScalarFunctionInfo>(loader, std::move(functions));
}

void Register(duckdb::ExtensionLoader &loader, duckdb::TableFunction function) {
	RegisterDescribed<duckdb::CreateTableFunctionInfo>(loader, std::move(function));
}

const char *FunctionGroup(const std::string &name) {
	auto function = FindFunction(name);
	return function ? function->group : nullptr;
}

std::vector<std::string> CopyFormats() {
	return {data::copy_formats.begin(), data::copy_formats.end()};
}

std::vector<std::string> Undocumented() {
	return {data::undocumented.begin(), data::undocumented.end()};
}

std::vector<DocumentedName> DocumentedNames() {
	std::map<std::string, std::vector<std::string>> libraries;
	for (auto &requirement : data::requirements) {
		libraries[requirement.name].push_back(requirement.library);
	}
	std::vector<DocumentedName> names;
	for (auto &function : data::functions) {
		names.push_back({function.name, libraries[function.name]});
	}
	for (auto format : data::copy_formats) {
		names.push_back({format, libraries[format]});
	}
	return names;
}

std::set<std::string> MissingDocumented(const std::vector<DocumentedName> &documented,
                                        const std::set<std::string> &registered,
                                        const std::set<std::string> &libraries) {
	std::set<std::string> missing;
	for (auto &name : documented) {
		if (registered.count(name.name) == 0 && HasEveryLibrary(name, libraries)) {
			missing.insert(name.name);
		}
	}
	return missing;
}

std::set<std::string> RegisteredWithAbsentLibrary(const std::vector<DocumentedName> &documented,
                                                  const std::set<std::string> &registered,
                                                  const std::set<std::string> &libraries) {
	std::set<std::string> misdeclared;
	for (auto &name : documented) {
		if (registered.count(name.name) > 0 && !HasEveryLibrary(name, libraries)) {
			misdeclared.insert(name.name);
		}
	}
	return misdeclared;
}

} // namespace miint::reference
