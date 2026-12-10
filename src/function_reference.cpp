#include "function_reference.hpp"

// Generated in the build tree by cmake/function_reference.cmake.
#include "miint_reference_data.hpp"

#include <algorithm>

namespace miint::reference {

namespace {

const data::Function *FindFunction(const std::string &name) {
	auto found = std::find_if(data::functions.begin(), data::functions.end(),
	                          [&](const data::Function &function) { return name == function.name; });
	return found == data::functions.end() ? nullptr : &*found;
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

} // namespace miint::reference
