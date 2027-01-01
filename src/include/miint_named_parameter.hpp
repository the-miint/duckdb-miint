#pragma once

#include <string>
#include <vector>

#include "duckdb/common/exception.hpp"
#include "duckdb/function/table_function.hpp"

namespace duckdb {

//! Declares a named option on a table function.
//! DuckDB v2.0 replaced `TableFunction::named_parameters` with a typed "**kwargs" parameter on the signature.
//! A signature may carry only one, and ExtendTypedKwargs throws until it exists, so the first option creates it
//! and later ones (including those added by shared helpers) extend it.
inline void AddNamedParameter(TableFunction &fn, const char *name, LogicalType type) {
	auto add = [&](TypedKwargs &options) {
		options.Add(name, std::move(type));
	};
	auto &signature = fn.GetSignature();
	if (signature.GetTypedKwargs()) {
		signature.ExtendTypedKwargs(add);
	} else {
		signature.WithTypedKwargs("options", add);
	}
}

//! The value of a BOOLEAN named option, or `default_value` when it is absent or NULL.
inline bool GetBoolParam(TableFunctionBindInput &input, const std::string &key, bool default_value) {
	auto it = input.named_parameters.find(Identifier(key));
	if (it == input.named_parameters.end() || it->second.IsNull()) {
		return default_value;
	}
	return BooleanValue::Get(it->second);
}

//! Refuses a NULL named option, as "<fn>: <name> must not be NULL", for a function
//! that gives NULL no meaning.
inline void RejectNullParam(const std::string &fn, const std::string &name, const Value &value) {
	if (value.IsNull()) {
		throw BinderException("%s: %s must not be NULL", fn, name);
	}
}

//! A VARCHAR[] named option's elements. A NULL list is refused as RejectNullParam
//! refuses it, and a NULL element as "<fn>: <name> must not contain NULL".
inline std::vector<std::string> GetStringListParam(const std::string &fn, const std::string &name, const Value &value) {
	RejectNullParam(fn, name, value);
	std::vector<std::string> out;
	for (const auto &child : ListValue::GetChildren(value)) {
		if (child.IsNull()) {
			throw BinderException("%s: %s must not contain NULL", fn, name);
		}
		out.push_back(child.GetValue<std::string>());
	}
	return out;
}

} // namespace duckdb
