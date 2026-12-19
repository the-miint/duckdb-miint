#pragma once

#include "duckdb/common/exception.hpp"

#include <stdexcept>

namespace duckdb {

// Runs a call into a vsearch wrapper for a SQL function, and turns the
// std::runtime_error a wrapper throws (its own input checks, or an error vsearch
// reported) into an InvalidInputException naming the function: never an
// InternalException, which would invalidate the database. A DuckDB exception is a
// std::runtime_error too, so it is passed through untouched.
template <class FN>
auto CallVsearchWrapper(const char *function_name, FN &&fn) -> decltype(fn()) {
	try {
		return fn();
	} catch (const Exception &) {
		throw;
	} catch (const std::runtime_error &e) {
		throw InvalidInputException("%s: %s", function_name, e.what());
	}
}

} // namespace duckdb
