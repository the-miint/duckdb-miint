#pragma once

#include "duckdb.hpp"
#include "duckdb/function/scalar_function.hpp"

namespace duckdb {

// The scalar functions that reproduce scipy.stats hypothesis tests, correlations and
// quantiles (src/hypothesis_tests.cpp holds the statistics).
class HypothesisTestsFunctions {
public:
	static void Register(ExtensionLoader &loader);
};

} // namespace duckdb
