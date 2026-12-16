#pragma once

#include "duckdb.hpp"
#include "duckdb/function/scalar_function.hpp"

namespace duckdb {

// mann_whitney_u, wilcoxon_signed_rank, ttest_ind, pearson_r, spearman_r, linregress,
// normal_quantile, student_t_quantile and fdr_bh: scipy.stats parity scalar functions
// (src/hypothesis_tests.cpp holds the statistics).
class HypothesisTestsFunctions {
public:
	static void Register(ExtensionLoader &loader);
};

} // namespace duckdb
