#pragma once

#include <Eigen/Dense>

#include <cstddef>
#include <string>
#include <vector>

namespace miint {
namespace ancombc {

// ANCOM-BC2 (Lin & Peddada 2024): per-feature linear models of log abundances, corrected
// for sample- and covariate-level sampling-fraction bias. A port of scikit-bio 0.7.4's
// `ancombc2` (with `grouping=None`, no aggregator and its default `match_r=True`), which
// in turn follows the R package ANCOMBC 2.10. DuckDB-free.
//
// The model is an intercept plus additive covariates. A categorical covariate is
// treatment-coded: its first level is the reference and every other level gets a column.
// With zeros left in (pseudocount 0), each feature is fitted on the samples where it was
// observed, the way R's lm() drops NA responses: a feature whose observed samples leave a
// categorical covariate with one level fails (its results are NaN, p = 1), and one that
// is absent from a covariate's reference level is refitted against its first present
// level, then mapped back.

//! One treatment-coded categorical covariate: design columns [start, start + n_levels - 1)
//! hold levels 1..n_levels-1; level 0, the reference, has no column.
struct Factor {
	size_t start = 0;
	size_t n_levels = 0;
	//! Each sample's level, 0..n_levels-1.
	std::vector<size_t> level;
};

//! The design matrix (n_samples x n_covariates, column 0 the intercept) and the factors
//! among its columns. Columns not in a factor are numeric.
struct Design {
	Eigen::MatrixXd x;
	std::vector<Factor> factors;
	//! Each column's name, for error messages.
	std::vector<std::string> names;
};

enum class PAdjust { Holm, BenjaminiHochberg, Bonferroni, BenjaminiYekutieli };

struct Options {
	//! Added to every count before the log; 0 keeps zeros as missing values.
	double pseudocount = 0.0;
	//! Quantile of each covariate's coefficient variances added to them all (R's s0_perc).
	double var_quantile = 0.05;
	//! The bias EM's absolute tolerance and iteration cap.
	double tol = 1e-5;
	int max_iter = 100;
	PAdjust p_adjust = PAdjust::Holm;
	double alpha = 0.05;
};

//! n_features x n_covariates each. A coefficient that is not estimable (a failed fit)
//! has NaN log_fc, se and w, p_value 1, and is never significant.
struct Result {
	Eigen::MatrixXd log_fc;
	Eigen::MatrixXd se;
	Eigen::MatrixXd w;
	Eigen::MatrixXd p_value;
	Eigen::MatrixXd q_value;
	Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic> significant;
};

//! Fit ANCOM-BC2. `counts` is n_samples x n_features, non-negative and finite. Throws
//! std::invalid_argument on bad input (and when no feature can be estimated for some
//! covariate).
Result Ancombc2(const Eigen::MatrixXd &counts, const Design &design, const Options &options);

//! scikit-bio's `_adjust_pvalues` along one family: NaN p-values are left out (and stay
//! NaN), as R's p.adjust does.
std::vector<double> AdjustPValues(const std::vector<double> &p, PAdjust method);

//! numpy.quantile(values, q) with the default 'linear' method (values non-empty, no NaN).
double LinearQuantile(std::vector<double> values, double q);

//! scipy.optimize.minimize(f, x0, method='Nelder-Mead', bounds=[(lower, inf)],
//! options={'xatol': xatol, 'fatol': fatol}) for one variable: the same simplex moves,
//! clipping and stopping rule. Exposed for tests.
template <class F>
double NelderMead1D(F &&f, double x0, double lower, double xatol, double fatol);

} // namespace ancombc
} // namespace miint

#include "ancombc2_nelder_mead.hpp"
