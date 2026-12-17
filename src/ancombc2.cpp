#include "ancombc2.hpp"

#include "absquant.hpp"
#include "effect_sizes.hpp"
#include "hypothesis_tests.hpp"

#include <Eigen/SVD>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// A port of scikit-bio 0.7.4's skbio/stats/composition/_ancombc.py (BSD-3-Clause), the
// path `ancombc2(..., grouping=None)` takes: _ancombc_core with v2=True and
// match_r=True. Function names below follow scikit-bio's, so the two read side by side.
//
// The arithmetic is written in scikit-bio's order, but sums and matrix products still
// round differently from numpy's pairwise sums and BLAS, and the singular value
// decompositions are Eigen's, not LAPACK's. The iterative steps stop on tolerances (the
// zero-aware fit at 1e-2, the bias EM at `tol`, its Nelder-Mead at 1e-8), which carries
// those last-bit differences into the results: on the committed parity data, estimates
// agree with scikit-bio's to about 2e-8 relative and p-values to about 2e-7 (measured).
// One input goes further. When a feature is absent from a non-reference level, its
// coefficient for that level is exactly 0 here and about 1e-17 in scikit-bio (LAPACK). If
// the bias EM then stops at max_iter without converging, that difference can sort
// features differently in its starting quantiles and end it elsewhere, moving that
// level's log fold changes by up to about 1e-3; a call whose q-value is near alpha can
// then differ.

// numpy rounds every product, so under clang the port does too: no fused multiply-adds
// in this file's own arithmetic. GCC ignores the pragma and may fuse them. File scope
// after the includes, so Eigen's templates, which other files instantiate too, are
// compiled as everywhere else; for that reason the file takes no -ffp-contract=off
// (docs/internals/embedded-tools.md, "The two Eigen defines").
#ifdef __clang__
#pragma clang fp contract(off)
#endif

namespace miint {
namespace ancombc {

namespace {

using Eigen::MatrixXd;
using Eigen::VectorXd;
using BoolMatrix = Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic>;

const double kNaN = std::numeric_limits<double>::quiet_NaN();
const double kInf = std::numeric_limits<double>::infinity();

// scikit-bio's sparse solver: R's .iter_mle tolerance and cap
constexpr double kSparseTol = 1e-2;
constexpr int kSparseMaxIter = 20;
// a masked design past this condition number gets a full pseudoinverse
constexpr double kMaxCond = 1e4;

//! _invert_singular: 1/s for s above 1e-15 * max(s), 0 otherwise.
VectorXd InvertSingular(const VectorXd &s) {
	VectorXd inv = VectorXd::Zero(s.size());
	if (s.size() == 0) {
		return inv;
	}
	const double cutoff = 1e-15 * s.maxCoeff();
	for (Eigen::Index i = 0; i < s.size(); ++i) {
		if (s[i] > cutoff) {
			inv[i] = 1.0 / s[i];
		}
	}
	return inv;
}

//! _lstsq_dense(dmat, gram=True): the pseudoinverse (p x n) and (X'X)^+ 1.
struct DenseLstsq {
	MatrixXd pinv;
	VectorXd gram_sum;
};

DenseLstsq LstsqDense(const MatrixXd &x) {
	Eigen::JacobiSVD<MatrixXd> svd(x, Eigen::ComputeThinU | Eigen::ComputeThinV);
	const VectorXd s_inv = InvertSingular(svd.singularValues());
	const MatrixXd &v = svd.matrixV();
	DenseLstsq out;
	out.pinv = (v * s_inv.asDiagonal()) * svd.matrixU().transpose();
	const VectorXd vh_row_sums = v.colwise().sum().transpose();
	out.gram_sum = v * (s_inv.array().square() * vh_row_sums.array()).matrix();
	return out;
}

//! _transform_data(..., center=True): log counts (plus the pseudocount), each feature
//! centered on its observed mean; zeros, with no pseudocount, are missing (NaN).
struct Transformed {
	MatrixXd data;
	BoolMatrix missing;
	bool has_missing = false;
};

Transformed TransformData(const MatrixXd &counts, double pseudo) {
	Transformed t;
	const Eigen::Index n = counts.rows(), f = counts.cols();
	if (pseudo != 0) {
		t.data = (counts.array() + pseudo).log().matrix();
	} else {
		t.missing = (counts.array() == 0);
		t.has_missing = t.missing.any();
		t.data = t.has_missing ? t.missing.select(MatrixXd::Ones(n, f), counts) : counts;
		t.data = t.data.array().log().matrix();
	}
	for (Eigen::Index j = 0; j < f; ++j) {
		double mean;
		if (!t.has_missing) {
			mean = t.data.col(j).mean();
		} else {
			const Eigen::Index n_obs = n - t.missing.col(j).count();
			mean = t.data.col(j).sum() / static_cast<double>(n_obs > 0 ? n_obs : 1);
		}
		t.data.col(j).array() -= mean;
	}
	if (t.has_missing) {
		t.data = t.missing.select(MatrixXd::Constant(n, f, kNaN), t.data);
	}
	return t;
}

//! _r_fit_info for an intercept plus additive treatment-coded factors: which features'
//! fits R's lm() would complete, and the factors to re-reference per feature.
struct Rebase {
	size_t start = 0, stop = 0;
	std::vector<size_t> rows;
	//! the column, within [start, stop), of each row's local reference
	std::vector<size_t> local_ref;
	//! rows x (stop - start): whether each column's level is observed for that row
	std::vector<std::vector<bool>> present;
};

struct FitInfo {
	//! empty when every fit is valid (scikit-bio's None)
	std::vector<bool> valid;
	std::vector<Rebase> rebases;
};

FitInfo RFitInfo(const Design &design, const BoolMatrix &missing) {
	const size_t n = static_cast<size_t>(missing.rows()), n_feats = static_cast<size_t>(missing.cols());
	std::vector<bool> valid(n_feats);
	for (size_t f = 0; f < n_feats; ++f) {
		valid[f] = static_cast<size_t>(missing.col(f).count()) < n;
	}
	FitInfo info;
	for (const auto &factor : design.factors) {
		const size_t n_levels = factor.n_levels;
		std::vector<std::vector<bool>> present(n_feats, std::vector<bool>(n_levels, false));
		for (size_t i = 0; i < n; ++i) {
			const size_t l = factor.level[i];
			for (size_t f = 0; f < n_feats; ++f) {
				if (!missing(i, f)) {
					present[f][l] = true;
				}
			}
		}
		for (size_t f = 0; f < n_feats; ++f) {
			valid[f] = valid[f] && std::count(present[f].begin(), present[f].end(), true) >= 2;
		}
		// absent from the reference level: the first present level becomes the reference
		Rebase rebase;
		rebase.start = factor.start;
		rebase.stop = factor.start + n_levels - 1;
		for (size_t f = 0; f < n_feats; ++f) {
			if (present[f][0]) {
				continue;
			}
			for (size_t l = 1; l < n_levels; ++l) {
				if (present[f][l]) {
					rebase.rows.push_back(f);
					rebase.local_ref.push_back(l - 1);
					rebase.present.emplace_back(present[f].begin() + 1, present[f].end());
					break;
				}
			}
		}
		if (!rebase.rows.empty()) {
			info.rebases.push_back(std::move(rebase));
		}
	}
	if (std::find(valid.begin(), valid.end(), false) != valid.end()) {
		info.valid = std::move(valid);
	}
	return info;
}

//! _r_rebase_categorical: map a feature's fit against its local reference level back
//! into the global coefficient slots. `beta` is n_features x p, the intercept column 0.
void RebaseCategorical(MatrixXd &beta, const std::vector<Rebase> &rebases, const std::vector<bool> &valid) {
	for (const auto &rb : rebases) {
		for (size_t k = 0; k < rb.rows.size(); ++k) {
			const auto f = static_cast<Eigen::Index>(rb.rows[k]);
			if (!valid.empty() && !valid[rb.rows[k]]) {
				continue;
			}
			const auto col = static_cast<Eigen::Index>(rb.start + rb.local_ref[k]);
			const double shift = beta(f, col);
			beta(f, 0) += shift;
			for (size_t c = rb.start; c < rb.stop; ++c) {
				const auto ci = static_cast<Eigen::Index>(c);
				beta(f, ci) = rb.present[k][c - rb.start] ? beta(f, ci) - shift : 0.0;
			}
			beta(f, col) = 0.0;
		}
	}
}

//! Each feature's masked design X_f = diag(observed) X through its SVD, as
//! _lstsq_sparse_batch keeps it: V and the inverted singular values, or the full
//! pseudoinverse when X_f is ill-conditioned.
struct SparseOperators {
	std::vector<MatrixXd> v;
	std::vector<VectorXd> s_inv;
	std::vector<MatrixXd> pinv;
	std::vector<Eigen::Index> rank;
};

SparseOperators BuildOperators(const MatrixXd &x, const BoolMatrix &missing) {
	const Eigen::Index n_feats = missing.cols();
	SparseOperators ops;
	ops.v.resize(n_feats);
	ops.s_inv.resize(n_feats);
	ops.pinv.resize(n_feats);
	ops.rank.resize(n_feats);
	MatrixXd xw(x.rows(), x.cols());
	for (Eigen::Index f = 0; f < n_feats; ++f) {
		for (Eigen::Index i = 0; i < x.rows(); ++i) {
			xw.row(i) = missing(i, f) ? Eigen::RowVectorXd::Zero(x.cols()) : Eigen::RowVectorXd(x.row(i));
		}
		Eigen::JacobiSVD<MatrixXd> svd(xw, Eigen::ComputeThinU | Eigen::ComputeThinV);
		const VectorXd &s = svd.singularValues();
		VectorXd s_inv = InvertSingular(s);
		double min_retained = kInf, max_s = 0;
		Eigen::Index rank = 0;
		for (Eigen::Index k = 0; k < s.size(); ++k) {
			max_s = std::max(max_s, s[k]);
			if (s_inv[k] != 0) {
				++rank;
				min_retained = std::min(min_retained, s[k]);
			}
		}
		const double cond = std::isfinite(min_retained) && min_retained > 0 ? max_s / min_retained : 1.0;
		if (cond > kMaxCond) {
			ops.pinv[f] = (svd.matrixV() * s_inv.asDiagonal()) * svd.matrixU().transpose();
		}
		ops.v[f] = svd.matrixV();
		ops.s_inv[f] = std::move(s_inv);
		ops.rank[f] = rank;
	}
	return ops;
}

//! _apply_pinv: beta_f = X_f^+ resp_f for every feature (resp zero where missing), as
//! V S^-2 V' (X' resp_f), or through the full pseudoinverse where one was kept.
void ApplyPinv(const MatrixXd &x, const MatrixXd &resp, const SparseOperators &ops, MatrixXd &beta) {
	const MatrixXd rhs = x.transpose() * resp;
	for (Eigen::Index f = 0; f < resp.cols(); ++f) {
		if (ops.pinv[f].size()) {
			beta.row(f) = (ops.pinv[f] * resp.col(f)).transpose();
			continue;
		}
		VectorXd tmp = ops.v[f].transpose() * rhs.col(f);
		tmp.array() *= ops.s_inv[f].array();
		tmp.array() *= ops.s_inv[f].array();
		beta.row(f) = (ops.v[f] * tmp).transpose();
	}
}

void ZeroMissing(MatrixXd &m, const BoolMatrix &missing) {
	m = missing.select(MatrixXd::Zero(m.rows(), m.cols()), m);
}

//! _solve_sparse_iter: alternate the per-feature fits and the per-sample mean residuals
//! (theta), R's .iter_mle. `beta` holds the theta = 0 fit on entry.
VectorXd SolveSparseIter(const MatrixXd &data, const MatrixXd &x, const BoolMatrix &missing, MatrixXd &beta,
                         const SparseOperators &ops, const std::vector<bool> &valid) {
	const Eigen::Index n = data.rows(), n_feats = data.cols();
	VectorXd n_obs(n);
	for (Eigen::Index i = 0; i < n; ++i) {
		double count = 0;
		for (Eigen::Index f = 0; f < n_feats; ++f) {
			if ((valid.empty() || valid[f]) && !missing(i, f)) {
				++count;
			}
		}
		n_obs[i] = count;
	}
	VectorXd theta = VectorXd::Zero(n), theta_new(n);
	MatrixXd beta_new(beta.rows(), beta.cols()), resp(n, n_feats);
	double epsilon = 100.0;
	for (int it = 0; epsilon > kSparseTol && it < kSparseMaxIter; ++it) {
		resp = data.colwise() - theta;
		ZeroMissing(resp, missing);
		ApplyPinv(x, resp, ops, beta_new);
		resp = data - x * beta_new.transpose();
		for (Eigen::Index i = 0; i < n; ++i) {
			double sum = 0;
			for (Eigen::Index f = 0; f < n_feats; ++f) {
				if ((valid.empty() || valid[f]) && !std::isnan(resp(i, f))) {
					sum += resp(i, f);
				}
			}
			theta_new[i] = n_obs[i] == 0 ? kNaN : sum / n_obs[i];
		}
		double beta_delta = 0;
		for (Eigen::Index f = 0; f < n_feats; ++f) {
			for (Eigen::Index c = 0; c < beta.cols(); ++c) {
				const double d = beta_new(f, c) - beta(f, c);
				// nansum over every feature, or a plain sum over the valid ones
				if (valid.empty() ? !std::isnan(d) : static_cast<bool>(valid[f])) {
					beta_delta += d * d;
				}
			}
		}
		double theta_delta = 0;
		for (Eigen::Index i = 0; i < n; ++i) {
			const double d = theta_new[i] - theta[i];
			if (!std::isnan(d)) {
				theta_delta += d * d;
			}
		}
		epsilon = std::sqrt(beta_delta + theta_delta);
		std::swap(beta, beta_new);
		std::swap(theta, theta_new);
	}
	return theta;
}

//! A fit's coefficients, their variances and the sparse fit's bookkeeping.
struct Params {
	MatrixXd beta;    // n_features x p
	MatrixXd var_hat; // n_features x p
	//! empty when every fit is valid; otherwise which features' fits completed
	std::vector<bool> valid;
};

//! _estimate_params_dense: one least-squares fit for all features.
Params EstimateParamsDense(const MatrixXd &data, const MatrixXd &x, bool biased) {
	const DenseLstsq lstsq = LstsqDense(x);
	MatrixXd beta = lstsq.pinv * data; // p x n_features
	MatrixXd resid = data - x * beta;
	if (biased) {
		const VectorXd theta = resid.rowwise().mean();
		resid.colwise() -= theta;
	}
	resid = resid.array().square().matrix();
	const MatrixXd h2 = lstsq.pinv.transpose().array().square().matrix();
	Params out;
	out.var_hat = resid.transpose() * h2;
	out.beta = beta.transpose();
	return out;
}

//! _estimate_params_sparse with _lstsq_sparse_batch (iterative, match_r): each feature
//! fitted on its observed samples; R's 0.1 stand-in for every missing residual.
Params EstimateParamsSparse(const MatrixXd &data, const MatrixXd &x, const BoolMatrix &missing,
                            const SparseOperators &ops, const FitInfo &info, bool biased) {
	const Eigen::Index n = data.rows(), n_feats = data.cols(), p = x.cols();
	MatrixXd resp = data;
	ZeroMissing(resp, missing);
	Params out;
	out.beta.resize(n_feats, p);
	ApplyPinv(x, resp, ops, out.beta);
	VectorXd theta = VectorXd::Zero(n);
	if (biased) {
		theta = SolveSparseIter(data, x, missing, out.beta, ops, info.valid);
	}
	if (!info.rebases.empty()) {
		RebaseCategorical(out.beta, info.rebases, info.valid);
	}
	// _calc_residual_sparse
	MatrixXd intm = (-(x * out.beta.transpose()) + data).colwise() - theta;
	intm = intm.array().square().matrix();
	ZeroMissing(intm, missing);
	const DenseLstsq lstsq = LstsqDense(x);
	const MatrixXd h2 = lstsq.pinv.transpose().array().square().matrix();
	out.var_hat = intm.transpose() * h2;
	const VectorXd gram2 = lstsq.gram_sum.array().square().matrix();
	for (Eigen::Index f = 0; f < n_feats; ++f) {
		const auto n_missing = static_cast<double>(missing.col(f).count());
		out.var_hat.row(f) += ((0.1 * n_missing) * gram2).transpose();
	}
	if (!info.valid.empty()) {
		// R's failed fits: every residual NA, so every one replaced by 0.1
		for (Eigen::Index f = 0; f < n_feats; ++f) {
			if (!info.valid[f]) {
				out.var_hat.row(f) = ((0.1 * static_cast<double>(n)) * gram2).transpose();
			}
		}
	}
	out.valid = info.valid;
	return out;
}

//! np.var(v, ddof=1, mean=m), then scikit-bio's `or 1.0`
double KappaInit(const std::vector<double> &v, double m) {
	if (v.size() <= 1) {
		return 1.0;
	}
	double ss = 0;
	for (double b : v) {
		ss += (b - m) * (b - m);
	}
	const double var = ss / static_cast<double>(v.size() - 1);
	return var == 0 ? 1.0 : var;
}

struct BiasParams {
	double pi[3];
	double delta, l1, l2, kappa1, kappa2;
};

//! _init_bias_params
BiasParams InitBiasParams(const std::vector<double> &beta) {
	const double e0 = stats::LinearQuantile(beta, 0.125), e1 = stats::LinearQuantile(beta, 0.25),
	             e2 = stats::LinearQuantile(beta, 0.75), e3 = stats::LinearQuantile(beta, 0.875);
	BiasParams p {{0.75, 0.125, 0.125}, 0, 0, 0, 1.0, 1.0};
	std::vector<double> mid, low, high;
	for (double b : beta) {
		if (b >= e1 && b <= e2) {
			mid.push_back(b);
		}
		if (b < e0) {
			low.push_back(b);
		}
		if (b > e3) {
			high.push_back(b);
		}
	}
	p.delta = mid.empty() ? stats::Mean(beta) : stats::Mean(mid);
	if (!low.empty()) {
		p.l1 = stats::Mean(low);
		p.kappa1 = KappaInit(low, p.l1);
	} else {
		p.l1 = *std::min_element(beta.begin(), beta.end());
	}
	if (!high.empty()) {
		p.l2 = stats::Mean(high);
		p.kappa2 = KappaInit(high, p.l2);
	} else {
		p.l2 = *std::max_element(beta.begin(), beta.end());
	}
	return p;
}

struct Bias {
	double delta_em, delta_wls, var_delta;
};

//! _estimate_bias_var: the WLS estimate of the bias and its variance.
Bias EstimateBiasVar(const std::vector<double> &beta, const std::vector<double> &var, const double params[8]) {
	const double pi1 = params[1], pi2 = params[2], l1 = params[4], l2 = params[5], kappa1 = params[6],
	             kappa2 = params[7];
	if (!(pi1 >= 0 && pi1 <= 1) || !(1.0 - pi2 >= 0 && 1.0 - pi2 <= 1)) {
		throw std::invalid_argument("the bias EM produced invalid mixture weights");
	}
	const double q1 = stats::LinearQuantile(beta, pi1), q2 = stats::LinearQuantile(beta, 1.0 - pi2);
	double wls_denom = 0, wls_numer = 0;
	for (size_t j = 0; j < beta.size(); ++j) {
		double nu = var[j], b = beta[j];
		if (beta[j] < q1) {
			nu += kappa1;
			b -= l1;
		}
		if (beta[j] >= q2) {
			nu += kappa2;
			b -= l2;
		}
		const double nu_inv = 1.0 / nu;
		wls_denom += nu_inv;
		wls_numer += nu_inv * b;
	}
	const double denom_inv = 1.0 / wls_denom;
	double var_delta = denom_inv;
	// np.nan_to_num
	if (std::isnan(var_delta)) {
		var_delta = 0.0;
	} else if (std::isinf(var_delta)) {
		var_delta = var_delta > 0 ? std::numeric_limits<double>::max() : std::numeric_limits<double>::lowest();
	}
	return {params[3], wls_numer * denom_inv, var_delta};
}

//! _estimate_bias_em: a three-component Gaussian mixture (null, negative, positive) over
//! one covariate's coefficients, whose null component's mean is the bias delta.
Bias EstimateBiasEm(const std::vector<double> &beta, const std::vector<double> &var, double tol, int max_iter) {
	const size_t n = beta.size();
	const BiasParams init = InitBiasParams(beta);
	double params[8] = {init.pi[0], init.pi[1], init.pi[2], init.delta, init.l1, init.l2, init.kappa1, init.kappa2};
	double updated[8];
	std::vector<double> nu_inv[3], sd_inv[3], ratios[3], resp[3];
	for (int c = 0; c < 3; ++c) {
		nu_inv[c].resize(n);
		sd_inv[c].resize(n);
		ratios[c].resize(n);
		resp[c].resize(n);
	}
	for (size_t j = 0; j < n; ++j) {
		nu_inv[0][j] = 1.0 / var[j];
		sd_inv[0][j] = std::sqrt(nu_inv[0][j]);
		ratios[0][j] = beta[j] / var[j];
	}
	double loss = kInf;
	// scikit-bio's `while loss > tol and it < max_iter`, under which a NaN loss ends the EM
	// as convergence does. A component whose weight reaches 0 gives its mean 0/0, so the
	// loss can be NaN while the parameters the bias estimate uses are finite; NaN mixture
	// weights are refused by EstimateBiasVar, where scikit-bio's np.quantile raises.
	for (int it = 0; loss > tol && it < max_iter; ++it) {
		for (int c = 1; c < 3; ++c) {
			for (size_t j = 0; j < n; ++j) {
				nu_inv[c][j] = 1.0 / (var[j] + params[5 + c]);
				sd_inv[c][j] = std::sqrt(nu_inv[c][j]);
				ratios[c][j] = (beta[j] - params[3 + c]) * nu_inv[c][j];
			}
		}
		const double delta = params[3];
		const double means[3] = {delta, params[4] + delta, params[5] + delta};
		for (size_t j = 0; j < n; ++j) {
			for (int c = 0; c < 3; ++c) {
				double r = beta[j] - means[c];
				r = r * r;
				r *= nu_inv[c][j];
				r *= -0.5;
				r = std::exp(r);
				r *= sd_inv[c][j];
				r *= params[c];
				resp[c][j] = r;
			}
			const double total = resp[0][j] + resp[1][j] + resp[2][j];
			if (total > 0) {
				for (int c = 0; c < 3; ++c) {
					resp[c][j] /= total;
				}
			} else {
				// Every component's density underflowed (a coefficient far out in all
				// three tails). scikit-bio 0.7.4 divides 0 by 0 here and fails later
				// (scikit-bio#2631); the same responsibilities from log densities.
				double log_r[3], top = -kInf;
				for (int c = 0; c < 3; ++c) {
					const double d = beta[j] - means[c];
					log_r[c] = -0.5 * d * d * nu_inv[c][j] + std::log(sd_inv[c][j]) + std::log(params[c]);
					top = std::max(top, log_r[c]);
				}
				double sum = 0;
				for (int c = 0; c < 3; ++c) {
					log_r[c] = std::exp(log_r[c] - top);
					sum += log_r[c];
				}
				for (int c = 0; c < 3; ++c) {
					resp[c][j] = log_r[c] / sum;
				}
			}
		}
		double vdot_ratio = 0, vdot_nu = 0;
		for (int c = 0; c < 3; ++c) {
			updated[c] = stats::Mean(resp[c]);
			for (size_t j = 0; j < n; ++j) {
				vdot_ratio += resp[c][j] * ratios[c][j];
				vdot_nu += resp[c][j] * nu_inv[c][j];
			}
		}
		updated[3] = vdot_ratio / vdot_nu;
		double numer[3] = {0, 0, 0}, denom[3] = {0, 0, 0};
		for (int c = 1; c < 3; ++c) {
			for (size_t j = 0; j < n; ++j) {
				const double w = resp[c][j] * nu_inv[c][j];
				denom[c] += w;
				numer[c] += w * (beta[j] - delta);
			}
		}
		updated[4] = std::min(numer[1] / denom[1], 0.0);
		updated[5] = std::max(numer[2] / denom[2], 0.0);
		for (int c = 1; c < 3; ++c) {
			std::vector<double> &sq = ratios[c];
			for (size_t j = 0; j < n; ++j) {
				const double d = beta[j] - means[c];
				sq[j] = d * d;
			}
			const std::vector<double> &r = resp[c];
			updated[5 + c] = NelderMead1D(
			    [&](double kappa) {
				    double sum = 0;
				    for (size_t j = 0; j < n; ++j) {
					    const double v = var[j] + kappa;
					    sum += r[j] * (sq[j] / v + std::log(v));
				    }
				    return 0.5 * sum;
			    },
			    params[5 + c], 0.0, 1e-8, 1e-8);
		}
		double norm = 0;
		for (int k = 0; k < 8; ++k) {
			norm += (updated[k] - params[k]) * (updated[k] - params[k]);
			params[k] = updated[k];
		}
		loss = std::sqrt(norm);
	}
	return EstimateBiasVar(beta, var, params);
}

void Validate(const MatrixXd &counts, const Design &design, const Options &options) {
	if (counts.rows() < 1 || counts.cols() < 1) {
		throw std::invalid_argument("the table needs at least one sample and one feature");
	}
	if (design.x.rows() != counts.rows() || design.x.cols() < 1 ||
	    static_cast<size_t>(design.x.cols()) != design.names.size()) {
		throw std::invalid_argument("the design does not match the table");
	}
	// Before any per-feature fit: with no more samples than coefficients nothing is left
	// for the residuals, so no p-value can be computed.
	if (design.x.cols() >= design.x.rows()) {
		throw std::invalid_argument("the model has " + std::to_string(design.x.cols()) +
		                            " coefficients (the intercept and each covariate's columns) but only " +
		                            std::to_string(design.x.rows()) +
		                            " samples; it needs more samples than coefficients");
	}
	if (!counts.allFinite() || (counts.array() < 0).any()) {
		throw std::invalid_argument("counts must be finite and non-negative");
	}
	ValidateOptions(options);
}

} // namespace

void ValidateOptions(const Options &options) {
	if (!(options.alpha > 0 && options.alpha < 1)) {
		throw std::invalid_argument("alpha must be between 0 and 1");
	}
	if (!(options.var_quantile >= 0 && options.var_quantile <= 1)) {
		throw std::invalid_argument("var_quantile must be between 0 and 1");
	}
	if (!(options.pseudocount >= 0) || !std::isfinite(options.pseudocount)) {
		throw std::invalid_argument("pseudocount must be a non-negative number");
	}
	if (!(options.tol > 0)) {
		throw std::invalid_argument("tol must be positive");
	}
	if (options.max_iter < 1) {
		throw std::invalid_argument("max_iter must be at least 1");
	}
}

std::vector<double> AdjustPValues(const std::vector<double> &p, PAdjust method) {
	std::vector<double> out(p.size(), kNaN);
	std::vector<size_t> idx;
	for (size_t i = 0; i < p.size(); ++i) {
		if (!std::isnan(p[i])) {
			idx.push_back(i);
		}
	}
	const size_t n = idx.size();
	if (n == 0) {
		return out;
	}
	const double total = static_cast<double>(n);
	if (method == PAdjust::Bonferroni) {
		for (size_t i : idx) {
			out[i] = std::min(p[i] * total, 1.0);
		}
		return out;
	}
	std::vector<size_t> order = idx;
	std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return p[a] < p[b]; });
	std::vector<double> adjusted(n);
	if (method == PAdjust::Holm) {
		for (size_t k = 0; k < n; ++k) {
			adjusted[k] = p[order[k]] * (total - static_cast<double>(k));
			if (k > 0) {
				adjusted[k] = std::max(adjusted[k], adjusted[k - 1]);
			}
		}
		for (auto &a : adjusted) {
			a = std::min(a, 1.0);
		}
	} else {
		// Benjamini-Hochberg (and Benjamini-Yekutieli from it) as scikit-bio's own
		// _adjust_pvalues computes them: p / (k / n), its `values[order] / scale`.
		// stats::FdrBh is scipy's, p * (n / k), which rounds differently in the last bit;
		// each matches its own reference to the bit.
		for (size_t k = 0; k < n; ++k) {
			adjusted[k] = p[order[k]] / (static_cast<double>(k + 1) / total);
		}
		for (size_t k = n - 1; k-- > 0;) {
			adjusted[k] = std::min(adjusted[k], adjusted[k + 1]);
		}
		if (method == PAdjust::BenjaminiYekutieli) {
			double harmonic = 0;
			for (size_t k = 1; k <= n; ++k) {
				harmonic += 1.0 / static_cast<double>(k);
			}
			for (auto &a : adjusted) {
				a = std::min(a * harmonic, 1.0);
			}
		}
	}
	for (size_t k = 0; k < n; ++k) {
		out[order[k]] = adjusted[k];
	}
	return out;
}

Result Ancombc2(const MatrixXd &counts, const Design &design, const Options &options) {
	Validate(counts, design, options);
	const MatrixXd &x = design.x;
	const Eigen::Index n = counts.rows(), n_feats = counts.cols(), p = x.cols();

	Transformed t = TransformData(counts, options.pseudocount);
	SparseOperators ops;
	FitInfo info;
	Params initial;
	if (t.has_missing) {
		ops = BuildOperators(x, t.missing);
		info = RFitInfo(design, t.missing);
		initial = EstimateParamsSparse(t.data, x, t.missing, ops, info, /*biased=*/true);
	} else {
		initial = EstimateParamsDense(t.data, x, /*biased=*/true);
	}
	const std::vector<bool> &valid = initial.valid;

	// the bias of each covariate, over the features whose fit is usable
	VectorXd delta_em(p), var_delta(p);
	for (Eigen::Index c = 0; c < p; ++c) {
		std::vector<double> beta_c, var_c;
		for (Eigen::Index f = 0; f < n_feats; ++f) {
			if (valid.empty() || (valid[f] && std::isfinite(initial.var_hat(f, c)))) {
				beta_c.push_back(initial.beta(f, c));
				var_c.push_back(initial.var_hat(f, c));
			}
		}
		if (beta_c.empty()) {
			throw std::invalid_argument("no estimable features remain for covariate '" + design.names[c] +
			                            "'; a simpler model or a positive pseudocount may help");
		}
		const Bias bias = EstimateBiasEm(beta_c, var_c, options.tol, options.max_iter);
		delta_em[c] = bias.delta_em;
		var_delta[c] = bias.var_delta;
	}

	// _sample_fractions, then correct the data for them
	VectorXd theta_hat(n);
	if (!t.has_missing) {
		const VectorXd beta_mean = initial.beta.colwise().mean().transpose();
		theta_hat = t.data.rowwise().mean();
		theta_hat -= x * beta_mean;
		theta_hat += x * delta_em;
	} else {
		MatrixXd beta_work = initial.beta;
		for (Eigen::Index f = 0; f < n_feats; ++f) {
			if (!valid.empty() && !valid[f]) {
				beta_work.row(f).setZero();
			}
		}
		MatrixXd intm = x * beta_work.transpose();
		const VectorXd bias = x * delta_em;
		for (Eigen::Index f = 0; f < n_feats; ++f) {
			if (valid.empty() || valid[f]) {
				intm.col(f) -= bias;
			}
		}
		intm = -(intm - t.data);
		for (Eigen::Index i = 0; i < n; ++i) {
			double sum = 0, count = 0;
			for (Eigen::Index f = 0; f < n_feats; ++f) {
				if (!std::isnan(intm(i, f))) {
					sum += intm(i, f);
					++count;
				}
			}
			theta_hat[i] = count > 0 ? sum / count : kNaN;
		}
	}
	t.data.colwise() -= theta_hat;

	// the final fit, on bias-corrected data
	Params fit = t.has_missing ? EstimateParamsSparse(t.data, x, t.missing, ops, info, /*biased=*/false)
	                           : EstimateParamsDense(t.data, x, /*biased=*/false);

	// _adjust_variance
	for (Eigen::Index c = 0; c < p; ++c) {
		const double sd_delta = std::sqrt(var_delta[c]);
		for (Eigen::Index f = 0; f < n_feats; ++f) {
			const double s = std::sqrt(fit.var_hat(f, c)) + sd_delta;
			fit.var_hat(f, c) = s * s;
		}
		if (options.var_quantile != 0) {
			std::vector<double> column(fit.var_hat.col(c).data(), fit.var_hat.col(c).data() + n_feats);
			fit.var_hat.col(c).array() += stats::LinearQuantile(std::move(column), options.var_quantile);
		}
	}

	// residual degrees of freedom: observed samples less the (masked) design's rank
	VectorXd dof(n_feats);
	for (Eigen::Index f = 0; f < n_feats; ++f) {
		if (t.has_missing) {
			const auto n_valid = static_cast<double>(n - t.missing.col(f).count());
			const auto rank = static_cast<double>(ops.rank[f]);
			dof[f] = n_valid > rank ? n_valid - rank : kNaN;
		} else {
			dof[f] = n > p ? static_cast<double>(n - p) : kNaN;
		}
	}

	// _calc_statistics
	Result r;
	r.log_fc = fit.beta;
	r.se = fit.var_hat.array().sqrt().matrix();
	r.w.resize(n_feats, p);
	r.p_value.resize(n_feats, p);
	r.q_value.resize(n_feats, p);
	r.significant.resize(n_feats, p);
	for (Eigen::Index f = 0; f < n_feats; ++f) {
		const bool estimable = valid.empty() || valid[f];
		for (Eigen::Index c = 0; c < p; ++c) {
			if (!estimable) {
				r.log_fc(f, c) = kNaN;
				r.se(f, c) = kNaN;
			}
			r.w(f, c) = r.log_fc(f, c) / r.se(f, c);
			r.p_value(f, c) = estimable ? 2.0 * miint::absquant::StudentTSurvival(std::abs(r.w(f, c)), dof[f]) : 1.0;
		}
	}
	for (Eigen::Index c = 0; c < p; ++c) {
		std::vector<double> column(r.p_value.col(c).data(), r.p_value.col(c).data() + n_feats);
		const std::vector<double> q = AdjustPValues(column, options.p_adjust);
		for (Eigen::Index f = 0; f < n_feats; ++f) {
			r.q_value(f, c) = q[f];
			r.significant(f, c) = q[f] <= options.alpha;
		}
	}
	return r;
}

} // namespace ancombc
} // namespace miint
