#include "rpca_core.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Dense>

// Ported/adapted from gemelli 0.0.13 (BSD-3-Clause), Copyright (c) 2019,
// Cameron Martino. rpca_core.hpp lists the modules ported and what follows
// gemelli and what does not; THIRD_PARTY_LICENSES.md holds the license.
namespace miint::rpca {

namespace {

using RowMajorMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using Eigen::Map;
using Eigen::MatrixXd;
using Eigen::VectorXd;

constexpr uint32_t NONE = UINT32_MAX;

// gemelli's OptSpace constants (gemelli.optspace.OptSpace's defaults).
constexpr double STEP_SIZE = 10000.0;
constexpr int RESOLUTION_LIMIT = 20;
constexpr double INITIAL_LINE = -0.1;
// numpy.linalg.lstsq's rcond in gemelli's singular_values.
constexpr double LSTSQ_RCOND = 1e-12;

// The initial SVD's subspace iteration: extra vectors beyond k (which speed
// convergence), the residual it stops at, relative to the largest singular
// value, and the most iterations it runs.
constexpr uint32_t SUBSPACE_OVERSAMPLING = 10;
constexpr double SUBSPACE_TOL = 1e-13;
constexpr int SUBSPACE_MAX_ITERATIONS = 1000;
// A residual that has stopped falling is at rounding's floor, which grows with
// the table's size; below this (relative to the largest singular value) such a
// start is accepted, though above SUBSPACE_TOL.
constexpr double SUBSPACE_FLOOR_TOL = 1e-9;

// The residual U S V^T - obs at each observed entry, in obs's order.
// The factors are n x k with k small; the loops over the observed entries read
// whole rows, so they work on row-major copies, whose rows are contiguous (a
// column-major row is k reads n apart).
std::vector<double> Residual(const SparseRows &obs, const MatrixXd &U, const MatrixXd &S, const MatrixXd &V) {
	const RowMajorMatrix US = U * S;
	const RowMajorMatrix Vr = V;
	std::vector<double> res(obs.nnz());
	for (uint32_t r = 0; r < obs.n; ++r) {
		const auto us = US.row(r);
		for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
			res[e] = us.dot(Vr.row(obs.col[e])) - obs.val[e];
		}
	}
	return res;
}

double SumOfSquares(const std::vector<double> &x) {
	double acc = 0.0;
	for (double v : x) {
		acc += v * v;
	}
	return acc;
}

// Each row's squared norm over 2 step_size k: gemelli's grassmann_manifold_*'s `step`.
VectorXd ManifoldStep(const MatrixXd &X) {
	return X.rowwise().squaredNorm() / (2.0 * STEP_SIZE * static_cast<double>(X.cols()));
}

// gemelli's grassmann_manifold_one: the penalty that keeps rows from growing.
double ManifoldPenalty(const MatrixXd &X) {
	const VectorXd step = ManifoldStep(X);
	double acc = 0.0;
	for (Eigen::Index i = 0; i < step.size(); ++i) {
		if (step[i] >= 1.0) {
			const double v = std::exp((step[i] - 1.0) * (step[i] - 1.0)) - 1.0;
			if (!std::isinf(v)) {
				acc += v;
			}
		}
	}
	return acc;
}

// gemelli's grassmann_manifold_two: the penalty's gradient.
MatrixXd ManifoldGradient(const MatrixXd &X) {
	const VectorXd step = ManifoldStep(X);
	const double k = static_cast<double>(X.cols());
	MatrixXd out(X.rows(), X.cols());
	for (Eigen::Index i = 0; i < step.size(); ++i) {
		const double g = std::max(0.0, 2.0 * std::exp((step[i] - 1.0) * (step[i] - 1.0)) * (step[i] - 1.0));
		out.row(i) = X.row(i) * (g / (STEP_SIZE * k));
	}
	return out;
}

// gemelli's cost_function, from the residual of (U, S, V).
double Cost(const std::vector<double> &res, const MatrixXd &U, const MatrixXd &V, double rho) {
	return SumOfSquares(res) / 2.0 + rho * ManifoldPenalty(V) + rho * ManifoldPenalty(U);
}

// gemelli's singular_values: the S that best fits obs ~ U S V^T on the observed
// entries, by least squares over S's k^2 entries.
MatrixXd SingularValues(const SparseRows &obs, const MatrixXd &U, const MatrixXd &V) {
	const Eigen::Index k = U.cols();
	// A[a k + b, j k + i] = sum over observed (r, c) of U[r,a] U[r,i] V[c,b] V[c,j]
	// C[a k + b]           = sum over observed (r, c) of U[r,a] obs[r,c] V[c,b]
	MatrixXd A = MatrixXd::Zero(k * k, k * k);
	VectorXd C = VectorXd::Zero(k * k);
	const RowMajorMatrix Vr = V;
	MatrixXd P(k, k);
	VectorXd W(k);
	for (uint32_t r = 0; r < obs.n; ++r) {
		if (obs.row_start[r] == obs.row_start[r + 1]) {
			continue;
		}
		P.setZero();
		W.setZero();
		for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
			const auto v = Vr.row(obs.col[e]);
			P.noalias() += v.transpose() * v;
			W.noalias() += obs.val[e] * v.transpose();
		}
		const VectorXd u = U.row(r).transpose();
		for (Eigen::Index a = 0; a < k; ++a) {
			const double ua = u[a];
			for (Eigen::Index b = 0; b < k; ++b) {
				C[a * k + b] += ua * W[b];
				const Eigen::Index row = a * k + b;
				for (Eigen::Index i = 0; i < k; ++i) {
					const double uai = ua * u[i];
					for (Eigen::Index j = 0; j < k; ++j) {
						A(row, j * k + i) += uai * P(b, j);
					}
				}
			}
		}
	}
	Eigen::JacobiSVD<MatrixXd> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);
	svd.setThreshold(LSTSQ_RCOND);
	const VectorXd s = svd.solve(C);
	// S = s.reshape(k, k).T
	MatrixXd S(k, k);
	for (Eigen::Index i = 0; i < k; ++i) {
		for (Eigen::Index j = 0; j < k; ++j) {
			S(i, j) = s[j * k + i];
		}
	}
	return S;
}

// obs X (n x b) and obs^T Y (m x b).
MatrixXd Times(const SparseRows &obs, const MatrixXd &X) {
	const RowMajorMatrix Xr = X;
	RowMajorMatrix out = RowMajorMatrix::Zero(obs.n, X.cols());
	for (uint32_t r = 0; r < obs.n; ++r) {
		auto row = out.row(r);
		for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
			row += obs.val[e] * Xr.row(obs.col[e]);
		}
	}
	return out;
}

MatrixXd TransposeTimes(const SparseRows &obs, const MatrixXd &Y) {
	const RowMajorMatrix Yr = Y;
	RowMajorMatrix out = RowMajorMatrix::Zero(obs.m, Y.cols());
	for (uint32_t r = 0; r < obs.n; ++r) {
		const auto y = Yr.row(r);
		for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
			out.row(obs.col[e]) += obs.val[e] * y;
		}
	}
	return out;
}

// obs^T obs X (m x b) in one pass over obs's rows: each row's obs_r X, then that
// back out along the row, with no n x b intermediate.
MatrixXd GramTimes(const SparseRows &obs, const MatrixXd &X) {
	const RowMajorMatrix Xr = X;
	RowMajorMatrix out = RowMajorMatrix::Zero(obs.m, X.cols());
	Eigen::RowVectorXd t(X.cols());
	for (uint32_t r = 0; r < obs.n; ++r) {
		t.setZero();
		for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
			t += obs.val[e] * Xr.row(obs.col[e]);
		}
		for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
			out.row(obs.col[e]) += obs.val[e] * t;
		}
	}
	return out;
}

// An orthonormal basis of X's columns (thin Householder QR).
MatrixXd Orthonormalize(const MatrixXd &X) {
	Eigen::HouseholderQR<MatrixXd> qr(X);
	return qr.householderQ() * MatrixXd::Identity(X.rows(), X.cols());
}

// splitmix64's constants (Steele, Lea & Flood 2014): the golden-ratio increment
// and the two multipliers of its finalizer.
constexpr uint64_t SPLITMIX_GAMMA = 0x9E3779B97F4A7C15ULL;
constexpr uint64_t SPLITMIX_MIX1 = 0xBF58476D1CE4E5B9ULL;
constexpr uint64_t SPLITMIX_MIX2 = 0x94D049BB133111EBULL;
// 2^-52: the top 53 bits as a double in [0, 2), so x * this - 1 is in [-1, 1).
constexpr double TWO_TO_MINUS_52 = 0x1.0p-52;

// A fixed start in [-1, 1), the same on every platform (splitmix64 of the
// position), so the initial SVD does not depend on a seed or a library's RNG.
MatrixXd FixedStart(uint32_t rows, uint32_t cols) {
	MatrixXd out(rows, cols);
	for (uint32_t r = 0; r < rows; ++r) {
		for (uint32_t c = 0; c < cols; ++c) {
			uint64_t z = (static_cast<uint64_t>(r) * cols + c + 1) * SPLITMIX_GAMMA;
			z = (z ^ (z >> 30)) * SPLITMIX_MIX1;
			z = (z ^ (z >> 27)) * SPLITMIX_MIX2;
			z ^= z >> 31;
			out(r, c) = static_cast<double>(z >> 11) * TWO_TO_MINUS_52 - 1.0;
		}
	}
	return out;
}

// The k leading singular triplets of the observed entries as a matrix (missing
// entries zero), OptSpace's start (see rpca_core.hpp): block subspace iteration
// on obs^T obs with Rayleigh-Ritz, k + SUBSPACE_OVERSAMPLING vectors wide.
// O(nnz b) a step for a block of b vectors; with b = min(n, m), one step is exact.
void LeadingSingularVectors(const SparseRows &obs, uint32_t k, MatrixXd &U, MatrixXd &V) {
	const uint32_t b = std::min({obs.n, obs.m, k + SUBSPACE_OVERSAMPLING});
	MatrixXd Q = Orthonormalize(GramTimes(obs, FixedStart(obs.m, b)));
	double previous = std::numeric_limits<double>::infinity();
	for (int iter = 0;; ++iter) {
		// Rayleigh-Ritz: obs Q = W diag(s) Z^T, so obs ~ W diag(s) (Q Z)^T
		Eigen::JacobiSVD<MatrixXd> small(Times(obs, Q), Eigen::ComputeThinU | Eigen::ComputeThinV);
		U = small.matrixU().leftCols(k);
		V = Q * small.matrixV().leftCols(k);
		const VectorXd s = small.singularValues().head(k);
		const MatrixXd OtU = TransposeTimes(obs, U); // obs^T U
		const double residual = (OtU - V * s.asDiagonal()).colwise().norm().maxCoeff();
		if (b == std::min(obs.n, obs.m) || residual <= SUBSPACE_TOL * s[0] ||
		    (residual >= previous && residual <= SUBSPACE_FLOOR_TOL * s[0])) {
			return;
		}
		if (iter == SUBSPACE_MAX_ITERATIONS) {
			throw std::invalid_argument("OptSpace: the initial SVD did not converge in " +
			                            std::to_string(SUBSPACE_MAX_ITERATIONS) + " steps (residual " +
			                            std::to_string(residual / s[0]) + " of the largest singular value)");
		}
		previous = residual;
		Q = Orthonormalize(GramTimes(obs, Q));
	}
}

// Flip each column of `primary` (and the same column of `secondary`, if given)
// so the column's largest-magnitude entry, the first of any tie, is positive.
void FixSigns(RowMajorMatrix &primary, RowMajorMatrix *secondary = nullptr) {
	for (Eigen::Index a = 0; a < primary.cols(); ++a) {
		Eigen::Index best = 0;
		for (Eigen::Index r = 1; r < primary.rows(); ++r) {
			if (std::abs(primary(r, a)) > std::abs(primary(best, a))) {
				best = r;
			}
		}
		if (primary.rows() > 0 && primary(best, a) < 0.0) {
			primary.col(a) *= -1.0;
			if (secondary) {
				secondary->col(a) *= -1.0;
			}
		}
	}
}

std::vector<double> ToRowMajor(const MatrixXd &X) {
	std::vector<double> out(static_cast<size_t>(X.rows()) * X.cols());
	Map<RowMajorMatrix>(out.data(), X.rows(), X.cols()) = X;
	return out;
}

std::string RowName(uint32_t r) {
	return "row " + std::to_string(r);
}

} // namespace

SparseRows Rclr(const SparseRows &values, const double *weights) {
	if (weights) {
		for (uint32_t c = 0; c < values.m; ++c) {
			if (!std::isfinite(weights[c]) || weights[c] < 0.0) {
				throw std::invalid_argument("rclr: weights must be finite and non-negative");
			}
		}
	}
	SparseRows out;
	out.n = values.n;
	out.m = values.m;
	out.row_start.reserve(values.n + 1);
	out.col.reserve(values.nnz());
	out.val.reserve(values.nnz());
	for (uint32_t r = 0; r < values.n; ++r) {
		const size_t begin = values.row_start[r], end = values.row_start[r + 1];
		double total = 0.0;
		for (size_t e = begin; e < end; ++e) {
			const double v = values.val[e];
			if (!std::isfinite(v)) {
				throw std::invalid_argument("rclr: values must be finite (" + RowName(r) + ")");
			}
			if (v < 0.0) {
				throw std::invalid_argument("rclr: values must be non-negative (" + RowName(r) + ")");
			}
			total += v;
		}
		// part = closure(x), then closure(part * w) when weighted
		const size_t first = out.val.size();
		double weighted = 0.0;
		for (size_t e = begin; e < end && total > 0.0; ++e) {
			double part = values.val[e] / total;
			if (weights) {
				part *= weights[values.col[e]];
			}
			if (part > 0.0) {
				out.col.push_back(values.col[e]);
				out.val.push_back(part);
				weighted += part;
			}
		}
		double log_sum = 0.0;
		for (size_t e = first; e < out.val.size(); ++e) {
			out.val[e] = std::log(weights ? out.val[e] / weighted : out.val[e]);
			log_sum += out.val[e];
		}
		if (!std::isfinite(total)) {
			throw std::invalid_argument("rclr: " + RowName(r) + "'s sum overflows");
		}
		const double mean = log_sum / static_cast<double>(out.val.size() - first);
		for (size_t e = first; e < out.val.size(); ++e) {
			out.val[e] -= mean;
		}
		out.row_start.push_back(out.val.size());
	}
	return out;
}

OptSpaceFit OptSpace(const SparseRows &input, uint32_t k, uint32_t max_iterations, double tol) {
	const uint32_t n = input.n, m = input.m;
	if (k < 2) {
		throw std::invalid_argument("OptSpace: n_components must be at least 2");
	}
	if (static_cast<uint64_t>(k) + 1 > std::min(n, m)) {
		throw std::invalid_argument("OptSpace: n_components (" + std::to_string(k) +
		                            ") must be at most 1 less than the smaller of the matrix's dimensions (" +
		                            std::to_string(n) + " x " + std::to_string(m) + ")");
	}
	if (max_iterations < 1) {
		throw std::invalid_argument("OptSpace: max_iterations must be at least 1");
	}
	// exact zeros are missing too, as gemelli's mask = |obs| > 0
	SparseRows obs;
	obs.n = n;
	obs.m = m;
	obs.row_start.reserve(n + 1);
	double sum_sq = 0.0;
	for (uint32_t r = 0; r < n; ++r) {
		for (size_t e = input.row_start[r]; e < input.row_start[r + 1]; ++e) {
			const double v = input.val[e];
			if (!std::isfinite(v)) {
				throw std::invalid_argument("OptSpace: the matrix has a non-finite value");
			}
			sum_sq += v * v; // a zero adds nothing
			if (v != 0.0) {
				obs.col.push_back(input.col[e]);
				obs.val.push_back(v);
			}
		}
		obs.row_start.push_back(obs.val.size());
	}
	if (obs.nnz() == 0) {
		throw std::invalid_argument("OptSpace: the matrix has no observed value");
	}
	const double nnz = static_cast<double>(obs.nnz());
	const double eps = nnz / std::sqrt(static_cast<double>(m) * static_cast<double>(n));
	const double rescal = std::sqrt(nnz * k / sum_sq);
	for (double &v : obs.val) {
		v *= rescal;
	}
	const double rho = eps * n;

	MatrixXd U, V;
	LeadingSingularVectors(obs, k, U, V);
	U *= std::sqrt(static_cast<double>(n));
	V *= std::sqrt(static_cast<double>(m));
	MatrixXd S = SingularValues(obs, U, V);

	std::vector<double> res = Residual(obs, U, S, V); // imputed - obs, at (U, S, V)
	for (uint32_t iter = 0; iter < max_iterations; ++iter) {
		// gemelli's gradient_decent
		const RowMajorMatrix US = U * S;
		const RowMajorMatrix VS = V * S.transpose();
		RowMajorMatrix EVr = RowMajorMatrix::Zero(n, k);  // ((imputed - obs) o mask) VS
		RowMajorMatrix EtUr = RowMajorMatrix::Zero(m, k); // ((imputed - obs) o mask)^T US
		for (uint32_t r = 0; r < n; ++r) {
			auto ev = EVr.row(r);
			const auto us = US.row(r);
			for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
				ev += res[e] * VS.row(obs.col[e]);
				EtUr.row(obs.col[e]) += res[e] * us;
			}
		}
		const MatrixXd EV = EVr, EtU = EtUr;
		const MatrixXd Qu = -(U.transpose() * EV) / static_cast<double>(n);
		const MatrixXd Qv = -(V.transpose() * EtU) / static_cast<double>(m);
		const MatrixXd U_update = EV + U * Qu + rho * ManifoldGradient(U);
		const MatrixXd V_update = EtU + V * Qv + rho * ManifoldGradient(V);

		// gemelli's line_search: halve a negative step until the cost falls enough
		const double norm_update = U_update.squaredNorm() + V_update.squaredNorm();
		const double cost0 = Cost(res, U, V, rho);
		double line = INITIAL_LINE;
		for (int t = 0; t < RESOLUTION_LIMIT; ++t) {
			const MatrixXd U_try = U + line * U_update;
			const MatrixXd V_try = V + line * V_update;
			if (Cost(Residual(obs, U_try, S, V_try), U_try, V_try, rho) - cost0 <= 0.5 * line * norm_update) {
				break;
			}
			line /= 2.0;
		}
		// U - sign * line * U_update, with gemelli's sign = -1
		U += line * U_update;
		V += line * V_update;
		S = SingularValues(obs, U, V);
		res = Residual(obs, U, S, V);
		if (std::sqrt(SumOfSquares(res)) / std::sqrt(nnz) < tol) {
			break;
		}
	}
	S /= rescal;
	if (!U.allFinite() || !S.allFinite() || !V.allFinite()) {
		throw std::invalid_argument("OptSpace: the fit diverged (a factor became non-finite)");
	}

	// svd_sort: order by S's diagonal, largest first
	std::vector<Eigen::Index> idx(k);
	for (uint32_t a = 0; a < k; ++a) {
		idx[a] = a;
	}
	std::stable_sort(idx.begin(), idx.end(), [&](Eigen::Index a, Eigen::Index b) { return S(a, a) > S(b, b); });
	MatrixXd S_sorted(k, k), U_sorted(n, k), V_sorted(m, k);
	for (uint32_t a = 0; a < k; ++a) {
		const Eigen::Index from = idx[a];
		for (uint32_t b = 0; b < k; ++b) {
			S_sorted(a, b) = S(from, idx[b]);
		}
		U_sorted.col(a) = U.col(from);
		V_sorted.col(a) = V.col(from);
	}

	OptSpaceFit fit;
	fit.n = n;
	fit.m = m;
	fit.k = k;
	fit.U = ToRowMajor(U_sorted);
	fit.S = ToRowMajor(S_sorted);
	fit.V = ToRowMajor(V_sorted);
	return fit;
}

Ordination Rpca(const SparseRows &rclr, uint32_t k, uint32_t max_iterations) {
	const OptSpaceFit fit = OptSpace(rclr, k, max_iterations);
	const uint32_t n = fit.n, m = fit.m;
	const MatrixXd U = Map<const RowMajorMatrix>(fit.U.data(), n, k);
	const MatrixXd S = Map<const RowMajorMatrix>(fit.S.data(), k, k);
	const MatrixXd V = Map<const RowMajorMatrix>(fit.V.data(), m, k);

	// X = U S V^T, columns then rows centered, is Uc S Vc^T with U's and V's
	// columns centered: its SVD comes from the k x k core between their QRs.
	const MatrixXd Uc = U.rowwise() - U.colwise().mean();
	const MatrixXd Vc = V.rowwise() - V.colwise().mean();
	Eigen::HouseholderQR<MatrixXd> qu(Uc), qv(Vc);
	const MatrixXd Qa = qu.householderQ() * MatrixXd::Identity(n, k);
	const MatrixXd Qb = qv.householderQ() * MatrixXd::Identity(m, k);
	const MatrixXd Ra = qu.matrixQR().topRows(k).triangularView<Eigen::Upper>();
	const MatrixXd Rb = qv.matrixQR().topRows(k).triangularView<Eigen::Upper>();
	Eigen::JacobiSVD<MatrixXd> core(Ra * S * Rb.transpose(), Eigen::ComputeFullU | Eigen::ComputeFullV);

	RowMajorMatrix samples = Qa * core.matrixU();
	RowMajorMatrix features = Qb * core.matrixV();
	FixSigns(samples, &features);

	// the sample weights on their principal axes: U W for U = P diag(s) W^T, an
	// orthogonal rotation, so the distances between rows are unchanged
	Eigen::JacobiSVD<MatrixXd> axes(U, Eigen::ComputeThinV);
	RowMajorMatrix weights = U * axes.matrixV();
	FixSigns(weights);

	Ordination ord;
	ord.n = n;
	ord.m = m;
	ord.k = k;
	ord.samples.assign(samples.data(), samples.data() + samples.size());
	ord.features.assign(features.data(), features.data() + features.size());
	ord.sample_weights.assign(weights.data(), weights.data() + weights.size());
	const VectorXd s = core.singularValues();
	const double total = s.squaredNorm();
	for (uint32_t a = 0; a < k; ++a) {
		ord.singular_values.push_back(s[a]);
		ord.proportion_explained.push_back(total > 0.0 ? s[a] * s[a] / total : 0.0);
	}
	return ord;
}

double RowDistance(const std::vector<double> &points, uint32_t k, uint32_t i, uint32_t j) {
	const double *a = points.data() + static_cast<size_t>(i) * k;
	const double *b = points.data() + static_cast<size_t>(j) * k;
	double acc = 0.0;
	for (uint32_t c = 0; c < k; ++c) {
		const double diff = a[c] - b[c];
		acc += diff * diff;
	}
	return std::sqrt(acc);
}

NodeFeatures BuildNodeFeatures(const TreeIndex &tree, const std::vector<double> &branch_length,
                               const std::vector<uint32_t> &tip_of_column, const SparseRows &counts) {
	const size_t size = tree.size();
	const uint32_t n = counts.n;
	if (branch_length.size() != size || tip_of_column.size() != counts.m) {
		throw std::invalid_argument("phylogenetic rpca: the tree's lengths or the columns differ in size");
	}
	// the sheared tree: every node on a used tip's path to the root, by local index
	std::vector<uint32_t> local(size, NONE);
	std::vector<uint32_t> nodes;
	for (uint32_t j = 0; j < counts.m; ++j) {
		const uint32_t tip = tip_of_column[j];
		if (tip >= size) {
			throw std::invalid_argument("phylogenetic rpca: column " + std::to_string(j) + " names no node");
		}
		if (!tree.is_tip(tip)) {
			throw std::invalid_argument("phylogenetic rpca: column " + std::to_string(j) + " names an internal node");
		}
		if (local[tip] != NONE) {
			throw std::invalid_argument("phylogenetic rpca: two columns name the same tip");
		}
		for (uint32_t v = tip; v != TreeIndex::NO_PARENT && local[v] == NONE; v = tree.parent(v)) {
			local[v] = 0;
			nodes.push_back(v);
		}
	}
	std::sort(nodes.begin(), nodes.end());
	const auto p = static_cast<uint32_t>(nodes.size());
	for (uint32_t i = 0; i < p; ++i) {
		local[nodes[i]] = i;
	}
	std::vector<uint32_t> up(p, NONE);    // local parent
	std::vector<uint32_t> children(p, 0); // children in the sheared tree
	for (uint32_t i = 0; i < p; ++i) {
		const uint32_t par = tree.parent(nodes[i]);
		if (par != TreeIndex::NO_PARENT) {
			up[i] = local[par];
			++children[up[i]];
		}
	}
	// local nodes, children before parents (descending preorder), and each one's place in that order
	std::vector<uint32_t> bottom_up(p);
	for (uint32_t i = 0; i < p; ++i) {
		bottom_up[i] = i;
	}
	std::sort(bottom_up.begin(), bottom_up.end(),
	          [&](uint32_t a, uint32_t b) { return tree.pre(nodes[a]) > tree.pre(nodes[b]); });
	std::vector<uint32_t> rank(p);
	for (uint32_t i = 0; i < p; ++i) {
		rank[bottom_up[i]] = i;
	}
	std::vector<uint32_t> tip_local(counts.m);
	for (uint32_t j = 0; j < counts.m; ++j) {
		tip_local[j] = local[tip_of_column[j]];
	}

	// each node's total count: the sum of its used tips'
	std::vector<double> total(p, 0.0);
	for (uint32_t r = 0; r < n; ++r) {
		for (size_t e = counts.row_start[r]; e < counts.row_start[r + 1]; ++e) {
			const double v = counts.val[e];
			if (!std::isfinite(v) || v < 0.0) {
				throw std::invalid_argument("phylogenetic rpca: counts must be finite and non-negative");
			}
			total[tip_local[counts.col[e]]] += v;
		}
	}
	for (uint32_t i : bottom_up) {
		if (up[i] != NONE) {
			total[up[i]] += total[i];
		}
	}
	// a node with one child is collapsed into it; the rest keep their length plus
	// that of the single-child chain above them
	auto length_of = [&](uint32_t i) {
		const double len = branch_length[nodes[i]];
		if (std::isnan(len)) {
			return 0.0;
		}
		if (len < 0.0) {
			throw std::invalid_argument("phylogenetic rpca: a branch length is negative");
		}
		return len;
	};
	std::vector<int64_t> column_of(p, -1);
	for (uint32_t j = 0; j < counts.m; ++j) {
		column_of[tip_local[j]] = j;
	}
	NodeFeatures out;
	std::vector<uint32_t> feature_of(p, NONE);
	for (uint32_t i = 0; i < p; ++i) {
		if (children[i] == 1) {
			continue;
		}
		double len = length_of(i);
		for (uint32_t a = up[i]; a != NONE && children[a] == 1; a = up[a]) {
			len += length_of(a);
		}
		if (std::isinf(len)) {
			throw std::invalid_argument("phylogenetic rpca: a branch length is infinite, or a chain of them overflows");
		}
		if (!(len > 0.0) || !(total[i] > 0.0)) {
			continue;
		}
		feature_of[i] = static_cast<uint32_t>(out.node.size());
		out.node.push_back(nodes[i]);
		out.branch_length.push_back(len);
		out.column.push_back(column_of[i]);
	}
	if (out.node.empty()) {
		throw std::invalid_argument("phylogenetic rpca: no node above the table's tips has a positive branch length");
	}

	// each sample's node counts, over only the nodes above its own tips
	SparseRows &nc = out.counts;
	nc.n = n;
	nc.m = static_cast<uint32_t>(out.node.size());
	nc.row_start.reserve(n + 1);
	std::vector<double> acc(p, 0.0);
	std::vector<bool> touched(p, false);
	std::vector<uint32_t> path;
	std::vector<std::pair<uint32_t, double>> row;
	for (uint32_t r = 0; r < n; ++r) {
		path.clear();
		for (size_t e = counts.row_start[r]; e < counts.row_start[r + 1]; ++e) {
			const uint32_t t = tip_local[counts.col[e]];
			acc[t] += counts.val[e];
			for (uint32_t v = t; v != NONE && !touched[v]; v = up[v]) {
				touched[v] = true;
				path.push_back(v);
			}
		}
		std::sort(path.begin(), path.end(), [&](uint32_t a, uint32_t b) { return rank[a] < rank[b]; });
		row.clear();
		for (uint32_t v : path) {
			if (up[v] != NONE) {
				acc[up[v]] += acc[v];
			}
			if (feature_of[v] != NONE && acc[v] > 0.0) {
				row.emplace_back(feature_of[v], acc[v]);
			}
		}
		for (uint32_t v : path) {
			acc[v] = 0.0;
			touched[v] = false;
		}
		std::sort(row.begin(), row.end());
		for (const auto &cell : row) {
			nc.col.push_back(cell.first);
			nc.val.push_back(cell.second);
		}
		nc.row_start.push_back(nc.val.size());
	}
	return out;
}

} // namespace miint::rpca
