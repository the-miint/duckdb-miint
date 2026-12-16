#include "rpca_core.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Eigen/Dense>

namespace miint::rpca {

namespace {

using RowMajorMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using Eigen::Map;
using Eigen::MatrixXd;
using Eigen::VectorXd;

constexpr uint32_t NO_PARENT = UINT32_MAX;

// gemelli's OptSpace constants (gemelli.optspace.OptSpace's defaults).
constexpr double STEP_SIZE = 10000.0;
constexpr int RESOLUTION_LIMIT = 20;
constexpr double INITIAL_LINE = -0.1;
// numpy.linalg.lstsq's rcond in gemelli's singular_values.
constexpr double LSTSQ_RCOND = 1e-12;

// The observed entries of a matrix, by row: row r's entries are
// [row_start[r], row_start[r + 1]) of `col` and `val`.
struct Observed {
	uint32_t n = 0;
	uint32_t m = 0;
	std::vector<size_t> row_start;
	std::vector<uint32_t> col;
	std::vector<double> val;

	size_t nnz() const {
		return val.size();
	}
};

// The residual U S V^T - obs at each observed entry, in Observed's order.
std::vector<double> Residual(const Observed &obs, const MatrixXd &U, const MatrixXd &S, const MatrixXd &V) {
	const MatrixXd US = U * S;
	std::vector<double> res(obs.nnz());
	for (uint32_t r = 0; r < obs.n; ++r) {
		for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
			res[e] = US.row(r).dot(V.row(obs.col[e])) - obs.val[e];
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

// gemelli's cost_function.
double Cost(const Observed &obs, const MatrixXd &U, const MatrixXd &S, const MatrixXd &V, double rho) {
	return SumOfSquares(Residual(obs, U, S, V)) / 2.0 + rho * ManifoldPenalty(V) + rho * ManifoldPenalty(U);
}

// gemelli's singular_values: the S that best fits obs ~ U S V^T on the observed
// entries, by least squares over S's k^2 entries.
MatrixXd SingularValues(const Observed &obs, const MatrixXd &U, const MatrixXd &V) {
	const Eigen::Index k = U.cols();
	// A[a k + b, j k + i] = sum over observed (r, c) of U[r,a] U[r,i] V[c,b] V[c,j]
	// C[a k + b]           = sum over observed (r, c) of U[r,a] obs[r,c] V[c,b]
	MatrixXd A = MatrixXd::Zero(k * k, k * k);
	VectorXd C = VectorXd::Zero(k * k);
	MatrixXd P(k, k);
	VectorXd W(k);
	for (uint32_t r = 0; r < obs.n; ++r) {
		if (obs.row_start[r] == obs.row_start[r + 1]) {
			continue;
		}
		P.setZero();
		W.setZero();
		for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
			const auto v = V.row(obs.col[e]);
			P.noalias() += v.transpose() * v;
			W.noalias() += obs.val[e] * v.transpose();
		}
		const auto u = U.row(r);
		for (Eigen::Index a = 0; a < k; ++a) {
			for (Eigen::Index b = 0; b < k; ++b) {
				C[a * k + b] += u[a] * W[b];
				for (Eigen::Index i = 0; i < k; ++i) {
					for (Eigen::Index j = 0; j < k; ++j) {
						A(a * k + b, j * k + i) += u[a] * u[i] * P(b, j);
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

// The k leading left and right singular vectors of the observed entries as a
// dense matrix (missing entries zero), from an eigendecomposition of its Gram
// matrix over the smaller dimension. Exact where gemelli's ARPACK start is random.
void LeadingSingularVectors(const Observed &obs, uint32_t k, MatrixXd &U, MatrixXd &V) {
	const uint32_t n = obs.n, m = obs.m;
	const bool by_rows = n <= m; // the Gram matrix is n x n when true, m x m otherwise
	const uint32_t d = by_rows ? n : m;
	MatrixXd G = MatrixXd::Zero(d, d);
	if (by_rows) {
		// G = D D^T: pairs of rows that share a column
		std::vector<std::vector<std::pair<uint32_t, double>>> by_col(m);
		for (uint32_t r = 0; r < n; ++r) {
			for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
				by_col[obs.col[e]].emplace_back(r, obs.val[e]);
			}
		}
		for (const auto &entries : by_col) {
			for (size_t x = 0; x < entries.size(); ++x) {
				for (size_t y = x; y < entries.size(); ++y) {
					G(entries[y].first, entries[x].first) += entries[x].second * entries[y].second;
				}
			}
		}
	} else {
		// G = D^T D: pairs of columns that share a row
		for (uint32_t r = 0; r < n; ++r) {
			for (size_t x = obs.row_start[r]; x < obs.row_start[r + 1]; ++x) {
				for (size_t y = x; y < obs.row_start[r + 1]; ++y) {
					G(obs.col[y], obs.col[x]) += obs.val[x] * obs.val[y];
				}
			}
		}
	}
	// the lower triangle is filled (columns ascend within a row); the solver reads only it
	Eigen::SelfAdjointEigenSolver<MatrixXd> eig(G);
	if (eig.info() != Eigen::Success) {
		throw std::runtime_error("rpca: the eigendecomposition for OptSpace's initial factors did not converge");
	}
	// ascending eigenvalues: the leading k are the last k columns, reversed
	MatrixXd lead(d, k);
	VectorXd sigma(k);
	for (uint32_t a = 0; a < k; ++a) {
		lead.col(a) = eig.eigenvectors().col(d - 1 - a);
		sigma[a] = std::sqrt(std::max(0.0, eig.eigenvalues()[d - 1 - a]));
	}
	// the other side: D^T u / sigma (or D v / sigma)
	const uint32_t other = by_rows ? m : n;
	MatrixXd rest = MatrixXd::Zero(other, k);
	for (uint32_t r = 0; r < n; ++r) {
		for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
			const uint32_t c = obs.col[e];
			if (by_rows) {
				rest.row(c) += obs.val[e] * lead.row(r);
			} else {
				rest.row(r) += obs.val[e] * lead.row(c);
			}
		}
	}
	for (uint32_t a = 0; a < k; ++a) {
		if (sigma[a] > 0.0) {
			rest.col(a) /= sigma[a];
		}
	}
	U = by_rows ? lead : rest;
	V = by_rows ? rest : lead;
}

// Flip each column of `primary` (and the same column of `secondary`) so the
// column's largest-magnitude entry, the first of any tie, is positive.
void FixSigns(RowMajorMatrix &primary, RowMajorMatrix &secondary) {
	for (Eigen::Index a = 0; a < primary.cols(); ++a) {
		Eigen::Index best = 0;
		for (Eigen::Index r = 1; r < primary.rows(); ++r) {
			if (std::abs(primary(r, a)) > std::abs(primary(best, a))) {
				best = r;
			}
		}
		if (primary.rows() > 0 && primary(best, a) < 0.0) {
			primary.col(a) *= -1.0;
			secondary.col(a) *= -1.0;
		}
	}
}

std::vector<double> ToRowMajor(const MatrixXd &X) {
	std::vector<double> out(static_cast<size_t>(X.rows()) * X.cols());
	Map<RowMajorMatrix>(out.data(), X.rows(), X.cols()) = X;
	return out;
}

} // namespace

std::vector<double> Rclr(const double *values, uint32_t n, uint32_t m, const double *weights) {
	if (weights) {
		for (uint32_t c = 0; c < m; ++c) {
			if (!std::isfinite(weights[c]) || weights[c] < 0.0) {
				throw std::invalid_argument("rclr: weights must be finite and non-negative");
			}
		}
	}
	const double nan = std::numeric_limits<double>::quiet_NaN();
	std::vector<double> out(static_cast<size_t>(n) * m);
	std::vector<double> part(m);
	for (uint32_t r = 0; r < n; ++r) {
		const double *row = values + static_cast<size_t>(r) * m;
		double total = 0.0;
		for (uint32_t c = 0; c < m; ++c) {
			if (!std::isfinite(row[c])) {
				throw std::invalid_argument("rclr: values must be finite (row " + std::to_string(r) + ")");
			}
			if (row[c] < 0.0) {
				throw std::invalid_argument("rclr: values must be non-negative (row " + std::to_string(r) + ")");
			}
			total += row[c];
		}
		if (total <= 0.0) {
			throw std::invalid_argument("rclr: row " + std::to_string(r) + " sums to zero");
		}
		for (uint32_t c = 0; c < m; ++c) {
			part[c] = row[c] / total;
		}
		if (weights) {
			double weighted = 0.0;
			for (uint32_t c = 0; c < m; ++c) {
				part[c] *= weights[c];
				weighted += part[c];
			}
			if (weighted <= 0.0) {
				throw std::invalid_argument("rclr: row " + std::to_string(r) + " sums to zero once weighted");
			}
			for (uint32_t c = 0; c < m; ++c) {
				part[c] /= weighted;
			}
		}
		double log_sum = 0.0;
		uint32_t observed = 0;
		double *dst = out.data() + static_cast<size_t>(r) * m;
		for (uint32_t c = 0; c < m; ++c) {
			if (part[c] > 0.0) {
				dst[c] = std::log(part[c]);
				log_sum += dst[c];
				++observed;
			} else {
				dst[c] = nan;
			}
		}
		const double mean = log_sum / observed;
		for (uint32_t c = 0; c < m; ++c) {
			if (part[c] > 0.0) {
				dst[c] -= mean;
			}
		}
	}
	return out;
}

OptSpaceFit OptSpace(const std::vector<double> &obs_in, uint32_t n, uint32_t m, uint32_t k, uint32_t max_iterations,
                     double tol) {
	if (obs_in.size() != static_cast<size_t>(n) * m) {
		throw std::invalid_argument("OptSpace: the matrix is not n x m");
	}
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
	// NaN and exact zeros are missing, as gemelli's mask = |obs| > 0
	Observed obs;
	obs.n = n;
	obs.m = m;
	obs.row_start.assign(n + 1, 0);
	double sum_sq = 0.0;
	for (uint32_t r = 0; r < n; ++r) {
		for (uint32_t c = 0; c < m; ++c) {
			const double v = obs_in[static_cast<size_t>(r) * m + c];
			if (std::isinf(v)) {
				throw std::invalid_argument("OptSpace: the matrix has an infinite value");
			}
			if (std::isnan(v) || v == 0.0) {
				continue;
			}
			obs.col.push_back(c);
			obs.val.push_back(v);
			sum_sq += v * v;
		}
		obs.row_start[r + 1] = obs.val.size();
	}
	const double nnz = static_cast<double>(obs.nnz());
	if (obs.nnz() == 0) {
		throw std::invalid_argument("OptSpace: the matrix has no observed value");
	}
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

	for (uint32_t iter = 0; iter < max_iterations; ++iter) {
		// gemelli's gradient_decent
		const std::vector<double> res = Residual(obs, U, S, V); // imputed - obs
		const MatrixXd US = U * S;
		const MatrixXd VS = V * S.transpose();
		MatrixXd EV = MatrixXd::Zero(n, k);  // ((imputed - obs) o mask) VS
		MatrixXd EtU = MatrixXd::Zero(m, k); // ((imputed - obs) o mask)^T US
		for (uint32_t r = 0; r < n; ++r) {
			for (size_t e = obs.row_start[r]; e < obs.row_start[r + 1]; ++e) {
				EV.row(r) += res[e] * VS.row(obs.col[e]);
				EtU.row(obs.col[e]) += res[e] * US.row(r);
			}
		}
		const MatrixXd Qu = -(U.transpose() * EV) / static_cast<double>(n);
		const MatrixXd Qv = -(V.transpose() * EtU) / static_cast<double>(m);
		const MatrixXd U_update = EV + U * Qu + rho * ManifoldGradient(U);
		const MatrixXd V_update = EtU + V * Qv + rho * ManifoldGradient(V);

		// gemelli's line_search: halve a negative step until the cost falls enough
		const double norm_update = U_update.squaredNorm() + V_update.squaredNorm();
		const double cost0 = Cost(obs, U, S, V, rho);
		double line = INITIAL_LINE;
		for (int t = 0; t < RESOLUTION_LIMIT; ++t) {
			const double cost = Cost(obs, U + line * U_update, S, V + line * V_update, rho);
			if (cost - cost0 <= 0.5 * line * norm_update) {
				break;
			}
			line /= 2.0;
		}
		// U - sign * line * U_update, with gemelli's sign = -1
		U += line * U_update;
		V += line * V_update;
		S = SingularValues(obs, U, V);
		const double dist = std::sqrt(SumOfSquares(Residual(obs, U, S, V))) / std::sqrt(nnz);
		if (dist < tol) {
			break;
		}
	}
	S /= rescal;

	// svd_sort: order by S's diagonal, largest first
	std::vector<Eigen::Index> idx(k);
	for (uint32_t a = 0; a < k; ++a) {
		idx[a] = a;
	}
	std::stable_sort(idx.begin(), idx.end(), [&](Eigen::Index a, Eigen::Index b) { return S(a, a) > S(b, b); });
	MatrixXd S_sorted(k, k), U_sorted(n, k), V_sorted(m, k);
	for (uint32_t a = 0; a < k; ++a) {
		for (uint32_t b = 0; b < k; ++b) {
			S_sorted(a, b) = S(idx[a], idx[b]);
		}
		U_sorted.col(a) = U.col(idx[a]);
		V_sorted.col(a) = V.col(idx[a]);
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

Ordination Rpca(const std::vector<double> &rclr, uint32_t n, uint32_t m, uint32_t k, uint32_t max_iterations) {
	const OptSpaceFit fit = OptSpace(rclr, n, m, k, max_iterations);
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
	FixSigns(samples, features);

	Ordination ord;
	ord.n = n;
	ord.m = m;
	ord.k = k;
	ord.samples.assign(samples.data(), samples.data() + samples.size());
	ord.features.assign(features.data(), features.data() + features.size());
	const VectorXd s = core.singularValues();
	const double total = s.squaredNorm();
	for (uint32_t a = 0; a < k; ++a) {
		ord.eigenvalues.push_back(s[a]);
		ord.proportion_explained.push_back(total > 0.0 ? s[a] * s[a] / total : 0.0);
	}
	ord.sample_weights = fit.U;
	return ord;
}

std::vector<double> RowDistances(const std::vector<double> &points, uint32_t n, uint32_t k) {
	std::vector<double> out(static_cast<size_t>(n) * n, 0.0);
	for (uint32_t i = 0; i < n; ++i) {
		for (uint32_t j = i + 1; j < n; ++j) {
			double acc = 0.0;
			for (uint32_t a = 0; a < k; ++a) {
				const double d = points[static_cast<size_t>(i) * k + a] - points[static_cast<size_t>(j) * k + a];
				acc += d * d;
			}
			out[static_cast<size_t>(i) * n + j] = out[static_cast<size_t>(j) * n + i] = std::sqrt(acc);
		}
	}
	return out;
}

NodeFeatures BuildNodeFeatures(const std::vector<uint32_t> &parent, const std::vector<double> &branch_length,
                               const std::vector<uint32_t> &tip_of_column, const double *counts, uint32_t n,
                               uint32_t m) {
	const size_t size = parent.size();
	if (branch_length.size() != size || tip_of_column.size() != m) {
		throw std::invalid_argument("phylogenetic rpca: the tree's arrays or the columns differ in size");
	}
	std::vector<bool> has_child(size, false);
	for (uint32_t p : parent) {
		if (p != NO_PARENT) {
			has_child[p] = true;
		}
	}
	// the sheared tree: every node on a used tip's path to the root, by local index
	std::unordered_map<uint32_t, uint32_t> local;
	local.reserve(static_cast<size_t>(m) * 2);
	std::vector<uint32_t> nodes;
	for (uint32_t j = 0; j < m; ++j) {
		const uint32_t tip = tip_of_column[j];
		if (tip >= size) {
			throw std::invalid_argument("phylogenetic rpca: column " + std::to_string(j) + " names no node");
		}
		if (has_child[tip]) {
			throw std::invalid_argument("phylogenetic rpca: column " + std::to_string(j) + " names an internal node");
		}
		if (local.count(tip)) {
			throw std::invalid_argument("phylogenetic rpca: two columns name the same tip");
		}
		for (uint32_t v = tip; v != NO_PARENT && !local.count(v); v = parent[v]) {
			local.emplace(v, 0);
			nodes.push_back(v);
		}
	}
	std::sort(nodes.begin(), nodes.end());
	for (uint32_t i = 0; i < nodes.size(); ++i) {
		local[nodes[i]] = i;
	}
	const auto p = static_cast<uint32_t>(nodes.size());
	std::vector<uint32_t> up(p, NO_PARENT); // local parent
	std::vector<uint32_t> children(p, 0);   // children in the sheared tree
	for (uint32_t i = 0; i < p; ++i) {
		const uint32_t par = parent[nodes[i]];
		if (par != NO_PARENT) {
			up[i] = local.at(par);
			++children[up[i]];
		}
	}
	// each node's count: the sum of its used tips', accumulated children first
	std::vector<double> node_counts(static_cast<size_t>(p) * n, 0.0); // p x n
	for (uint32_t j = 0; j < m; ++j) {
		double *dst = node_counts.data() + static_cast<size_t>(local.at(tip_of_column[j])) * n;
		for (uint32_t r = 0; r < n; ++r) {
			dst[r] = counts[static_cast<size_t>(r) * m + j];
		}
	}
	std::vector<uint32_t> pending = children;
	std::vector<uint32_t> ready;
	for (uint32_t i = 0; i < p; ++i) {
		if (pending[i] == 0) {
			ready.push_back(i);
		}
	}
	while (!ready.empty()) {
		const uint32_t i = ready.back();
		ready.pop_back();
		if (up[i] == NO_PARENT) {
			continue;
		}
		const double *src = node_counts.data() + static_cast<size_t>(i) * n;
		double *dst = node_counts.data() + static_cast<size_t>(up[i]) * n;
		for (uint32_t r = 0; r < n; ++r) {
			dst[r] += src[r];
		}
		if (--pending[up[i]] == 0) {
			ready.push_back(up[i]);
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
	std::unordered_map<uint32_t, int64_t> column_of;
	for (uint32_t j = 0; j < m; ++j) {
		column_of[local.at(tip_of_column[j])] = j;
	}
	NodeFeatures out;
	std::vector<uint32_t> kept;
	for (uint32_t i = 0; i < p; ++i) {
		if (children[i] == 1) {
			continue;
		}
		double len = length_of(i);
		for (uint32_t a = up[i]; a != NO_PARENT && children[a] == 1; a = up[a]) {
			len += length_of(a);
		}
		double total = 0.0;
		for (uint32_t r = 0; r < n; ++r) {
			total += node_counts[static_cast<size_t>(i) * n + r];
		}
		if (!(len > 0.0) || !(total > 0.0)) {
			continue;
		}
		kept.push_back(i);
		out.node.push_back(nodes[i]);
		out.branch_length.push_back(len);
		const auto col = column_of.find(i);
		out.column.push_back(col == column_of.end() ? -1 : col->second);
	}
	if (kept.empty()) {
		throw std::invalid_argument("phylogenetic rpca: no node above the table's tips has a positive branch length");
	}
	out.counts.resize(static_cast<size_t>(n) * kept.size());
	for (size_t f = 0; f < kept.size(); ++f) {
		const double *src = node_counts.data() + static_cast<size_t>(kept[f]) * n;
		for (uint32_t r = 0; r < n; ++r) {
			out.counts[static_cast<size_t>(r) * kept.size() + f] = src[r];
		}
	}
	return out;
}

} // namespace miint::rpca
