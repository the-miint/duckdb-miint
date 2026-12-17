#pragma once

// The one-variable Nelder-Mead behind ancombc::NelderMead1D, included by ancombc2.hpp.
//
// A line-for-line port of scipy 1.17's _minimize_neldermead for N = 1 with bounds
// (lower, inf) and default (non-adaptive) coefficients: the initial simplex (x0, 1.05 x0
// or 0.00025 when x0 is 0), clipping each trial point to the bounds, the stopping rule
// (both the simplex's spread and its values' spread within tolerance), and the 200
// evaluation and 200 iteration caps (reaching the evaluation cap mid-iteration abandons
// that iteration, as scipy's _MaxFuncCallError does).
// From scipy/optimize/_optimize.py; BSD-3-Clause, Copyright (c) 2001-2002 Enthought, Inc. 2003, SciPy
// Developers (THIRD_PARTY_LICENSES.md, "SciPy").
// The arithmetic is written in scipy's form, so under clang, where the pragma below turns off fused multiply-adds, the
// trial points are the same doubles; GCC ignores the pragma and may fuse them.
// NewickTree.cpp's nelder_mead_minimize is another variant (a fixed-step initial simplex,
// a relative stopping rule, no bounds), so it does not take scipy's steps.

#include <cmath>
#include <limits>
#include <utility>

namespace miint {
namespace ancombc {

namespace detail {

// np.argsort's order for two values: ascending, NaN last, ties keep their order.
inline bool SortsBefore(double a, double b) {
	if (std::isnan(a)) {
		return false;
	}
	return std::isnan(b) || a < b;
}

inline double ClipLower(double x, double lower) {
	// np.clip keeps NaN
	return x < lower ? lower : x;
}

} // namespace detail

template <class F>
double NelderMead1D(F &&f, double x0, double lower, double xatol, double fatol) {
#ifdef __clang__
	// numpy rounds every product; a fused multiply-add would move the trial points. Under
	// clang only: GCC ignores the pragma
#pragma clang fp contract(off)
#endif
	constexpr double rho = 1.0, chi = 2.0, psi = 0.5, sigma = 0.5;
	constexpr int max_fun = 200, max_iter = 200;
	x0 = detail::ClipLower(x0, lower);
	double sim[2] = {x0, x0 != 0 ? (1 + 0.05) * x0 : 0.00025};
	sim[0] = detail::ClipLower(sim[0], lower);
	sim[1] = detail::ClipLower(sim[1], lower);
	double fsim[2] = {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
	int calls = 0;
	// false once the evaluation cap is reached: scipy raises, and the caller skips ahead
	const auto call = [&](double x, double &out) {
		if (calls >= max_fun) {
			return false;
		}
		++calls;
		out = f(x);
		return true;
	};
	const auto sort = [&] {
		if (detail::SortsBefore(fsim[1], fsim[0])) {
			std::swap(sim[0], sim[1]);
			std::swap(fsim[0], fsim[1]);
		}
	};
	if (call(sim[0], fsim[0])) {
		call(sim[1], fsim[1]);
	}
	sort();
	int iterations = 1;
	while (calls < max_fun && iterations < max_iter) {
		if (std::abs(sim[1] - sim[0]) <= xatol && std::abs(fsim[0] - fsim[1]) <= fatol) {
			break;
		}
		const double xbar = sim[0];
		[&] {
			const double xr = detail::ClipLower((1 + rho) * xbar - rho * sim[1], lower);
			double fxr;
			if (!call(xr, fxr)) {
				return;
			}
			if (fxr < fsim[0]) {
				const double xe = detail::ClipLower((1 + rho * chi) * xbar - rho * chi * sim[1], lower);
				double fxe;
				if (!call(xe, fxe)) {
					return;
				}
				if (fxe < fxr) {
					sim[1] = xe;
					fsim[1] = fxe;
				} else {
					sim[1] = xr;
					fsim[1] = fxr;
				}
			} else {
				// scipy's `elif fxr < fsim[-2]` is left out: for one variable fsim[-2] is
				// fsim[0], which the branch above has tested
				bool shrink = false;
				if (fxr < fsim[1]) {
					const double xc = detail::ClipLower((1 + psi * rho) * xbar - psi * rho * sim[1], lower);
					double fxc;
					if (!call(xc, fxc)) {
						return;
					}
					if (fxc <= fxr) {
						sim[1] = xc;
						fsim[1] = fxc;
					} else {
						shrink = true;
					}
				} else {
					const double xcc = detail::ClipLower((1 - psi) * xbar + psi * sim[1], lower);
					double fxcc;
					if (!call(xcc, fxcc)) {
						return;
					}
					if (fxcc < fsim[1]) {
						sim[1] = xcc;
						fsim[1] = fxcc;
					} else {
						shrink = true;
					}
				}
				if (shrink) {
					sim[1] = detail::ClipLower(sim[0] + sigma * (sim[1] - sim[0]), lower);
					if (!call(sim[1], fsim[1])) {
						return;
					}
				}
			}
			++iterations;
		}();
		sort();
	}
	return sim[0];
}

} // namespace ancombc
} // namespace miint
