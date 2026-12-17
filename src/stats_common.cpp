#include "stats_common.hpp"

#include "alignment_functions_internal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace miint {
namespace stats {

double Mean(const std::vector<double> &v) {
	double sum = 0.0;
	for (double x : v) {
		sum += x;
	}
	return sum / static_cast<double>(v.size());
}

double Variance(const std::vector<double> &values, double mean, const uint32_t *weight) {
	const size_t n = values.size();
	if (n < 2) {
		return std::numeric_limits<double>::quiet_NaN();
	}
	double ss = 0.0;
	for (size_t i = 0; i < n; ++i) {
		if (weight && weight[i] == 0) {
			continue;
		}
		const double centered = values[i] - mean;
		ss += (weight ? weight[i] : 1) * centered * centered;
	}
	return ss / (static_cast<double>(n) - 1.0);
}

// The virtual index and the interpolation are numpy 2.4.3's _compute_virtual_index and
// _lerp (numpy/lib/_function_base_impl.py; BSD-3-Clause, Copyright (c) 2005-2025, NumPy
// Developers; THIRD_PARTY_LICENSES.md), carried over in numpy's order of operations.
double LinearQuantile(std::vector<double> values, double q) {
	if (!(q >= 0.0 && q <= 1.0)) {
		throw InvalidInputException("LinearQuantile: q must be in [0, 1], got " + std::to_string(q));
	}
	values.erase(std::remove_if(values.begin(), values.end(), [](double v) { return std::isnan(v); }), values.end());
	if (values.empty()) {
		return std::numeric_limits<double>::quiet_NaN();
	}
	std::sort(values.begin(), values.end());
	const double n = static_cast<double>(values.size());
	// _compute_virtual_index with alpha = beta = 1
	const double virtual_index = n * q + (1 + q * (1 - 1 - 1)) - 1;
	if (virtual_index <= 0) {
		return values.front();
	}
	if (virtual_index >= n - 1) {
		return values.back();
	}
	const double floor_index = std::floor(virtual_index);
	const double gamma = virtual_index - floor_index;
	const auto lo = static_cast<size_t>(floor_index);
	const double a = values[lo], b = values[lo + 1];
	// _lerp: from the nearer end, so the result stays inside [a, b]
	const double diff = b - a;
	return gamma >= 0.5 ? b - diff * (1 - gamma) : a + diff * gamma;
}

} // namespace stats
} // namespace miint
