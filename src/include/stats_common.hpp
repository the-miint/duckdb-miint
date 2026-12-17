#pragma once

#include <cstdint>
#include <vector>

namespace miint {
namespace stats {

// Summary statistics and constants shared across miint::stats and its callers.
// DuckDB-free. stats_common.cpp is compiled without fused multiply-adds (CMakeLists.txt),
// so these give the same doubles on every platform.

//! sqrt(1/2).
constexpr double kSqrtHalf = 0.70710678118654752440;

//! The mean, summed left to right; NaN for an empty vector.
double Mean(const std::vector<double> &v);

//! The sample (n - 1) variance about `mean`, with the squared deviations summed left to
//! right; NaN for fewer than two values. With `weight`, value i counts weight[i] times
//! and is skipped when that is 0; the weights are a resample's draw counts, so they sum
//! to values.size(), which stays n.
double Variance(const std::vector<double> &values, double mean, const uint32_t *weight = nullptr);

//! numpy.nanquantile(values, q) with numpy's default 'linear' method, to the bit: NaN
//! values ignored, NaN if nothing is left. Throws InvalidInputException for a q outside
//! [0, 1], NaN included.
double LinearQuantile(std::vector<double> values, double q);

} // namespace stats
} // namespace miint
