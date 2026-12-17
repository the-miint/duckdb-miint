#pragma once

#include <cstdint>
#include <random>
#include <vector>

namespace miint {
namespace stats {

// Effect sizes with percentile-bootstrap confidence intervals: Cliff's delta, paired
// Cohen's d (d_z) and ICC(2,1). DuckDB-free.
//
// Inputs are plain vectors with NULLs already removed; NaN is the caller's to reject.
//
// The bootstrap is seeded and reproducible on every platform: replicate r draws its
// indices from its own stream, mt19937_64 seeded with splitmix64(splitmix64(seed) ^ r),
// two 32-bit halves of each output (high first) through Lemire's unbiased
// multiply-shift bounded draw (no std::uniform_int_distribution, whose algorithm the
// standard leaves to the library). Each replicate depends on nothing but (seed, r),
// so the result does not depend on how replicates are scheduled. Each statistic is
// computed from how many times the replicate drew each value, which is O(n) per
// replicate and never materializes the resample.

struct EffectSize {
	double estimate;
	//! The percentile interval; NaN when no bootstrap was run (n_bootstrap == 0).
	double ci_low;
	double ci_high;
};

struct BootstrapOptions {
	uint32_t n_bootstrap = 0;
	//! Negative: an unseeded (nondeterministic) draw.
	int64_t seed = -1;
	double confidence = 0.95;
	//! Threads for the replicates, the caller's included; a small bootstrap runs on
	//! the caller alone. The interval is the same at any count.
	int threads = 1;
};

//! Cliff's delta, P(X > Y) - P(X < Y), counting ties as half (2U / (n1 n2) - 1 with U
//! Mann-Whitney's U for x). Both samples non-empty. The bootstrap resamples x and y
//! independently.
EffectSize CliffsDelta(const std::vector<double> &x, const std::vector<double> &y, const BootstrapOptions &options);

//! Cohen's d_z for paired samples: mean(x - y) / sd(x - y), with sd the n - 1 standard
//! deviation, and 0 when that is 0 or undefined (a single pair). The bootstrap resamples
//! pairs. x and y the same length, non-empty.
EffectSize PairedCohensD(const std::vector<double> &x, const std::vector<double> &y, const BootstrapOptions &options);

//! ICC(2,1) (Shrout & Fleiss 1979): two-way random effects, absolute agreement, single
//! measure, for two raters; 1 when its denominator is 0 (no variance at all). The
//! bootstrap resamples subjects. x and y the same length, at least 3 pairs.
EffectSize Icc21(const std::vector<double> &x, const std::vector<double> &y, const BootstrapOptions &options);

//! numpy.nanquantile(values, q) with numpy's default 'linear' method, to the bit: NaN
//! ignored, NaN if nothing is left. q in [0, 1].
double LinearQuantile(std::vector<double> values, double q);

//! Replicate r's random stream for a seed (see above); exposed for tests.
std::mt19937_64 BootstrapStream(uint64_t seed, uint64_t replicate);

//! How many times each of 0..n-1 (n < 2^32) is drawn by n uniform draws with replacement from
//! `rng`; exposed for tests.
void DrawCounts(std::mt19937_64 &rng, uint32_t n, std::vector<uint32_t> &counts);

} // namespace stats
} // namespace miint
