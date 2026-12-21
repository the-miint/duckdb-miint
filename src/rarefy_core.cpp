#include "rarefy_core.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace miint::rarefy {

namespace {

constexpr uint64_t SPLITMIX_GAMMA = 0x9e3779b97f4a7c15ULL;
constexpr uint64_t SPLITMIX_MIX1 = 0xbf58476d1ce4e5b9ULL;
constexpr uint64_t SPLITMIX_MIX2 = 0x94d049bb133111ebULL;
constexpr uint64_t FNV_OFFSET = 0xcbf29ce484222325ULL;
constexpr uint64_t FNV_PRIME = 0x100000001b3ULL;
constexpr double TWO_TO_MINUS_53 = 1.0 / 9007199254740992.0;

uint64_t SplitMix(uint64_t x) {
	x += SPLITMIX_GAMMA;
	x = (x ^ (x >> 30)) * SPLITMIX_MIX1;
	x = (x ^ (x >> 27)) * SPLITMIX_MIX2;
	return x ^ (x >> 31);
}

// Uniform on (0, 1]: the midpoints of 2^53 equal cells, rounded to a double
// above 1/2, so the last is 1 but none is 0, which the ratio-of-uniforms sampler divides by
double OpenUniform(std::mt19937_64 &rng) {
	return (static_cast<double>(rng() >> 11) + 0.5) * TWO_TO_MINUS_53;
}

// Uniform on [0, range), unbiased. `range` must be at least 1.
uint64_t UniformBelow(std::mt19937_64 &rng, uint64_t range) {
	// reject the lowest 2^64 mod range values, so every residue is equally likely
	const uint64_t threshold = (0 - range) % range;
	while (true) {
		const uint64_t x = rng();
		if (x >= threshold) {
			return x % range;
		}
	}
}

// log(k!): a table below 126, Stirling's series (to 1/k^3) above, where its
// error is below double precision. Follows NumPy's `logfactorial`
// (numpy/random/src/distributions/logfactorial.c, BSD-3-Clause; see
// THIRD_PARTY_LICENSES.md), with the table computed rather than listed.
constexpr int64_t LOG_FACTORIAL_TABLE = 126;

const std::array<double, LOG_FACTORIAL_TABLE> &LogFactorialTable() {
	static const std::array<double, LOG_FACTORIAL_TABLE> table = [] {
		std::array<double, LOG_FACTORIAL_TABLE> t {};
		for (int64_t k = 1; k < LOG_FACTORIAL_TABLE; ++k) {
			t[k] = t[k - 1] + std::log(static_cast<double>(k));
		}
		return t;
	}();
	return table;
}

double LogFactorial(int64_t k) {
	if (k < LOG_FACTORIAL_TABLE) {
		return LogFactorialTable()[k];
	}
	constexpr double HALF_LOG_TWO_PI = 0.91893853320467274178;
	const double x = static_cast<double>(k);
	return (x + 0.5) * std::log(x) - x + (HALF_LOG_TWO_PI + (1.0 / x) * (1.0 / 12.0 - 1.0 / (360.0 * x * x)));
}

// Draw `sample` items one at a time; for small samples, where it beats rejection.
// Translated from NumPy's `hypergeometric_sample` (random_hypergeometric.c,
// BSD-3-Clause; see THIRD_PARTY_LICENSES.md), with UniformBelow for its
// random_interval.
int64_t HypergeometricBySimulation(std::mt19937_64 &rng, int64_t good, int64_t bad, int64_t sample) {
	const int64_t total = good + bad;
	// past half the items, draw the fewer that are left behind
	const bool complement = sample > total / 2;
	int64_t to_draw = complement ? total - sample : sample;
	int64_t remaining_total = total;
	int64_t remaining_good = good;
	while (to_draw > 0 && remaining_good > 0 && remaining_total > remaining_good) {
		if (static_cast<int64_t>(UniformBelow(rng, static_cast<uint64_t>(remaining_total))) < remaining_good) {
			--remaining_good;
		}
		--remaining_total;
		--to_draw;
	}
	if (remaining_total == remaining_good) {
		// only good items are left
		remaining_good -= to_draw;
	}
	return complement ? remaining_good : good - remaining_good;
}

// Stadlober's ratio-of-uniforms sampler (HRUA*, "Sampling from Poisson, binomial
// and hypergeometric distributions: ratio of uniforms as a simple and fast
// alternative", 1989), with Frohne's correction for good > bad. Translated from
// NumPy's `hypergeometric_hrua` (random_hypergeometric.c, BSD-3-Clause; see
// THIRD_PARTY_LICENSES.md), with OpenUniform for its next_double.
int64_t HypergeometricByRejection(std::mt19937_64 &rng, int64_t good, int64_t bad, int64_t sample) {
	constexpr double D1 = 1.7155277699214135; // 2 sqrt(2/e)
	constexpr double D2 = 0.8989161620588988; // 3 - 2 sqrt(3/e)
	const int64_t popsize = good + bad;
	const int64_t computed_sample = std::min(sample, popsize - sample);
	const int64_t min_gb = std::min(good, bad);
	const int64_t max_gb = std::max(good, bad);
	const double p = static_cast<double>(min_gb) / static_cast<double>(popsize);
	const double q = static_cast<double>(max_gb) / static_cast<double>(popsize);
	const double mu = static_cast<double>(computed_sample) * p;
	const double a = mu + 0.5;
	const double var = static_cast<double>(popsize - computed_sample) * static_cast<double>(computed_sample) * p * q /
	                   static_cast<double>(popsize - 1);
	const double c = std::sqrt(var + 0.5);
	const double h = D1 * c + D2;
	const auto m = static_cast<int64_t>(std::floor(static_cast<double>(computed_sample + 1) *
	                                               static_cast<double>(min_gb + 1) / static_cast<double>(popsize + 2)));
	const double g = LogFactorial(m) + LogFactorial(min_gb - m) + LogFactorial(computed_sample - m) +
	                 LogFactorial(max_gb - computed_sample + m);
	const double b = std::min(static_cast<double>(std::min(computed_sample, min_gb) + 1), std::floor(a + 16.0 * c));
	int64_t k;
	while (true) {
		const double u = OpenUniform(rng);
		const double v = OpenUniform(rng);
		const double x = a + h * (v - 0.5) / u;
		if (x < 0.0 || x >= b) {
			continue; // outside the support
		}
		k = static_cast<int64_t>(std::floor(x));
		const double t = g - (LogFactorial(k) + LogFactorial(min_gb - k) + LogFactorial(computed_sample - k) +
		                      LogFactorial(max_gb - computed_sample + k));
		if (u * (4.0 - u) - 3.0 <= t) {
			break; // fast acceptance
		}
		if (u * (u - t) >= 1.0) {
			continue; // fast rejection
		}
		if (2.0 * std::log(u) <= t) {
			break;
		}
	}
	if (good > bad) {
		k = computed_sample - k;
	}
	if (computed_sample < sample) {
		k = good - k;
	}
	return k;
}

} // namespace

std::mt19937_64 SampleStream(uint64_t seed, std::string_view sample_id) {
	uint64_t hash = FNV_OFFSET;
	for (const char ch : sample_id) {
		hash = (hash ^ static_cast<unsigned char>(ch)) * FNV_PRIME;
	}
	return std::mt19937_64(SplitMix(SplitMix(seed) ^ hash));
}

// The dispatch of NumPy's `random_hypergeometric` (random_hypergeometric.c,
// BSD-3-Clause; see THIRD_PARTY_LICENSES.md)
int64_t Hypergeometric(std::mt19937_64 &rng, int64_t good, int64_t bad, int64_t sample) {
	if (sample == 0 || good == 0) {
		return 0;
	}
	if (bad == 0) {
		return sample;
	}
	if (sample >= 10 && sample <= good + bad - 10) {
		return HypergeometricByRejection(rng, good, bad, sample);
	}
	return HypergeometricBySimulation(rng, good, bad, sample);
}

// Translated from NumPy's `random_multivariate_hypergeometric_marginals`
// (random_mvhg_marginals.c, BSD-3-Clause; see THIRD_PARTY_LICENSES.md), for one
// variate
void WithoutReplacement(std::mt19937_64 &rng, const int64_t *counts, size_t k, int64_t total, int64_t depth,
                        int64_t *out) {
	std::fill(out, out + k, 0);
	// keeping more than half is leaving out the rest: draw whichever is fewer
	const bool complement = depth > total / 2;
	int64_t to_draw = complement ? total - depth : depth;
	int64_t remaining = total;
	for (size_t j = 0; j < k && to_draw > 0; ++j) {
		remaining -= counts[j];
		const int64_t drawn = j + 1 == k ? to_draw : Hypergeometric(rng, counts[j], remaining, to_draw);
		out[j] = drawn;
		to_draw -= drawn;
	}
	if (complement) {
		for (size_t j = 0; j < k; ++j) {
			out[j] = counts[j] - out[j];
		}
	}
}

void WithReplacement(std::mt19937_64 &rng, const int64_t *counts, size_t k, int64_t total, int64_t depth,
                     int64_t *out) {
	std::fill(out, out + k, 0);
	if (depth == 0) {
		return;
	}
	// each draw is a uniform read, found among the features by its cumulative count
	std::vector<int64_t> upper(k);
	int64_t running = 0;
	for (size_t j = 0; j < k; ++j) {
		running += counts[j];
		upper[j] = running;
	}
	for (int64_t d = 0; d < depth; ++d) {
		const auto read = static_cast<int64_t>(UniformBelow(rng, static_cast<uint64_t>(total)));
		const auto j = std::upper_bound(upper.begin(), upper.end(), read) - upper.begin();
		++out[j];
	}
}

} // namespace miint::rarefy
