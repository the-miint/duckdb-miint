#include "effect_sizes.hpp"

#include "alignment_functions_internal.hpp"
#include "miint_parallel.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace miint {
namespace stats {

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

uint64_t SplitMix(uint64_t x) {
	x += 0x9e3779b97f4a7c15ULL;
	x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
	x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
	return x ^ (x >> 31);
}

//! Uniform draws on [0, range) for range < 2^32, two per 64-bit output of the stream:
//! Lemire's multiply-shift (2019), rejecting the lowest 2^32 mod range products, so
//! every value is equally likely and the common case takes no division.
class Draws {
public:
	explicit Draws(std::mt19937_64 &rng) : rng_(rng) {
	}
	uint32_t Below(uint32_t range) {
		uint64_t m = static_cast<uint64_t>(Next()) * range;
		if (static_cast<uint32_t>(m) < range) {
			const uint32_t threshold = (0u - range) % range;
			while (static_cast<uint32_t>(m) < threshold) {
				m = static_cast<uint64_t>(Next()) * range;
			}
		}
		return static_cast<uint32_t>(m >> 32);
	}

private:
	uint32_t Next() {
		if (have_low_) {
			have_low_ = false;
			return static_cast<uint32_t>(word_);
		}
		word_ = rng_();
		have_low_ = true;
		return static_cast<uint32_t>(word_ >> 32);
	}
	std::mt19937_64 &rng_;
	uint64_t word_ = 0;
	bool have_low_ = false;
};

void Validate(const BootstrapOptions &options, const char *function) {
	if (!(options.confidence > 0.0 && options.confidence < 1.0)) {
		throw InvalidInputException(std::string(function) + ": confidence must be between 0 and 1, got " +
		                            std::to_string(options.confidence));
	}
}

// Below this many draws in all (n_bootstrap x values drawn per replicate) the
// replicates run on the calling thread: starting a pool costs more than it saves.
constexpr uint64_t kParallelDraws = uint64_t(1) << 22;

//! The percentile interval of the replicates' statistics. `make_worker()` returns a
//! callable, with its own scratch space, that maps a replicate's stream to its
//! statistic; each thread makes one. Replicate r's value depends on r alone, so any
//! split of the replicates over threads gives the same bits.
template <typename MakeWorker>
void Bootstrap(const BootstrapOptions &options, uint64_t draws_per_replicate, EffectSize &out,
               MakeWorker &&make_worker) {
	out.ci_low = kNaN;
	out.ci_high = kNaN;
	if (options.n_bootstrap == 0) {
		return;
	}
	const uint64_t seed = options.seed >= 0 ? static_cast<uint64_t>(options.seed)
	                                        : (static_cast<uint64_t>(std::random_device {}()) << 32) ^
	                                              static_cast<uint64_t>(std::random_device {}());
	std::vector<double> boot(options.n_bootstrap);
	const bool parallel = options.threads > 1 && draws_per_replicate * options.n_bootstrap >= kParallelDraws;
	WorkerPool pool(parallel ? options.threads : 1);
	ParallelFor(&pool, 0, options.n_bootstrap, [&](int64_t begin, int64_t end) {
		auto worker = make_worker();
		for (int64_t r = begin; r < end; ++r) {
			auto rng = BootstrapStream(seed, static_cast<uint64_t>(r));
			boot[r] = worker(rng);
		}
	});
	// mib's (and numpy's) operations, so the levels are the same doubles
	const double alpha = 1 - options.confidence;
	out.ci_low = LinearQuantile(boot, alpha / 2);
	out.ci_high = LinearQuantile(std::move(boot), 1 - alpha / 2);
}

//! (2U) for x against y, given how often each x and each sorted y was drawn: with y
//! sorted, x_i's count of y below it plus half the y equal to it is a difference of
//! cumulative draw counts. An exact integer (U is a multiple of 1/2).
struct CliffsCounter {
	std::vector<uint32_t> below;  // per x: sorted y strictly below
	std::vector<uint32_t> up_to;  // per x: sorted y at or below
	std::vector<uint32_t> rank_y; // per y: its position in sorted order

	CliffsCounter(const std::vector<double> &x, const std::vector<double> &y) {
		std::vector<uint32_t> order(y.size());
		for (uint32_t k = 0; k < order.size(); ++k) {
			order[k] = k;
		}
		std::stable_sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return y[a] < y[b]; });
		std::vector<double> sorted(y.size());
		rank_y.resize(y.size());
		for (uint32_t k = 0; k < order.size(); ++k) {
			sorted[k] = y[order[k]];
			rank_y[order[k]] = k;
		}
		below.resize(x.size());
		up_to.resize(x.size());
		for (size_t i = 0; i < x.size(); ++i) {
			below[i] = static_cast<uint32_t>(std::lower_bound(sorted.begin(), sorted.end(), x[i]) - sorted.begin());
			up_to[i] = static_cast<uint32_t>(std::upper_bound(sorted.begin(), sorted.end(), x[i]) - sorted.begin());
		}
	}
};

double Delta(uint64_t twice_u, size_t n1, size_t n2) {
	return static_cast<double>(twice_u) / (static_cast<double>(n1) * static_cast<double>(n2)) - 1;
}

//! d_z from per-pair differences, each weighted by how often it was drawn (1 for the
//! observed sample); 0 when the standard deviation is 0 or undefined. A pair the
//! replicate never drew is skipped, not multiplied by 0, so an infinite one it left out
//! does not turn the replicate into NaN.
double CohensD(const std::vector<double> &diff, const uint32_t *weight, size_t n) {
	double sum = 0;
	for (size_t i = 0; i < diff.size(); ++i) {
		if (weight && weight[i] == 0) {
			continue;
		}
		sum += (weight ? weight[i] : 1) * diff[i];
	}
	const double mean = sum / static_cast<double>(n);
	double ss = 0;
	for (size_t i = 0; i < diff.size(); ++i) {
		if (weight && weight[i] == 0) {
			continue;
		}
		const double centered = diff[i] - mean;
		ss += (weight ? weight[i] : 1) * centered * centered;
	}
	const double sd = n > 1 ? std::sqrt(ss / static_cast<double>(n - 1)) : kNaN;
	return sd > 0 ? mean / sd : 0.0;
}

//! ICC(2,1) for two raters from the two-way ANOVA mean squares, each subject weighted
//! by how often it was drawn (1 for the observed sample); undrawn subjects are skipped,
//! as in CohensD.
double Icc(const std::vector<double> &x, const std::vector<double> &y, const uint32_t *weight) {
	const size_t m = x.size();
	double n = 0, sx = 0, sy = 0;
	for (size_t i = 0; i < m; ++i) {
		const double w = weight ? weight[i] : 1;
		if (w == 0) {
			continue;
		}
		n += w;
		sx += w * x[i];
		sy += w * y[i];
	}
	const double grand = (sx + sy) / (2 * n);
	const double mean_x = sx / n, mean_y = sy / n;
	double ssr = 0, sst = 0;
	for (size_t i = 0; i < m; ++i) {
		const double w = weight ? weight[i] : 1;
		if (w == 0) {
			continue;
		}
		const double row = (x[i] + y[i]) / 2 - grand;
		const double dx = x[i] - grand, dy = y[i] - grand;
		ssr += w * row * row;
		sst += w * (dx * dx + dy * dy);
	}
	ssr *= 2;
	const double ssc = n * ((mean_x - grand) * (mean_x - grand) + (mean_y - grand) * (mean_y - grand));
	const double sse = sst - ssr - ssc;
	const double msr = ssr / (n - 1);
	const double msc = ssc;
	const double mse = sse / (n - 1);
	const double denominator = msr + mse + 2 * (msc - mse) / n;
	return denominator == 0 ? 1.0 : (msr - mse) / denominator;
}

void CheckPaired(const std::vector<double> &x, const std::vector<double> &y, const char *function, size_t min_n) {
	if (x.size() != y.size()) {
		throw InvalidInputException(std::string(function) + ": x and y must be the same length, got " +
		                            std::to_string(x.size()) + " and " + std::to_string(y.size()));
	}
	if (x.size() < min_n) {
		throw InvalidInputException(std::string(function) + ": needs at least " + std::to_string(min_n) +
		                            " pairs, got " + std::to_string(x.size()));
	}
}

} // namespace

std::mt19937_64 BootstrapStream(uint64_t seed, uint64_t replicate) {
	return std::mt19937_64(SplitMix(SplitMix(seed) ^ replicate));
}

void DrawCounts(std::mt19937_64 &rng, uint32_t n, std::vector<uint32_t> &counts) {
	counts.assign(n, 0);
	Draws draws(rng);
	for (uint32_t k = 0; k < n; ++k) {
		++counts[draws.Below(n)];
	}
}

double LinearQuantile(std::vector<double> values, double q) {
	values.erase(std::remove_if(values.begin(), values.end(), [](double v) { return std::isnan(v); }), values.end());
	if (values.empty()) {
		return kNaN;
	}
	std::sort(values.begin(), values.end());
	const double n = static_cast<double>(values.size());
	// numpy's _compute_virtual_index with alpha = beta = 1, written as numpy writes it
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
	// numpy's _lerp: from the nearer end, so the result stays inside [a, b]
	const double diff = b - a;
	return gamma >= 0.5 ? b - diff * (1 - gamma) : a + diff * gamma;
}

EffectSize CliffsDelta(const std::vector<double> &x, const std::vector<double> &y, const BootstrapOptions &options) {
	Validate(options, "cliffs_delta");
	if (x.empty() || y.empty()) {
		throw InvalidInputException("cliffs_delta: both samples must be non-empty");
	}
	const CliffsCounter counter(x, y);
	const size_t n1 = x.size(), n2 = y.size();
	uint64_t twice_u = 0;
	for (size_t i = 0; i < n1; ++i) {
		twice_u += static_cast<uint64_t>(counter.below[i]) + counter.up_to[i];
	}
	EffectSize out {Delta(twice_u, n1, n2), kNaN, kNaN};

	Bootstrap(options, n1 + n2, out, [&]() {
		return [&, x_draws = std::vector<uint32_t>(), y_draws = std::vector<uint32_t>(),
		        cumulative = std::vector<uint64_t>(n2 + 1)](std::mt19937_64 &rng) mutable {
			DrawCounts(rng, static_cast<uint32_t>(n1), x_draws);
			DrawCounts(rng, static_cast<uint32_t>(n2), y_draws);
			// draws per sorted y position, then cumulative: cumulative[k] = draws below k
			std::fill(cumulative.begin(), cumulative.end(), 0);
			for (size_t j = 0; j < n2; ++j) {
				cumulative[counter.rank_y[j] + 1] += y_draws[j];
			}
			for (size_t k = 1; k <= n2; ++k) {
				cumulative[k] += cumulative[k - 1];
			}
			uint64_t twice = 0;
			for (size_t i = 0; i < n1; ++i) {
				if (x_draws[i]) {
					twice += x_draws[i] * (cumulative[counter.below[i]] + cumulative[counter.up_to[i]]);
				}
			}
			return Delta(twice, n1, n2);
		};
	});
	return out;
}

EffectSize PairedCohensD(const std::vector<double> &x, const std::vector<double> &y, const BootstrapOptions &options) {
	Validate(options, "paired_cohens_d");
	CheckPaired(x, y, "paired_cohens_d", 1);
	const size_t n = x.size();
	std::vector<double> diff(n);
	for (size_t i = 0; i < n; ++i) {
		diff[i] = x[i] - y[i];
	}
	EffectSize out {CohensD(diff, nullptr, n), kNaN, kNaN};
	Bootstrap(options, n, out, [&]() {
		return [&, draws = std::vector<uint32_t>()](std::mt19937_64 &rng) mutable {
			DrawCounts(rng, static_cast<uint32_t>(n), draws);
			return CohensD(diff, draws.data(), n);
		};
	});
	return out;
}

EffectSize Icc21(const std::vector<double> &x, const std::vector<double> &y, const BootstrapOptions &options) {
	Validate(options, "icc_2_1");
	CheckPaired(x, y, "icc_2_1", 3);
	EffectSize out {Icc(x, y, nullptr), kNaN, kNaN};
	Bootstrap(options, x.size(), out, [&]() {
		return [&, draws = std::vector<uint32_t>()](std::mt19937_64 &rng) mutable {
			DrawCounts(rng, static_cast<uint32_t>(x.size()), draws);
			return Icc(x, y, draws.data());
		};
	});
	return out;
}

} // namespace stats
} // namespace miint
