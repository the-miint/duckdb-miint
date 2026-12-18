#pragma once
//
// Rarefaction draws: one sample's counts subsampled to a fixed depth.
//
// Each sample draws from a generator of its own, seeded from the call's seed and
// the sample's id alone, so a sample's draw does not depend on the thread count,
// on the other samples in the table, or on the order rows arrive in. Without
// replacement a draw is multivariate hypergeometric, taken one feature at a time
// (each feature's count given the features before it is hypergeometric), so its
// cost grows with the sample's number of features rather than with its depth.
// Every random number comes from std::mt19937_64, whose sequence the standard
// fixes, through samplers written here (the standard library's distributions
// differ between implementations).
#include <cstdint>
#include <random>
#include <string_view>

namespace miint::rarefy {

//! The generator for one sample's draws: a function of `seed` and `sample_id` only.
std::mt19937_64 SampleStream(uint64_t seed, std::string_view sample_id);

//! Uniform on [0, range), unbiased. `range` must be at least 1.
uint64_t UniformBelow(std::mt19937_64 &rng, uint64_t range);

//! How many of `sample` items drawn without replacement from `good` + `bad`
//! items are good. Requires 0 <= sample <= good + bad.
int64_t Hypergeometric(std::mt19937_64 &rng, int64_t good, int64_t bad, int64_t sample);

//! `depth` of the `total` items held in `counts[0..k)` (total = their sum),
//! drawn without replacement, written per feature to `out[0..k)`.
//! Requires 0 <= depth <= total.
void WithoutReplacement(std::mt19937_64 &rng, const int64_t *counts, size_t k, int64_t total, int64_t depth,
                        int64_t *out);

//! As WithoutReplacement, drawing with replacement (multinomial), so `out[j]`
//! may exceed `counts[j]`. Requires total >= 1 when depth >= 1.
void WithReplacement(std::mt19937_64 &rng, const int64_t *counts, size_t k, int64_t total, int64_t depth, int64_t *out);

} // namespace miint::rarefy
