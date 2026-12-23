#pragma once

#include "deblur.hpp"

#include <cstddef>
#include <memory>
#include <vector>

namespace miint {

// The per-pair distance of deblur's pairwise mode (DeblurParams::pairwise), the
// counterpart of compute_distance_hamming for ungapped sequences of one length.
// Each pair is aligned with at most `band` more indels in one sequence than the
// other, a gap column costing two mismatches, leading gaps counted and trailing
// overhang free; ties go to the alignment with fewer gap columns. Gap columns are
// indels, mismatched columns substitutions, and hamming_distance adds the
// trailing overhang, as the MSA's full-length hamming does. A pair with no
// alignment within max_dist gets hamming_distance > max_dist. Band 0 allows no
// gaps: every pair is its ungapped hamming distance.
//
// Holds a reference to `sequences`, which must outlive it; not thread-safe.
class PairwiseDistance {
public:
	PairwiseDistance(const std::vector<DeblurSequence> &sequences, int band, int max_dist);
	~PairwiseDistance();

	PairwiseDistance(const PairwiseDistance &) = delete;
	PairwiseDistance &operator=(const PairwiseDistance &) = delete;

	HammingResult Distance(size_t i, size_t j);

private:
	struct Impl;
	std::unique_ptr<Impl> impl_;
};

} // namespace miint
