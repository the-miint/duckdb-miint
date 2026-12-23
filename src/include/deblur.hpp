#pragma once

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace miint {

struct DeblurParams {
	double mean_error = 0.005;
	std::vector<double> error_dist; // empty = use default
	double indel_prob = 0.01;
	int indel_max = 3;
	// false: sequences are rows of one MSA (gapped, equal aligned length).
	// true: sequences are ungapped and of equal length; each pair is aligned on
	// demand (compute_distance_pairwise) instead of read off an MSA.
	bool pairwise = false;
};

struct DeblurSequence {
	std::string label;
	std::string aligned_sequence; // with gaps
	double frequency;
};

struct DeblurResult {
	std::string label;
	std::string sequence; // gaps stripped
	int64_t abundance;    // round(corrected_frequency) via banker's rounding
};

// Hamming distance result for aligned DNA sequences with gap awareness.
//
// Computes total mismatches and separately tracks gap-vs-base mismatches
// (indels) vs base-vs-base mismatches (substitutions). Operates on raw
// ASCII chars; inner loops are branchless to enable autovectorization.
// Gap character is '-'.
//
// hamming_distance: full aligned length, used for early-exit (> max_h_dist) check
// num_indels: in the trimmed region (trailing gaps stripped)
// num_substitutions: from trimmed hamming when indels present, else from full hamming
struct HammingResult {
	int hamming_distance;
	int num_indels;
	int num_substitutions;
};

HammingResult compute_distance_hamming(const char *seq_a, const char *seq_b, int len);

// Overload accepting pre-computed trailing-gap-stripped prefix lengths,
// avoiding redundant scanning in the inner loop of deblur().
HammingResult compute_distance_hamming(const char *seq_a, const char *seq_b, int len, int prefix_len_a,
                                       int prefix_len_b);

// Pairwise counterpart of compute_distance_hamming for two ungapped sequences of
// equal length `len`. Aligns them with WFA2, a gap column costing two mismatches,
// at most `band` off the main diagonal, leading gaps counted and trailing
// overhang free; ties go to the alignment with fewer gap columns. Gap columns
// are indels, mismatched columns substitutions, and hamming_distance adds the
// trailing overhang, as the MSA's full-length hamming does. Returns
// hamming_distance > max_dist when no alignment within the band is that close.
HammingResult compute_distance_pairwise(const char *seq_a, const char *seq_b, int len, int band, int max_dist);

// The distance deblur's pairwise mode uses: compute_distance_pairwise, unless the
// packed prefilters (ungapped hamming, q-gram lemma, shifted mismatch bound)
// settle the pair. Equal to compute_distance_pairwise wherever it is within
// max_dist.
HammingResult compute_distance_pairwise_prefiltered(const std::string &seq_a, const std::string &seq_b, int band,
                                                    int max_dist);

std::vector<double> get_default_error_profile();

// Called before each sequence's errors are subtracted from the others (a row of
// n distances); throws to stop the run.
using DeblurInterruptCheck = std::function<void()>;

std::vector<DeblurResult> deblur(std::vector<DeblurSequence> sequences, const DeblurParams &params = DeblurParams {},
                                 const DeblurInterruptCheck &interrupt = nullptr);

} // namespace miint
