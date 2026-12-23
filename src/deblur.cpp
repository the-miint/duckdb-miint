#include "deblur.hpp"

#include "WFA2Aligner.hpp"
#include "deblur_pairwise.hpp"
#include "acgt_code.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

namespace miint {

// Hamming distance for aligned DNA sequences. Separately tracks gap-vs-base
// mismatches (indels) vs base-vs-base mismatches (substitutions). Operates on
// raw ASCII chars; inner loops are branchless for autovectorization.
// Gap character is '-'.
HammingResult compute_distance_hamming(const char *seq_a, const char *seq_b, int len) {
	// Full-length hamming distance (for > max_h_dist early exit check)
	int full_hamming = 0;
	for (int i = 0; i < len; i++) {
		full_hamming += (seq_a[i] != seq_b[i]);
	}

	// Compute unaligned lengths (strip trailing gaps)
	int len_a = len;
	while (len_a > 0 && seq_a[len_a - 1] == '-') {
		len_a--;
	}
	int len_b = len;
	while (len_b > 0 && seq_b[len_b - 1] == '-') {
		len_b--;
	}
	int trim_len = std::min(len_a, len_b);

	// Trimmed pass: count hamming and indels in the trimmed region
	int trimmed_hamming = 0;
	int num_indels = 0;
	for (int i = 0; i < trim_len; i++) {
		bool diff = (seq_a[i] != seq_b[i]);
		bool a_gap = (seq_a[i] == '-');
		bool b_gap = (seq_b[i] == '-');
		trimmed_hamming += diff;
		num_indels += (diff & (a_gap | b_gap));
	}

	// When indels are present, use trimmed hamming for substitution count
	// (matching Python deblur behavior: h_dist recomputed on trimmed region)
	int effective_hamming = (num_indels > 0) ? trimmed_hamming : full_hamming;
	int num_substitutions = effective_hamming - num_indels;

	return {full_hamming, num_indels, num_substitutions};
}

// Overload accepting pre-computed trailing-gap-stripped lengths, avoiding
// redundant scanning in the inner loop of deblur().
HammingResult compute_distance_hamming(const char *seq_a, const char *seq_b, int len, int prefix_len_a,
                                       int prefix_len_b) {
	int full_hamming = 0;
	for (int i = 0; i < len; i++) {
		full_hamming += (seq_a[i] != seq_b[i]);
	}

	int trim_len = std::min(prefix_len_a, prefix_len_b);
	int trimmed_hamming = 0;
	int num_indels = 0;
	for (int i = 0; i < trim_len; i++) {
		bool diff = (seq_a[i] != seq_b[i]);
		bool a_gap = (seq_a[i] == '-');
		bool b_gap = (seq_b[i] == '-');
		trimmed_hamming += diff;
		num_indels += (diff & (a_gap | b_gap));
	}

	int effective_hamming = (num_indels > 0) ? trimmed_hamming : full_hamming;
	int num_substitutions = effective_hamming - num_indels;

	return {full_hamming, num_indels, num_substitutions};
}

namespace {

// PairwiseDistance's aligner. The cost model: a gap column costs two mismatches,
// and of the alignments of least cost P = substitutions + 2 * gaps the one with
// the fewest gaps wins. Charging a gap like a single mismatch places indels near
// the read's end that MAFFT leaves as substitutions, moving the output away from
// the MSA path's.
//
// The model takes two passes to keep each WFA2 score limit tight (see
// WFA2BandedLinearAligner::align_ends_free). With mismatch 2 and gap 4 the score
// is 2P, and the pass settles every pair whose alignment has no gaps or that is
// too far apart. Otherwise a second pass with mismatch W = max_dist + 1 and gap
// 2W + 1 scores W * P + gaps, which orders by P and then by gaps while gaps < W.
// Its limit is one past the pass-1 alignment scored under the pass-2 weights:
// that alignment is itself a candidate, so the second pass always finds one.
class PairwiseAligner {
public:
	PairwiseAligner(int len, int band, int max_dist)
	    : end_free_(std::min(band, len)), max_dist_(max_dist), edit_weight_(max_dist + 1), least_cost_(2, 4, band),
	      fewest_gaps_(edit_weight_, 2 * edit_weight_ + 1, band) {
	}

	HammingResult Distance(const char *seq_a, const char *seq_b, int len) {
		const HammingResult far {max_dist_ + 1, 0, 0};
		// Past P = 2 * max_dist, substitutions + gaps >= P / 2 exceeds max_dist.
		auto counts = least_cost_.align_ends_free(seq_a, len, seq_b, len, end_free_, 4 * max_dist_ + 1);
		if (!counts) {
			return far;
		}
		if (counts->gaps > 0) {
			// Fewer gaps at the same P only raise substitutions + gaps = P - gaps.
			const int least_cost = counts->score / 2;
			if (least_cost - counts->gaps > max_dist_) {
				return far;
			}
			counts = fewest_gaps_.align_ends_free(seq_a, len, seq_b, len, end_free_,
			                                      edit_weight_ * least_cost + counts->gaps + 1);
			if (!counts) {
				throw std::logic_error("deblur: the fewest-gap pass found no alignment the least-cost pass did");
			}
		}
		if (counts->mismatches + counts->gaps > max_dist_) {
			return far;
		}
		return {counts->mismatches + counts->gaps + counts->free_end_gaps, counts->gaps, counts->mismatches};
	}

private:
	// Either end may stop up to band bases short: the overhang is free in the
	// cost, as an MSA's trailing gaps are trimmed, but counts toward
	// hamming_distance. Of ends that tie, WFA2 takes the first it reaches, the one
	// on the lowest diagonal (seq_b position minus seq_a position), not the one
	// with the least overhang, so such a pair's hamming_distance can carry up to
	// band more overhang.
	int end_free_;
	int max_dist_;
	int edit_weight_;
	WFA2BandedLinearAligner least_cost_;
	WFA2BandedLinearAligner fewest_gaps_;
};

// Two-bit-plane packing of ACGT sequences for word-parallel mismatch masks: the
// shift-0 popcount is the ungapped hamming distance, and the AND of the masks
// over every shift in [-band, band] is a lower bound on the edits of any
// alignment within that band (an aligned, unedited base of seq_a matches seq_b
// at its own diagonal offset, so it clears that shift's bit).
//
// Each sequence also carries the set of its q-grams, for the q-gram lemma: an
// edit spoils at most q of seq_a's q-grams and a trailing overhang of up to
// `band` bases at most `band`, so with e edits at least distinct(a) - q*e - band
// of seq_a's distinct q-grams occur in seq_b.
class PackedSequences {
public:
	static constexpr int kQ = 6;
	static constexpr int kQgramWords = (1 << (2 * kQ)) / 64;

	PackedSequences(const std::vector<DeblurSequence> &sequences, int len, int band)
	    : words_((len + 63) / 64), band_(band), n_(sequences.size()) {
		lo_.assign(n_ * words_, 0);
		hi_.assign(n_ * words_, 0);
		acgt_.assign(n_, 1);
		qgrams_.assign(n_ * kQgramWords, 0);
		distinct_qgrams_.assign(n_, 0);
		for (size_t s = 0; s < n_; s++) {
			const auto &seq = sequences[s].aligned_sequence;
			uint32_t gram = 0;
			for (int p = 0; p < len; p++) {
				int8_t code = AcgtCode(seq[p]);
				if (code < 0) {
					acgt_[s] = 0;
					code = 0;
				}
				lo_[s * words_ + p / 64] |= uint64_t(code & 1) << (p % 64);
				hi_[s * words_ + p / 64] |= uint64_t(code >> 1) << (p % 64);
				gram = ((gram << 2) | uint32_t(code)) & ((uint32_t(1) << (2 * kQ)) - 1);
				if (p >= kQ - 1) {
					qgrams_[s * kQgramWords + gram / 64] |= uint64_t(1) << (gram % 64);
				}
			}
			for (int w = 0; w < kQgramWords; w++) {
				distinct_qgrams_[s] += __builtin_popcountll(qgrams_[s * kQgramWords + w]);
			}
		}
		// valid_[(shift + band) * words_ + w]: positions p with p and p + shift in range.
		valid_.assign((2 * band + 1) * words_, 0);
		for (int shift = -band; shift <= band; shift++) {
			for (int p = std::max(0, -shift); p < std::min(len, len - shift); p++) {
				valid_[(shift + band) * words_ + p / 64] |= uint64_t(1) << (p % 64);
			}
		}
	}

	bool IsACGT(size_t s) const {
		return acgt_[s];
	}

	int Hamming(size_t a, size_t b) const {
		int h = 0;
		for (int w = 0; w < words_; w++) {
			h += __builtin_popcountll(Mismatch(a, b, 0, w));
		}
		return h;
	}

	// True when the q-gram lemma rules out an alignment of a and b with at most
	// max_edits edits.
	bool QgramsRuleOut(size_t a, size_t b, int max_edits) const {
		int shared = 0;
		for (int w = 0; w < kQgramWords; w++) {
			shared += __builtin_popcountll(qgrams_[a * kQgramWords + w] & qgrams_[b * kQgramWords + w]);
		}
		return shared < distinct_qgrams_[a] - kQ * max_edits - band_;
	}

	int ShiftedLowerBound(size_t a, size_t b) const {
		int bound = 0;
		for (int w = 0; w < words_; w++) {
			uint64_t all = Mismatch(a, b, 0, w);
			for (int shift = 1; shift <= band_ && all; shift++) {
				all &= Mismatch(a, b, shift, w) & Mismatch(a, b, -shift, w);
			}
			bound += __builtin_popcountll(all);
		}
		return bound;
	}

private:
	// Bits [start, start + 64) of sequence s's plane; out-of-range bits are 0
	// (masked off by valid_ anyway).
	uint64_t Extract(const std::vector<uint64_t> &plane, size_t s, int start) const {
		const int wi = start >= 0 ? start / 64 : -((-start + 63) / 64);
		const int off = start - wi * 64;
		auto word = [&](int k) -> uint64_t {
			return (k >= 0 && k < words_) ? plane[s * words_ + k] : 0;
		};
		return off == 0 ? word(wi) : (word(wi) >> off) | (word(wi + 1) << (64 - off));
	}

	uint64_t Mismatch(size_t a, size_t b, int shift, int w) const {
		const int start = w * 64 + shift;
		return ((lo_[a * words_ + w] ^ Extract(lo_, b, start)) | (hi_[a * words_ + w] ^ Extract(hi_, b, start))) &
		       valid_[(shift + band_) * words_ + w];
	}

	int words_;
	int band_;
	size_t n_;
	std::vector<uint64_t> lo_;
	std::vector<uint64_t> hi_;
	std::vector<uint8_t> acgt_;
	std::vector<uint64_t> valid_;
	std::vector<uint64_t> qgrams_;
	std::vector<int> distinct_qgrams_;
};

} // namespace

struct PairwiseDistance::Impl {
	const std::vector<DeblurSequence> &sequences;
	int len;
	int band;
	int max_dist;
	PackedSequences packed;
	// None at band 0, which Distance answers without aligning.
	std::unique_ptr<PairwiseAligner> aligner;

	Impl(const std::vector<DeblurSequence> &sequences, int len, int band, int max_dist)
	    : sequences(sequences), len(len), band(band), max_dist(max_dist), packed(sequences, len, band),
	      aligner(band > 0 ? std::make_unique<PairwiseAligner>(len, band, max_dist) : nullptr) {
	}
};

PairwiseDistance::PairwiseDistance(const std::vector<DeblurSequence> &sequences, int band, int max_dist) {
	if (sequences.empty()) {
		throw std::invalid_argument("PairwiseDistance: no sequences");
	}
	if (band < 0) {
		throw std::invalid_argument("PairwiseDistance: band must be >= 0");
	}
	if (max_dist < 0) {
		throw std::invalid_argument("PairwiseDistance: max_dist must be >= 0");
	}
	// PairwiseAligner's second-pass limit is at most (2 * max_dist + 1) * (max_dist + 1),
	// which must fit WFA2's int score.
	static_assert((2 * int64_t(kPairwiseMaxErrorDistSize - 1) + 1) * int64_t(kPairwiseMaxErrorDistSize) <=
	                  std::numeric_limits<int>::max(),
	              "kPairwiseMaxErrorDistSize overflows the second pass's score");
	static_assert((2 * int64_t(kPairwiseMaxErrorDistSize) + 1) * int64_t(kPairwiseMaxErrorDistSize + 1) >
	                  std::numeric_limits<int>::max(),
	              "kPairwiseMaxErrorDistSize is not the longest profile that fits");
	if (size_t(max_dist) + 1 > kPairwiseMaxErrorDistSize) {
		throw std::invalid_argument("error_profile has " + std::to_string(max_dist + 1) +
		                            " elements; pairwise alignment takes at most " +
		                            std::to_string(kPairwiseMaxErrorDistSize));
	}
	impl_ = std::make_unique<Impl>(sequences, static_cast<int>(sequences[0].aligned_sequence.size()), band, max_dist);
}

PairwiseDistance::~PairwiseDistance() = default;

// The packed prefilters settle most pairs of ACGT sequences without aligning them.
HammingResult PairwiseDistance::Distance(size_t i, size_t j) {
	auto &m = *impl_;
	const char *seq_a = m.sequences[i].aligned_sequence.c_str();
	const char *seq_b = m.sequences[j].aligned_sequence.c_str();
	if (m.band == 0) {
		int h = 0;
		for (int p = 0; p < m.len; p++) {
			h += seq_a[p] != seq_b[p];
		}
		return h > m.max_dist ? HammingResult {m.max_dist + 1, 0, 0} : HammingResult {h, 0, h};
	}
	if (m.packed.IsACGT(i) && m.packed.IsACGT(j)) {
		const int h0 = m.packed.Hamming(i, j);
		// One mismatch is never beaten by a gapped alignment (a gap is an edit too).
		if (h0 <= 1) {
			return {h0, 0, h0};
		}
		if (h0 > m.max_dist &&
		    (m.packed.QgramsRuleOut(i, j, m.max_dist) || m.packed.ShiftedLowerBound(i, j) > m.max_dist)) {
			return {m.max_dist + 1, 0, 0};
		}
	}
	return m.aligner->Distance(seq_a, seq_b, m.len);
}

std::vector<double> get_default_error_profile() {
	return {1, 0.06, 0.02, 0.02, 0.01, 0.005, 0.005, 0.005, 0.001, 0.001, 0.001, 0.0005};
}

// The deblur correction loop. distance(i, j) returns the HammingResult between
// sequences i and j under whichever alignment the caller chose.
template <typename Distance>
static void subtract_expected_errors(std::vector<DeblurSequence> &sequences, const std::vector<double> &error_dist,
                                     const DeblurParams &params, const DeblurInterruptCheck &interrupt,
                                     Distance &&distance) {
	const size_t n = sequences.size();
	const int max_h_dist = static_cast<int>(error_dist.size()) - 1;

	// Pre-allocate num_err buffer (reused per seq_i iteration)
	std::vector<double> num_err(error_dist.size());

	for (size_t i = 0; i < n; i++) {
		if (sequences[i].frequency <= 0) {
			continue;
		}

		for (size_t k = 0; k < error_dist.size(); k++) {
			num_err[k] = error_dist[k] * sequences[i].frequency;
		}

		if (num_err[1] < 0.1) {
			continue;
		}

		if (interrupt) {
			interrupt();
		}

		for (size_t j = 0; j < n; j++) {
			if (i == j) {
				continue;
			}

			auto dist = distance(i, j);

			if (dist.hamming_distance > max_h_dist) {
				continue;
			}

			// Index is safe: num_substitutions <= hamming_distance <= max_h_dist.
			// When num_indels > 0 and num_substitutions == 0, this indexes
			// num_err[0] (= error_dist[0] * freq) — matching Python's behavior
			// where indel-only neighbors get a large base correction, then
			// reduced by indel_prob.
			double correction = num_err[dist.num_substitutions];

			if (dist.num_indels > params.indel_max) {
				correction = 0;
			} else if (dist.num_indels > 0) {
				correction *= params.indel_prob;
			}

			sequences[j].frequency -= correction;
		}
	}
}

std::vector<DeblurResult> deblur(std::vector<DeblurSequence> sequences, const DeblurParams &params,
                                 const DeblurInterruptCheck &interrupt) {
	if (params.indel_max < 0) {
		throw std::invalid_argument("indel_max must be >= 0");
	}
	if (params.error_dist.size() == 1) {
		throw std::invalid_argument("error_dist must have at least 2 elements");
	}
	if (sequences.empty()) {
		return {};
	}

	const size_t n = sequences.size();

	// Uppercase all sequences (Python's Sequence.__init__ calls .upper())
	for (auto &s : sequences) {
		for (auto &c : s.aligned_sequence) {
			c = std::toupper(static_cast<unsigned char>(c));
		}
	}

	// Sort by frequency descending (stable sort for deterministic tie-breaking)
	std::stable_sort(sequences.begin(), sequences.end(),
	                 [](const DeblurSequence &a, const DeblurSequence &b) { return a.frequency > b.frequency; });

	// Validate: all aligned lengths must be equal
	const int aligned_len = static_cast<int>(sequences[0].aligned_sequence.size());
	for (size_t i = 1; i < n; i++) {
		if (static_cast<int>(sequences[i].aligned_sequence.size()) != aligned_len) {
			throw std::invalid_argument(params.pairwise ? "Not all sequences have the same length"
			                                            : "Not all sequences have the same aligned length");
		}
	}

	// unaligned_len: total count of non-gap characters. Used for error profile
	// normalization (mod_factor). Example: "A-G---" has unaligned_len=2.
	int unaligned_len = 0;
	for (size_t i = 0; i < n; i++) {
		const auto &seq = sequences[i].aligned_sequence;
		int non_gap = aligned_len - static_cast<int>(std::count(seq.begin(), seq.end(), '-'));
		if (params.pairwise && non_gap != aligned_len) {
			throw std::invalid_argument("pairwise alignment takes ungapped sequences; found '-' in " +
			                            sequences[i].label);
		}
		if (i == 0) {
			unaligned_len = non_gap;
		} else if (non_gap != unaligned_len) {
			throw std::invalid_argument("Not all sequences have the same unaligned length");
		}
	}

	// Resolve and normalize error profile
	std::vector<double> error_dist = params.error_dist.empty() ? get_default_error_profile() : params.error_dist;
	double mod_factor = std::pow(1.0 - params.mean_error, unaligned_len);
	for (auto &e : error_dist) {
		e /= mod_factor;
	}

	const int max_h_dist = static_cast<int>(error_dist.size()) - 1;

	if (params.pairwise) {
		// A pair with more than indel_max gap columns gets no correction, and one
		// with more than max_h_dist cannot pass, so neither needs a wider band.
		PairwiseDistance pairwise(sequences, std::min(params.indel_max, max_h_dist), max_h_dist);
		subtract_expected_errors(sequences, error_dist, params, interrupt,
		                         [&](size_t i, size_t j) { return pairwise.Distance(i, j); });
	} else {
		// prefix_lens[i]: index of last non-gap character + 1. Used for trimming
		// trailing gaps in pairwise distance computation. Example: "ACG---" has
		// prefix_len=3. This is what Python's rstrip('-') produces. For well-formed
		// MSA output (same input lengths, only internal gap insertion), it differs
		// from unaligned_len only when internal gaps are present.
		std::vector<int> prefix_lens(n);
		for (size_t i = 0; i < n; i++) {
			const auto &seq = sequences[i].aligned_sequence;
			int last = aligned_len;
			while (last > 0 && seq[last - 1] == '-') {
				last--;
			}
			prefix_lens[i] = last;
		}
		subtract_expected_errors(sequences, error_dist, params, interrupt, [&](size_t i, size_t j) {
			return compute_distance_hamming(sequences[i].aligned_sequence.c_str(),
			                                sequences[j].aligned_sequence.c_str(), aligned_len, prefix_lens[i],
			                                prefix_lens[j]);
		});
	}

	// Filter: keep sequences where round(frequency) > 0
	// std::nearbyint uses IEEE 754 round-to-nearest-even (banker's rounding),
	// matching Python 3's built-in round()
	std::vector<DeblurResult> results;
	results.reserve(n); // upper bound
	for (auto &s : sequences) {
		auto rounded = static_cast<int64_t>(std::nearbyint(s.frequency));
		if (rounded > 0) {
			std::string ungapped;
			ungapped.reserve(unaligned_len);
			for (char c : s.aligned_sequence) {
				if (c != '-') {
					ungapped += c;
				}
			}
			results.push_back({s.label, std::move(ungapped), rounded});
		}
	}

	return results;
}

} // namespace miint
