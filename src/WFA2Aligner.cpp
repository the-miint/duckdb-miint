#include "WFA2Aligner.hpp"

#include "cigar_reconstruction.hpp"
#include "sequence_utils.hpp"

#include <WFA2-lib/bindings/cpp/WFAligner.hpp>
#include <initializer_list>
#include <stdexcept>

namespace miint {

struct WFA2Aligner::Impl {
	// Score-scope aligner: faster path for align_score() when CIGAR is not needed.
	std::unique_ptr<wfa::WFAlignerGapAffine> score_aligner;

	// Alignment-scope aligner: computes CIGAR traceback + score. Uses MemoryMed
	// (piggyback backtrace) — near-MemoryHigh speed with bounded memory.
	std::unique_ptr<wfa::WFAlignerGapAffine> alignment_aligner;

	Impl(int mismatch, int gap_open, int gap_extend) {
		score_aligner = std::make_unique<wfa::WFAlignerGapAffine>(mismatch, gap_open, gap_extend, wfa::WFAligner::Score,
		                                                          wfa::WFAligner::MemoryMed);
		alignment_aligner = std::make_unique<wfa::WFAlignerGapAffine>(
		    mismatch, gap_open, gap_extend, wfa::WFAligner::Alignment, wfa::WFAligner::MemoryMed);
		score_aligner->setHeuristicNone();
		alignment_aligner->setHeuristicNone();
	}
};

WFA2Aligner::WFA2Aligner() : WFA2Aligner(4, 6, 2) {
}

WFA2Aligner::WFA2Aligner(int mismatch, int gap_open, int gap_extend) {
	if (mismatch <= 0) {
		throw std::invalid_argument("mismatch must be > 0");
	}
	if (gap_open < 0) {
		throw std::invalid_argument("gap_open must be >= 0");
	}
	if (gap_extend <= 0) {
		throw std::invalid_argument("gap_extend must be > 0");
	}
	impl_ = std::make_unique<Impl>(mismatch, gap_open, gap_extend);
}

WFA2Aligner::~WFA2Aligner() = default;
WFA2Aligner::WFA2Aligner(WFA2Aligner &&) noexcept = default;
WFA2Aligner &WFA2Aligner::operator=(WFA2Aligner &&) noexcept = default;

void WFA2Aligner::use_adaptive_heuristic() {
	// WFA2-lib's defaults (wavefront_aligner_attr_default).
	constexpr int min_wavefront_length = 10;
	constexpr int max_distance_threshold = 50;
	constexpr int steps_between_cutoffs = 1;
	for (auto *aligner : {impl_->score_aligner.get(), impl_->alignment_aligner.get()}) {
		aligner->setHeuristicWFadaptive(min_wavefront_length, max_distance_threshold, steps_between_cutoffs);
	}
}

std::optional<int> WFA2Aligner::align_score(const std::string &query, const std::string &subject) {
	if (query.empty() && subject.empty()) {
		return 0;
	}
	auto status = impl_->score_aligner->alignEnd2End(subject, query);
	if (status != wfa::WFAligner::StatusAlgCompleted) {
		return std::nullopt;
	}
	return -(impl_->score_aligner->getAlignmentScore());
}

std::optional<WFA2CigarResult> WFA2Aligner::align_cigar(const std::string &query, const std::string &subject) {
	if (query.empty() && subject.empty()) {
		return WFA2CigarResult {0, ""};
	}

	auto align_status = impl_->alignment_aligner->alignEnd2End(subject, query);
	if (align_status != wfa::WFAligner::StatusAlgCompleted) {
		return std::nullopt;
	}

	WFA2CigarResult result;
	result.cigar = impl_->alignment_aligner->getCIGAR(true);
	result.score = -(impl_->alignment_aligner->getAlignmentScore());
	return result;
}

std::optional<WFA2FullResult> WFA2Aligner::align_full(const std::string &query, const std::string &subject) {
	if (query.empty() && subject.empty()) {
		return WFA2FullResult {0, "", "", ""};
	}

	auto align_status = impl_->alignment_aligner->alignEnd2End(subject, query);
	if (align_status != wfa::WFAligner::StatusAlgCompleted) {
		return std::nullopt;
	}

	WFA2FullResult result;
	result.cigar = impl_->alignment_aligner->getCIGAR(true);
	result.score = -(impl_->alignment_aligner->getAlignmentScore());
	reconstruct_aligned_from_cigar(query, subject, result.cigar, result.query_aligned, result.subject_aligned);
	return result;
}

std::optional<WFA2FullResult> WFA2Aligner::align_full_semiglobal(const std::string &query, const std::string &subject) {
	if (query.empty() && subject.empty()) {
		return WFA2FullResult {0, "", "", ""};
	}

	// Semi-global: query (text) anchored end-to-end, subject (pattern) has free end gaps.
	// WFA2 convention: pattern=subject, text=query.
	// patternBeginFree/patternEndFree = subject length (all free)
	// textBeginFree/textEndFree = 0 (query anchored)
	auto align_status = impl_->alignment_aligner->alignEndsFree(subject, static_cast<int>(subject.size()),
	                                                            static_cast<int>(subject.size()), query, 0, 0);
	if (align_status != wfa::WFAligner::StatusAlgCompleted) {
		return std::nullopt;
	}

	WFA2FullResult result;
	result.cigar = impl_->alignment_aligner->getCIGAR(true);
	result.score = -(impl_->alignment_aligner->getAlignmentScore());
	reconstruct_aligned_from_cigar(query, subject, result.cigar, result.query_aligned, result.subject_aligned);
	return result;
}

namespace {
struct IupacMatchArgs {
	const char *pattern_data; // WFA2 pattern = subject
	int pattern_len;
	const char *text_data; // WFA2 text = query
	int text_len;
};

// Defensive OOB guard per WFA2 documentation (wavefront_sequences.h:46-52).
// WFA2 should never pass OOB indices for valid inputs, so this is a safety
// net — returning 0 (mismatch) is conservative and avoids UB on a library bug.
int iupac_match_callback(int pattern_pos, int text_pos, void *args) {
	auto *ctx = static_cast<IupacMatchArgs *>(args);
	if (pattern_pos >= ctx->pattern_len || text_pos >= ctx->text_len) {
		return 0;
	}
	return IupacMatch(ctx->pattern_data[pattern_pos], ctx->text_data[text_pos]) ? 1 : 0;
}
} // namespace

std::optional<WFA2CigarResult> WFA2Aligner::align_cigar_semiglobal_iupac(const std::string &query,
                                                                         const std::string &subject,
                                                                         int text_begin_free, int text_end_free) {
	// WFA2 resets its wavefront state on each alignEndsFree call (the library
	// re-initializes the wavefront allocator internally), so successive calls
	// on the same aligner instance with different free-gap caps are safe.
	// extract_linked_amplicon's two-pass anchored-then-partial strategy relies
	// on this — do not introduce a stateful guard or require per-pass instances.
	if (query.empty() && subject.empty()) {
		return WFA2CigarResult {0, ""};
	}

	IupacMatchArgs args {subject.data(), static_cast<int>(subject.size()), query.data(),
	                     static_cast<int>(query.size())};
	auto align_status = impl_->alignment_aligner->alignEndsFree(
	    iupac_match_callback, &args, static_cast<int>(subject.size()), static_cast<int>(subject.size()),
	    static_cast<int>(subject.size()), static_cast<int>(query.size()), text_begin_free, text_end_free);
	if (align_status != wfa::WFAligner::StatusAlgCompleted) {
		return std::nullopt;
	}

	WFA2CigarResult result;
	result.cigar = impl_->alignment_aligner->getCIGAR(true);
	result.score = -(impl_->alignment_aligner->getAlignmentScore());
	return result;
}

struct WFA2BandedLinearAligner::Impl {
	int mismatch;
	int indel;
	wfa::WFAlignerGapLinear aligner;

	Impl(int mismatch, int indel)
	    : mismatch(mismatch), indel(indel),
	      aligner(mismatch, indel, wfa::WFAligner::Alignment, wfa::WFAligner::MemoryHigh) {
	}
};

WFA2BandedLinearAligner::WFA2BandedLinearAligner(int mismatch, int indel, int band) {
	if (mismatch <= 0 || indel <= 0) {
		throw std::invalid_argument("mismatch and indel must be > 0");
	}
	if (band < 1) {
		throw std::invalid_argument("band must be >= 1");
	}
	impl_ = std::make_unique<Impl>(mismatch, indel);
	impl_->aligner.setHeuristicNone();
	// WFA2's static band admits one diagonal past each limit: the cut-off runs
	// after a wavefront is extended and checked for the end, and the cut
	// diagonal's offsets stay readable to the next score. So [-(band - 1), band - 1]
	// confines alignments to [-band, band] exactly, and band 0 cannot be expressed.
	impl_->aligner.setHeuristicBandedStatic(-(band - 1), band - 1);
}

WFA2BandedLinearAligner::~WFA2BandedLinearAligner() = default;

std::optional<WFA2ColumnCounts> WFA2BandedLinearAligner::align_ends_free(const char *pattern, int pattern_len,
                                                                         const char *text, int text_len, int end_free,
                                                                         int max_score) {
	if (max_score <= 0) {
		throw std::invalid_argument("max_score must be > 0");
	}
	impl_->aligner.setMaxAlignmentSteps(max_score);
	auto status = impl_->aligner.alignEndsFree(pattern, pattern_len, 0, end_free, text, text_len, 0, end_free);
	switch (status) {
	case wfa::WFAligner::StatusAlgCompleted:
		break;
	case wfa::WFAligner::StatusMaxStepsReached: // every alignment scores max_score or more
	case wfa::WFAligner::StatusAlgPartial:      // the band cuts off every path to the ends
		return std::nullopt;
	default:
		throw std::runtime_error("WFA2BandedLinearAligner: WFA2 alignment failed with status " +
		                         std::to_string(static_cast<int>(status)));
	}
	uint32_t *ops;
	int num_ops;
	impl_->aligner.getCIGAR(true, &ops, &num_ops);
	WFA2ColumnCounts counts {0, 0, 0, 0};
	for (int i = 0; i < num_ops; i++) {
		const int len = static_cast<int>(ops[i] >> 4);
		switch (ops[i] & 0xf) {
		case 7: // =
			break;
		case 8: // X
			counts.mismatches += len;
			break;
		case 1: // I
		case 2: // D
			counts.gaps += len;
			break;
		default:
			throw std::runtime_error("WFA2BandedLinearAligner: unexpected CIGAR operation");
		}
	}
	// WFA2 appends the free tail to the CIGAR as I or D columns. The score, which
	// leaves it out, tells the aligned gaps apart from it.
	counts.score = -impl_->aligner.getAlignmentScore();
	const int gap_score = counts.score - counts.mismatches * impl_->mismatch;
	if (gap_score < 0 || gap_score % impl_->indel != 0 || gap_score / impl_->indel > counts.gaps) {
		throw std::runtime_error("WFA2BandedLinearAligner: score does not match the CIGAR");
	}
	counts.free_end_gaps = counts.gaps - gap_score / impl_->indel;
	counts.gaps -= counts.free_end_gaps;
	return counts;
}

} // namespace miint
