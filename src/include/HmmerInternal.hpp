#pragma once

// What miint's HMMER code shares that names HMMER's or Easel's types: the
// sources and tests in HMMER_MIINT_SOURCES (cmake/deps/hmmer.cmake), which have
// HMMER's include path. Nothing else can include it.
#include <cstdint>
#include <cstdio>
#include <memory>
#include <new>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include "HmmerProfile.hpp"
#include "HmmerSearch.hpp" // Cutoff, ForEach, Model, PipelineOptions, SequenceError

extern "C" {
#include "hmmer.h"
}

namespace miint {
namespace hmmer {

struct HmmFileCloser {
	void operator()(P7_HMMFILE *hfp) const {
		p7_hmmfile_Close(hfp);
	}
};
struct AlphabetDestroyer {
	void operator()(ESL_ALPHABET *abc) const {
		esl_alphabet_Destroy(abc);
	}
};
struct ModelDestroyer {
	void operator()(P7_HMM *hmm) const {
		p7_hmm_Destroy(hmm);
	}
};
struct BackgroundDestroyer {
	void operator()(P7_BG *bg) const {
		p7_bg_Destroy(bg);
	}
};
struct ProfileDestroyer {
	void operator()(P7_PROFILE *gm) const {
		p7_profile_Destroy(gm);
	}
};
struct OptimizedProfileDestroyer {
	void operator()(P7_OPROFILE *om) const {
		p7_oprofile_Destroy(om); // a clone's frees only itself
	}
};
struct PipelineDestroyer {
	void operator()(P7_PIPELINE *pli) const {
		p7_pipeline_Destroy(pli);
	}
};
struct HitsDestroyer {
	void operator()(P7_TOPHITS *th) const {
		p7_tophits_Destroy(th);
	}
};
struct SequenceDestroyer {
	void operator()(ESL_SQ *sq) const {
		esl_sq_Destroy(sq);
	}
};
using OptimizedProfile = std::unique_ptr<P7_OPROFILE, OptimizedProfileDestroyer>;

// A HMMER call that can fail only for want of memory has failed. Its exception
// message is taken, so that it cannot be blamed on a later call.
[[noreturn]] inline void ThrowOutOfMemory() {
	TakeExceptionMessage();
	throw std::bad_alloc();
}

// A real number as an error message shows it.
inline std::string Number(double value) {
	char text[32];
	std::snprintf(text, sizeof(text), "%g", value);
	return text;
}

// Throws std::invalid_argument "<name> must be <range> (got <value>)" when
// <value> is given and <in> refuses it; <range> says what <in> takes. A NaN
// fails every comparison, so every range refuses it.
template <typename T, typename In>
void Require(const std::optional<T> &value, const char *name, const char *range, In in) {
	if (value && !in(*value)) {
		std::string got;
		if constexpr (std::is_floating_point_v<T>) {
			got = Number(*value);
		} else {
			got = std::to_string(*value);
		}
		throw std::invalid_argument(std::string(name) + " must be " + range + " (got " + got + ")");
	}
}
inline constexpr auto Positive = [](auto x) {
	return x > 0;
};

// Throws std::invalid_argument for a <seed> of 0 or less: HMMER takes 0 to mean
// an arbitrary seed. Defined in HmmerInternal.cpp.
void CheckSeed(const std::optional<int64_t> &seed);

// <message>, one of HMMER's, without the newline some of them end with, which
// the error's reader does not need. Defined in HmmerProfile.cpp.
std::string WithoutTrailingWhitespace(std::string_view message);

// A character of a sequence, as a message shows it: printable ASCII (' ' to
// '~', whatever the locale, which std::isprint follows) in quotes ('x'), any
// other byte by its value (byte 0x0A). Defined in HmmerInternal.cpp.
std::string Character(unsigned char c);

// <hmm> as one row of read_hmm (ProfileHmm), which names <format>, a
// p7_HMMFILE_* code of a text format. <hmm> must have a consensus (p7H_CONS):
// HMMER's reader sets one only for formats older than HMMER3/e, so ParseProfile
// sets it first. Throws std::logic_error when it has none, or for another
// format code. Defined in HmmerProfile.cpp.
ProfileHmm ToProfileHmm(const P7_HMM *hmm, int format);

// CheckSearchOptions (HmmerSearch.hpp), defined with it in HmmerSearch.cpp,
// giving <max_sensitivity_reason> as why max_sensitivity excludes a filter
// setting: each search words its own (HmmerLongTarget.cpp, Configure, says what
// nhmmer's --max sets).
void CheckSearchOptions(const SearchOptions &options, const char *max_sensitivity_reason);

// What both searches share (HmmerSearch.cpp, HmmerLongTarget.cpp), defined in
// HmmerInternal.cpp.

using Pipeline = std::unique_ptr<P7_PIPELINE, PipelineDestroyer>;

// The target length a query's profile is first configured for, as hmmsearch
// and nhmmer configure it (p7_ProfileConfig()'s L), and the sizes a pipeline is
// first made for (hmmsearch and nhmmer give the query's model size; a pipeline
// grows as it needs, so the hint changes no result). Each search sets every
// target's own length before it searches it.
constexpr int INITIAL_LENGTH = 100;

// Each throws std::bad_alloc where HMMER or Easel can't allocate.
// <type>'s alphabet.
std::unique_ptr<ESL_ALPHABET, AlphabetDestroyer> NewAlphabet(int type);
// <abc>'s background (null model).
std::unique_ptr<P7_BG, BackgroundDestroyer> NewBackground(const ESL_ALPHABET *abc);
// A pipeline with p7_pipeline_Create()'s defaults, for long targets (nhmmer's)
// or not (hmmsearch's).
Pipeline NewPipeline(bool long_targets);
// <hmm>'s optimized profile, configured for local multihit alignment as
// hmmsearch and nhmmer configure each query: p7_ProfileConfig() at
// INITIAL_LENGTH, then p7_oprofile_Convert(). The generic profile is freed.
OptimizedProfile NewProfile(const P7_HMM &hmm, const ESL_ALPHABET *abc, const P7_BG *bg);

// Runs <work> over [0, n): through <for_each> when it is given, else on this
// thread. Ranges may run at once, so <work> writes only its own range's items
// and only reads what the ranges share.
void RunRanges(const ForEach &for_each, size_t n, const RangeWork &work);

// Throws std::runtime_error: HMMER's pipeline refused <model>
// (p7_pli_NewModel(), p7_pli_NewModelThresholds()), in the pipeline's words.
[[noreturn]] void ThrowModelRefused(const char *model, const P7_PIPELINE &pli);

// Throws for a search call's <status> other than eslOK: std::bad_alloc for
// eslEMEM, else std::runtime_error with HMMER's message.
void CheckSearchStatus(int status, const P7_PIPELINE &pli);

// Throws SequenceError when a target of <length> residues is empty, or longer
// than <most>, the most <search> ("HMMER's search", "nhmmer's search") takes.
void CheckLength(uint64_t length, uint64_t most, const char *search);

// <c>, the residue at 1-based <position> of a target, digitized in <abc> as
// hmmsearch's FASTA reader takes it (easel/esl_sqio_ascii.c, inmap_fasta()):
// each symbol of the alphabet or a synonym of one, in either case, and '*',
// but not the gap '-'. Unlike that reader, it refuses whitespace, which there
// separates lines, so that each position of a hit is a position in the target.
// Throws SequenceError naming the character and its position.
ESL_DSQ DigitizeResidue(const ESL_ALPHABET *abc, unsigned char c, int64_t position);

// Throws std::invalid_argument when <models> don't share one alphabet, naming
// the first model and the first of another alphabet.
void CheckOneAlphabet(const std::vector<Model> &models);

// What a cutoff is called, which of a model's flags says it has one, and the
// columns its pair comes from.
struct CutoffName {
	const char *name;
	int flag;
	const char *columns;
};
CutoffName NameOf(Cutoff cutoff);

// Throws std::invalid_argument when <cutoff> isn't NONE and a model lacks it,
// naming the first such model.
void CheckCutoff(const std::vector<Model> &models, Cutoff cutoff);

// Sets <pli>'s fields as p7_pipeline_Create() sets them from the options both
// searches take: the reporting and inclusion thresholds, or a model's cutoffs in
// their place; null2, the bias filter and the seed. Each search sets the rest,
// the filter thresholds and max_sensitivity's among them, which differ.
void ConfigurePipeline(P7_PIPELINE *pli, const PipelineOptions &options);

} // namespace hmmer
} // namespace miint
