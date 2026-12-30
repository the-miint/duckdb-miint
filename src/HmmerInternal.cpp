#include "HmmerInternal.hpp"

#include <string>
#include <vector>

namespace miint {
namespace hmmer {

std::string Character(unsigned char c) {
	if (c >= ' ' && c <= '~') {
		return std::string("'") + static_cast<char>(c) + "'";
	}
	char text[16];
	std::snprintf(text, sizeof(text), "byte 0x%02X", c);
	return text;
}

void CheckSeed(const std::optional<int64_t> &seed) {
	if (seed && *seed <= 0) {
		throw std::invalid_argument("seed must be > 0 (got " + std::to_string(*seed) +
		                            "): HMMER takes 0 to mean an arbitrary seed, so results would vary between runs");
	}
}

std::unique_ptr<ESL_ALPHABET, AlphabetDestroyer> NewAlphabet(int type) {
	std::unique_ptr<ESL_ALPHABET, AlphabetDestroyer> abc(esl_alphabet_Create(type));
	if (!abc) {
		ThrowOutOfMemory();
	}
	return abc;
}

std::unique_ptr<P7_BG, BackgroundDestroyer> NewBackground(const ESL_ALPHABET *abc) {
	std::unique_ptr<P7_BG, BackgroundDestroyer> bg(p7_bg_Create(abc));
	if (!bg) {
		ThrowOutOfMemory();
	}
	return bg;
}

Pipeline NewPipeline(bool long_targets) {
	Pipeline pipeline(
	    p7_pipeline_Create(nullptr, INITIAL_LENGTH, INITIAL_LENGTH, long_targets ? TRUE : FALSE, p7_SEARCH_SEQS));
	if (!pipeline) {
		ThrowOutOfMemory();
	}
	return pipeline;
}

OptimizedProfile NewProfile(const P7_HMM &hmm, const ESL_ALPHABET *abc, const P7_BG *bg) {
	std::unique_ptr<P7_PROFILE, ProfileDestroyer> gm(p7_profile_Create(hmm.M, abc));
	OptimizedProfile om(p7_oprofile_Create(hmm.M, abc));
	if (!gm || !om) {
		ThrowOutOfMemory();
	}
	if (p7_ProfileConfig(&hmm, bg, gm.get(), INITIAL_LENGTH, p7_LOCAL) != eslOK ||
	    p7_oprofile_Convert(gm.get(), om.get()) != eslOK) {
		ThrowOutOfMemory();
	}
	return om;
}

void RunRanges(const ForEach &for_each, size_t n, const RangeWork &work) {
	if (for_each) {
		for_each(n, work);
	} else {
		work(0, n);
	}
}

void ThrowModelRefused(const char *model, const P7_PIPELINE &pli) {
	throw std::runtime_error(std::string("HMMER refused model '") + model + "': " + pli.errbuf);
}

void CheckSearchStatus(int status, const P7_PIPELINE &pli) {
	if (status == eslEMEM) {
		ThrowOutOfMemory();
	}
	if (status != eslOK) {
		const std::string message = TakeExceptionMessage();
		throw std::runtime_error("HMMER's search failed: " + (message.empty() ? std::string(pli.errbuf) : message));
	}
}

void CheckLength(uint64_t length, uint64_t most, const char *search) {
	if (length == 0) {
		throw SequenceError("is empty");
	}
	if (length > most) {
		throw SequenceError("has " + std::to_string(length) + " residues; " + search + " takes at most " +
		                    std::to_string(most));
	}
}

ESL_DSQ DigitizeResidue(const ESL_ALPHABET *abc, unsigned char c, int64_t position) {
	const ESL_DSQ x = c < 128 && c != '-' ? abc->inmap[c] : eslDSQ_ILLEGAL;
	if (!esl_abc_XIsValid(abc, x)) {
		throw SequenceError("has " + Character(c) + " at position " + std::to_string(position) +
		                    ", not a residue of alphabet " + esl_abc_DecodeType(abc->type));
	}
	return x;
}

void CheckOneAlphabet(const std::vector<Model> &models) {
	for (const auto &model : models) {
		const P7_HMM &first = models.front().Hmm();
		const P7_HMM &hmm = model.Hmm();
		if (hmm.abc->type != first.abc->type) {
			throw std::invalid_argument(std::string("Model '") + first.name + "' is " +
			                            esl_abc_DecodeType(first.abc->type) + " and model '" + hmm.name + "' is " +
			                            esl_abc_DecodeType(hmm.abc->type) + ": a search's models share one alphabet");
		}
	}
}

CutoffName NameOf(Cutoff cutoff) {
	switch (cutoff) {
	case Cutoff::GATHERING:
		return {"gathering", p7H_GA, "gathering_threshold"};
	case Cutoff::TRUSTED:
		return {"trusted", p7H_TC, "trusted_cutoff"};
	case Cutoff::NOISE:
		return {"noise", p7H_NC, "noise_cutoff"};
	case Cutoff::NONE:
		break;
	}
	return {"", 0, ""};
}

void CheckCutoff(const std::vector<Model> &models, Cutoff cutoff) {
	if (cutoff == Cutoff::NONE) {
		return;
	}
	const CutoffName name = NameOf(cutoff);
	for (const auto &model : models) {
		const P7_HMM &hmm = model.Hmm();
		if (!(hmm.flags & name.flag)) {
			throw std::invalid_argument(std::string("Model '") + hmm.name + "' has no " + name.name + " cutoff: its " +
			                            name.columns + "_sequence and " + name.columns + "_domain are NULL");
		}
	}
}

void ConfigurePipeline(P7_PIPELINE *pli, const PipelineOptions &options) {
	if (options.max_evalue) {
		pli->E = *options.max_evalue;
	}
	if (options.min_bit_score) {
		pli->T = *options.min_bit_score;
		pli->by_E = FALSE;
	}
	if (options.include_max_evalue) {
		pli->incE = *options.include_max_evalue;
	}
	if (options.include_min_bit_score) {
		pli->incT = *options.include_min_bit_score;
		pli->inc_by_E = FALSE;
	}
	if (options.cutoff != Cutoff::NONE) {
		pli->T = pli->domT = 0.0;
		pli->by_E = pli->dom_by_E = FALSE;
		pli->incT = pli->incdomT = 0.0;
		pli->inc_by_E = pli->incdom_by_E = FALSE;
		pli->use_bit_cutoffs = NameOf(options.cutoff).flag;
	}
	if (!options.null2.value_or(true)) {
		pli->do_null2 = FALSE;
	}
	if (!options.bias_filter.value_or(true)) {
		pli->do_biasfilter = FALSE;
	}
	// The domain definition shares this generator, and reseeds it with this
	// seed before each sequence's (nhmmer: each window's) stochastic traceback.
	if (options.seed) {
		esl_randomness_Init(pli->r, static_cast<uint32_t>(*options.seed));
	}
}

} // namespace hmmer
} // namespace miint
