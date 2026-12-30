#include "HmmerBuild.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>

#include "HmmerInternal.hpp"

namespace miint {
namespace hmmer {

namespace {

struct BuilderDestroyer {
	void operator()(P7_BUILDER *bld) const {
		p7_builder_Destroy(bld);
	}
};
struct MsaDestroyer {
	void operator()(ESL_MSA *msa) const {
		esl_msa_Destroy(msa);
	}
};
using DigitalMsa = std::unique_ptr<ESL_MSA, MsaDestroyer>;

// <alphabet>'s Easel type (eslAMINO, eslDNA, eslRNA), in any case, or eslUNKNOWN when
// HMMER's hmmbuild has no option for it.
int AlphabetType(const std::string &alphabet) {
	const int type = esl_abc_EncodeTypeMem(const_cast<char *>(alphabet.data()), static_cast<int>(alphabet.size()));
	return type == eslAMINO || type == eslDNA || type == eslRNA ? type : eslUNKNOWN;
}

// How many cells of <cell_bytes> bytes Easel's matrix constructors can handle:
// they find rows by multiplying in an int, and the allocation's size in a size_t,
// which wasm has at 32 bits.
constexpr size_t MaxMatrixCells(size_t cell_bytes) {
	return std::min(static_cast<size_t>(INT_MAX), SIZE_MAX / cell_bytes);
}

bool UnitInterval(double x) {
	return x >= 0 && x <= 1;
}

// Throws for a HMMER call's <status> other than eslOK: std::bad_alloc for
// eslEMEM, else BuildError with HMMER's message as hmmbuild prints it, which is
// <errbuf> where the call wrote one there, else the exception it raised.
void CheckBuildStatus(int status, const char *errbuf) {
	if (status == eslOK) {
		return;
	}
	if (status == eslEMEM) {
		ThrowOutOfMemory();
	}
	const std::string exception = TakeExceptionMessage();
	const std::string message = WithoutTrailingWhitespace(errbuf[0] != '\0' ? errbuf : exception);
	throw BuildError(message.empty() ? "HMMER's model builder failed (Easel status " + std::to_string(status) + ")"
	                                 : message);
}

// <alignment> as a digital ESL_MSA of <abc>, named, with each sequence read as
// esl_msafile_afa_Read() reads it (easel/esl_msafile_afa.c): through the
// alphabet's input map, which takes residues and their synonyms in either case,
// '*', the gaps '-', '.' and '_', and '~'. That reader's own copy of the map
// also takes ' ', which it drops, and NUL; the alphabet's refuses both.
DigitalMsa Digitize(const Alignment &alignment, const ESL_ALPHABET *abc) {
	const auto &sequences = alignment.sequences;
	if (sequences.empty()) {
		throw std::invalid_argument("Alignment '" + alignment.name + "' has no sequences");
	}
	// esl_msa_CreateDigital() takes an int.
	if (sequences.size() > static_cast<size_t>(INT_MAX)) {
		throw std::invalid_argument("Alignment '" + alignment.name + "' has " + std::to_string(sequences.size()) +
		                            " sequences; HMMER takes at most " + std::to_string(INT_MAX));
	}
	const size_t columns = sequences.front().residues.size();
	if (columns == 0) {
		throw BuildError("has no columns", 0);
	}
	// esl_msaweight_PB_adv() counts residues in a (columns + 1) x Kp matrix
	// (esl_mat_ICreate()).
	const size_t max_columns = MaxMatrixCells(sizeof(int)) / static_cast<size_t>(abc->Kp) - 1;
	if (columns > max_columns) {
		throw BuildError("has " + std::to_string(columns) + " columns; HMMER takes at most " +
		                 std::to_string(max_columns) + " of alphabet " + esl_abc_DecodeType(abc->type));
	}

	DigitalMsa msa(esl_msa_CreateDigital(abc, static_cast<int>(sequences.size()), static_cast<int64_t>(columns)));
	if (!msa) {
		ThrowOutOfMemory();
	}
	CheckBuildStatus(esl_msa_SetName(msa.get(), alignment.name.c_str(), -1), "");
	for (size_t i = 0; i < sequences.size(); i++) {
		const std::string &residues = sequences[i].residues;
		if (residues.size() != columns) {
			throw BuildError("has " + std::to_string(residues.size()) + " columns; the model's first sequence has " +
			                     std::to_string(columns),
			                 i);
		}
		ESL_DSQ *ax = msa->ax[i];
		for (size_t j = 0; j < columns; j++) {
			const auto c = static_cast<unsigned char>(residues[j]);
			const ESL_DSQ x = c < 128 ? abc->inmap[c] : eslDSQ_ILLEGAL;
			if (!esl_abc_XIsValid(abc, x)) {
				throw BuildError("has " + Character(c) + " at column " + std::to_string(j + 1) + ", which alphabet " +
				                     esl_abc_DecodeType(abc->type) + " does not take",
				                 i);
			}
			ax[j + 1] = x; // ax[0] and ax[columns + 1] are sentinels
		}
		CheckBuildStatus(esl_msa_SetSeqName(msa.get(), static_cast<int>(i), sequences[i].name.c_str(), -1), "");
	}
	CheckBuildStatus(esl_msa_SetDefaultWeights(msa.get()), "");
	return msa;
}

// apply_fixed_gap_params() of HMMER's src/hmmbuild.c (a program's source, not in the library), as hmmbuild
// applies it after p7_Builder(): <popen> and <pextend>, either -1 for unset, set
// every node's transitions, after calibration.
void ApplyFixedGapParams(P7_HMM *hmm, double popen, double pextend) {
	for (int k = 0; k <= hmm->M; k++) {
		if (popen != -1) {
			hmm->t[k][p7H_MM] = 1.0 - 2 * popen;
			hmm->t[k][p7H_MI] = popen;
			hmm->t[k][p7H_MD] = popen;
		}
		if (pextend != -1) {
			hmm->t[k][p7H_IM] = 1.0 - pextend;
			hmm->t[k][p7H_II] = pextend;
			hmm->t[k][p7H_DM] = 1.0 - pextend;
			hmm->t[k][p7H_DD] = pextend;
		}
	}
	// Node M's special transitions, overwriting a little of the above.
	if (popen != -1) {
		hmm->t[hmm->M][p7H_MM] = 1.0 - popen;
	}
	hmm->t[hmm->M][p7H_MD] = 0.;
	hmm->t[hmm->M][p7H_DM] = 1.0;
	hmm->t[hmm->M][p7H_DD] = 0.;
}

// Refuses a model calibrated to an infinite or NaN statistic, which some settings
// give (a very low effective_sequence_count under prior LAPLACE), and many a
// sequence of unknown residues alone under single_matrix. hmmbuild writes it; read_hmm and
// the searches refuse it.
void CheckStatistics(const P7_HMM *hmm) {
	const std::pair<const char *, int> statistics[] = {{"msv_mu", p7_MMU},       {"msv_lambda", p7_MLAMBDA},
	                                                   {"viterbi_mu", p7_VMU},   {"viterbi_lambda", p7_VLAMBDA},
	                                                   {"forward_tau", p7_FTAU}, {"forward_lambda", p7_FLAMBDA}};
	for (const auto &[name, index] : statistics) {
		if (!std::isfinite(hmm->evparam[index])) {
			throw BuildError(std::string("calibration gave ") + name + " " + Number(hmm->evparam[index]) +
			                 ", not a finite number");
		}
	}
}

// Sets <bld>'s fields as p7_builder_Create() sets them from hmmbuild's options
// (src/p7_builder.c). <bld> holds p7_builder_Create()'s defaults without
// options, which are hmmbuild's defaults.
void ApplyCreateOptions(P7_BUILDER *bld, const BuildOptions &options) {
	if (options.weighting) {
		switch (*options.weighting) {
		case Weighting::POSITION_BASED:
			bld->wgt_strategy = p7_WGT_PB;
			break;
		case Weighting::GSC:
			bld->wgt_strategy = p7_WGT_GSC;
			break;
		case Weighting::BLOSUM:
			bld->wgt_strategy = p7_WGT_BLOSUM;
			break;
		case Weighting::NONE:
			bld->wgt_strategy = p7_WGT_NONE;
			break;
		}
	}
	if (options.effective_weighting) {
		switch (*options.effective_weighting) {
		case EffectiveWeighting::ENTROPY:
			bld->effn_strategy = p7_EFFN_ENTROPY;
			break;
		case EffectiveWeighting::CLUSTER:
			bld->effn_strategy = p7_EFFN_CLUST;
			break;
		case EffectiveWeighting::NONE:
			bld->effn_strategy = p7_EFFN_NONE;
			break;
		}
	}
	if (options.effective_sequence_count) {
		bld->effn_strategy = p7_EFFN_SET;
		bld->eset = *options.effective_sequence_count;
	}
	if (options.relative_entropy) {
		bld->re_target = *options.relative_entropy;
	}
	bld->symfrac = options.symbol_fraction.value_or(bld->symfrac);
	bld->fragthresh = options.fragment_threshold.value_or(bld->fragthresh);
	bld->wid = options.weighting_identity.value_or(bld->wid);
	bld->esigma = options.entropy_sigma.value_or(bld->esigma);
	bld->eid = options.cluster_identity.value_or(bld->eid);
	bld->EmL = options.msv_length.value_or(bld->EmL);
	bld->EmN = options.msv_count.value_or(bld->EmN);
	bld->EvL = options.viterbi_length.value_or(bld->EvL);
	bld->EvN = options.viterbi_count.value_or(bld->EvN);
	bld->EfL = options.forward_length.value_or(bld->EfL);
	bld->EfN = options.forward_count.value_or(bld->EfN);
	bld->Eft = options.forward_tail_mass.value_or(bld->Eft);
	if (options.seed) {
		// CheckBuildOptions has refused seed 0, so calibration reseeds for each model.
		esl_randomness_Destroy(bld->r);
		bld->r = esl_randomness_CreateFast(static_cast<uint32_t>(*options.seed));
		if (!bld->r) {
			ThrowOutOfMemory();
		}
	}
	if (options.prior && *options.prior != Prior::DEFAULT) {
		p7_prior_Destroy(bld->prior);
		bld->prior = nullptr; // --pnone
		if (*options.prior == Prior::LAPLACE) {
			bld->prior = p7_prior_CreateLaplace(bld->abc);
			if (!bld->prior) {
				ThrowOutOfMemory();
			}
		}
	}
}

// Sets <bld>'s fields as hmmbuild's usual_master() sets them (src/hmmbuild.c):
// the longest insert, the gap probabilities, single_matrix's score system from
// <bg>, and the window length.
void ApplyMasterOptions(P7_BUILDER *bld, const BuildOptions &options, P7_BG *bg) {
	if (options.max_insert_length) {
		bld->max_insert_len = *options.max_insert_length;
	}
	const bool nucleic = bld->abc->type == eslDNA || bld->abc->type == eslRNA;
	const double popen = options.gap_open.value_or(nucleic ? 0.03125 : 0.02);
	const double pextend = options.gap_extend.value_or(nucleic ? 0.75 : 0.4);
	if (options.single_matrix.value_or(false)) {
		// hmmbuild's --mx defaults to BLOSUM62, and Easel takes an option given its
		// default's text as not given (esl_opt_IsUsed()), so under DNA or RNA
		// BLOSUM62 is DNA1. The score system also sets the builder's gap
		// probabilities.
		std::string matrix = options.matrix.value_or("BLOSUM62");
		if (nucleic && matrix == "BLOSUM62") {
			matrix = "DNA1";
		}
		CheckBuildStatus(p7_builder_LoadScoreSystem(bld, matrix.c_str(), popen, pextend, bg), bld->errbuf);
	} else {
		if (options.gap_open) {
			bld->popen = popen;
		}
		if (options.gap_extend) {
			bld->pextend = pextend;
		}
	}
	if (options.window_length) {
		bld->w_len = *options.window_length;
	}
	bld->w_beta = options.window_beta.value_or(bld->w_beta);
}

} // namespace

void CheckBuildOptions(const BuildOptions &options) {
	if (AlphabetType(options.alphabet) == eslUNKNOWN) {
		throw std::invalid_argument("alphabet must be amino, DNA or RNA (got '" + options.alphabet + "')");
	}

	const char *unit = "in [0, 1]";
	Require(options.symbol_fraction, "symbol_fraction", unit, UnitInterval);
	Require(options.fragment_threshold, "fragment_threshold", unit, UnitInterval);
	Require(options.weighting_identity, "weighting_identity", unit, UnitInterval);
	Require(options.cluster_identity, "cluster_identity", unit, UnitInterval);
	Require(options.window_beta, "window_beta", unit, UnitInterval);
	Require(options.effective_sequence_count, "effective_sequence_count", "> 0", Positive);
	Require(options.relative_entropy, "relative_entropy", "> 0", Positive);
	Require(options.entropy_sigma, "entropy_sigma", "> 0", Positive);
	Require(options.gap_open, "gap_open", "in [0, 0.5)", [](double x) { return x >= 0 && x < 0.5; });
	Require(options.gap_extend, "gap_extend", "in [0, 1)", [](double x) { return x >= 0 && x < 1; });
	Require(options.forward_tail_mass, "forward_tail_mass", "in (0, 1)", [](double x) { return x > 0 && x < 1; });
	Require(options.msv_length, "msv_length", "> 0", Positive);
	Require(options.msv_count, "msv_count", "> 0", Positive);
	Require(options.viterbi_length, "viterbi_length", "> 0", Positive);
	Require(options.viterbi_count, "viterbi_count", "> 0", Positive);
	Require(options.forward_length, "forward_length", "> 0", Positive);
	Require(options.forward_count, "forward_count", "> 0", Positive);
	Require(options.window_length, "window_length", "> 0", Positive);
	// From 2^24 on, HMMER's background model of a random sequence of length L has
	// L / (L + 1) = 1 in a float, and every score is infinite.
	const auto length = [](const std::optional<int32_t> &value, const char *name) {
		Require(value, name, "<= 16777215", [](int32_t x) { return x <= 16777215; });
	};
	length(options.msv_length, "msv_length");
	length(options.viterbi_length, "viterbi_length");
	length(options.forward_length, "forward_length");
	// HMMER fits a distribution to the scores, which takes two, and allocates 8
	// bytes a sequence, which wasm counts in 32 bits.
	const auto count = [](const std::optional<int32_t> &value, const char *name) {
		Require(value, name, ">= 2", [](int32_t x) { return x >= 2; });
		Require(value, name, "<= 100000000", [](int32_t x) { return x <= 100000000; });
	};
	count(options.msv_count, "msv_count");
	count(options.viterbi_count, "viterbi_count");
	count(options.forward_count, "forward_count");
	// p7_Tau() takes the score with 1 - forward_tail_mass below it.
	Require(options.forward_tail_mass, "forward_tail_mass",
	        "large enough that 1 - forward_tail_mass is below 1 in a double", [](double x) { return 1.0 - x < 1.0; });
	// The longest MAXL read_hmm and the searches take.
	static_assert(p7_MAXL_LIMIT == 20000000, "the range below, and the page, name the limit");
	Require(options.window_length, "window_length", "<= 20000000", [](int32_t x) { return x <= p7_MAXL_LIMIT; });
	Require(options.max_insert_length, "max_insert_length", ">= 5", [](int32_t x) { return x >= 5; });
	CheckSeed(options.seed);

	if (options.weighting_identity && options.weighting != Weighting::BLOSUM) {
		throw std::invalid_argument("weighting_identity is only for weighting blosum, as hmmbuild's --wid needs "
		                            "--wblosum");
	}
	if (options.cluster_identity && options.effective_weighting != EffectiveWeighting::CLUSTER) {
		throw std::invalid_argument("cluster_identity is only for effective_weighting cluster, as hmmbuild's --eid "
		                            "needs --eclust");
	}
	// effective_sequence_count is hmmbuild's --eset, another effective weighting.
	const bool entropy =
	    !options.effective_sequence_count &&
	    options.effective_weighting.value_or(EffectiveWeighting::ENTROPY) == EffectiveWeighting::ENTROPY;
	if (options.relative_entropy && !entropy) {
		throw std::invalid_argument("relative_entropy is only for effective_weighting entropy: hmmbuild ignores --ere "
		                            "otherwise");
	}
	if (options.entropy_sigma && !entropy) {
		throw std::invalid_argument("entropy_sigma is only for effective_weighting entropy: hmmbuild ignores --esigma "
		                            "otherwise");
	}
	if (options.effective_sequence_count && options.effective_weighting) {
		throw std::invalid_argument("effective_sequence_count and effective_weighting exclude each other, as "
		                            "hmmbuild's --eset and its other effective weightings do");
	}
	if (options.matrix && !options.single_matrix.value_or(false)) {
		throw std::invalid_argument("matrix is only for single_matrix: hmmbuild ignores --mx otherwise");
	}
}

void CheckModelName(const std::string &name) {
	if (name.empty()) {
		throw std::invalid_argument("name must not be empty");
	}
	if (name.find('\0') != std::string::npos) {
		throw std::invalid_argument("name contains a NUL byte, which HMMER takes as its end");
	}
	if (name.find_first_of(" \t\n\v\f\r") != std::string::npos) {
		throw std::invalid_argument("name '" + name +
		                            "' contains whitespace, which a HMMER file can't hold (HMMER reads a name's "
		                            "first word)");
	}
	if (name.front() == '#') {
		throw std::invalid_argument("name '" + name + "' starts with '#', which HMMER reads as a comment");
	}
}

struct ProfileBuilder::State {
	// Declared in the order they are made: each refers to those before it.
	std::unique_ptr<ESL_ALPHABET, AlphabetDestroyer> abc;
	std::unique_ptr<P7_BG, BackgroundDestroyer> bg;
	std::unique_ptr<P7_BUILDER, BuilderDestroyer> bld;
	bool single_matrix = false;
};

ProfileBuilder::ProfileBuilder(const BuildOptions &options) : state(std::make_unique<State>()) {
	CheckBuildOptions(options);
	TakeExceptionMessage(); // anything an earlier call on this thread left is not this builder's

	// As hmmbuild's usual_master() sets up each builder (src/hmmbuild.c).
	state->abc = NewAlphabet(AlphabetType(options.alphabet));
	state->bg = NewBackground(state->abc.get());
	state->bld.reset(p7_builder_Create(nullptr, state->abc.get()));
	if (!state->bld) {
		ThrowOutOfMemory();
	}
	ApplyCreateOptions(state->bld.get(), options);
	ApplyMasterOptions(state->bld.get(), options, state->bg.get());
	state->single_matrix = options.single_matrix.value_or(false);
}

ProfileBuilder::~ProfileBuilder() = default;
ProfileBuilder::ProfileBuilder(ProfileBuilder &&other) noexcept = default;
ProfileBuilder &ProfileBuilder::operator=(ProfileBuilder &&other) noexcept = default;

ProfileHmm ProfileBuilder::Build(const Alignment &alignment) {
	CheckModelName(alignment.name);
	TakeExceptionMessage(); // anything an earlier call on this thread left is not this build's
	P7_BUILDER *bld = state->bld.get();
	if (bld->wgt_strategy == p7_WGT_GSC) {
		// esl_msaweight_GSC() compares every two sequences, in an n x n matrix
		// (esl_dmatrix_Create()).
		const auto max_sequences = static_cast<size_t>(std::sqrt(static_cast<double>(MaxMatrixCells(sizeof(double)))));
		if (alignment.sequences.size() > max_sequences) {
			throw BuildError("has " + std::to_string(alignment.sequences.size()) +
			                 " sequences; weighting gsc takes at most " + std::to_string(max_sequences));
		}
	}
	const DigitalMsa msa = Digitize(alignment, state->abc.get());
	bld->errbuf[0] = '\0'; // p7_Builder() leaves it as it was where it fails without a message

	// As hmmbuild's serial_loop() builds each model (src/hmmbuild.c).
	P7_HMM *built = nullptr;
	std::unique_ptr<P7_HMM, ModelDestroyer> hmm;
	if (msa->nseq == 1 && state->single_matrix) {
		ESL_SQ *sequence = nullptr;
		const int fetched = esl_sq_FetchFromMSA(msa.get(), 0, &sequence);
		const std::unique_ptr<ESL_SQ, SequenceDestroyer> sq(sequence);
		CheckBuildStatus(fetched, "");
		// The sequence, without its gaps and '~', gives the model's match states
		// the matrix's rows for its residues. With no residue, hmmbuild aborts:
		// on a model of length 0, which HMMER reports here as eslEMEM, or on
		// calibration's forward underflow for '*' alone.
		const ESL_ALPHABET *abc = state->abc.get();
		const ESL_DSQ *dsq = sq->dsq + 1;
		if (std::none_of(dsq, dsq + sq->n, [abc](ESL_DSQ x) { return esl_abc_XIsResidue(abc, x); })) {
			throw BuildError("has no residues", 0);
		}
		const int status = p7_SingleBuilder(bld, sq.get(), state->bg.get(), &built, nullptr, nullptr, nullptr);
		hmm.reset(built);
		CheckBuildStatus(status, bld->errbuf);
		hmm->eff_nseq = 1;
		// p7_SingleBuilder() names the model after its sequence; every model here
		// takes its alignment's name.
		CheckBuildStatus(p7_hmm_SetName(hmm.get(), const_cast<char *>(alignment.name.c_str())), "");
	} else {
		const int status = p7_Builder(bld, msa.get(), state->bg.get(), &built, nullptr, nullptr, nullptr, nullptr);
		hmm.reset(built);
		CheckBuildStatus(status, bld->errbuf);
		if (bld->popen != -1 || bld->pextend != -1) {
			ApplyFixedGapParams(hmm.get(), bld->popen, bld->pextend);
		}
	}
	CheckStatistics(hmm.get());
	// hmmbuild writes the model with p7_hmmfile_WriteASCII(fp, -1, hmm): the newest format.
	return ToProfileHmm(hmm.get(), p7_HMMFILE_3f);
}

ProfileHmm BuildProfile(const Alignment &alignment, const BuildOptions &options) {
	return ProfileBuilder(options).Build(alignment);
}

} // namespace hmmer
} // namespace miint
