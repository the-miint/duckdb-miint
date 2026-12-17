#include "HmmerLongTarget.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

#include "HmmerInternal.hpp"
#include "HmmerSearch.hpp"

namespace miint {
namespace hmmer {

namespace {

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
		p7_oprofile_Destroy(om);
	}
};
struct ScoreDataDestroyer {
	void operator()(P7_SCOREDATA *data) const {
		p7_hmm_ScoreDataDestroy(data);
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
using ScoreData = std::unique_ptr<P7_SCOREDATA, ScoreDataDestroyer>;
using Pipeline = std::unique_ptr<P7_PIPELINE, PipelineDestroyer>;
using Hits = std::unique_ptr<P7_TOPHITS, HitsDestroyer>;

// The reverts Settle tries before it gives up. Every Rfam 15.1 model settles
// within two.
constexpr int MAX_SETTLE_ROUNDS = 10;

// What a cutoff is called, which of a model's flags says it has one, and the
// columns its pair comes from (HmmerSearch.cpp's).
struct CutoffName {
	const char *name;
	int flag;
	const char *columns;
};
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

// Throws what the LongTargetModels constructor says it throws.
void CheckModels(const std::vector<Model> &models, const LongTargetOptions &options) {
	for (const auto &model : models) {
		const P7_HMM &hmm = model.Hmm();
		if (hmm.abc->type != eslDNA && hmm.abc->type != eslRNA) {
			throw std::invalid_argument(std::string("Model '") + hmm.name + "' is " +
			                            esl_abc_DecodeType(hmm.abc->type) + ": nhmmer expects DNA or RNA");
		}
	}
	for (const auto &model : models) {
		const P7_HMM &first = models.front().Hmm();
		const P7_HMM &hmm = model.Hmm();
		if (hmm.abc->type != first.abc->type) {
			throw std::invalid_argument(std::string("Model '") + first.name + "' is " +
			                            esl_abc_DecodeType(first.abc->type) + " and model '" + hmm.name + "' is " +
			                            esl_abc_DecodeType(hmm.abc->type) + ": a search's models share one alphabet");
		}
	}
	if (options.cutoff != Cutoff::NONE) {
		const CutoffName cutoff = NameOf(options.cutoff);
		for (const auto &model : models) {
			const P7_HMM &hmm = model.Hmm();
			if (!(hmm.flags & cutoff.flag)) {
				throw std::invalid_argument(std::string("Model '") + hmm.name + "' has no " + cutoff.name +
				                            " cutoff: its " + cutoff.columns + "_sequence and " + cutoff.columns +
				                            "_domain are NULL");
			}
		}
	}
}

// Puts <om>'s Forward emissions into the state nhmmer's long-target pipeline
// leaves them in. To define a domain, the pipeline rescales them to the domain's
// composition and then reverts them (p7_domaindef.c, reparameterize_model()),
// recomputing them from the emission probabilities it took from <om> at the
// start of its call (p7_oprofile_GetFwdEmissionArray()). The round trip isn't
// exact: it moves a few emissions by an ULP or two, once, and then leaves them.
// So nhmmer --cpu 0 searches a model's windows before its first domain
// definition with one profile and the rest with the other, and which windows
// come first depends on the order in which it searches them. Every window here
// is searched with the settled profile, so that a hit depends on its block
// alone, whichever searcher searches it and whatever it searched before. The
// parity oracle settles its profiles the same way (ext/hmmer/miint/README.md,
// "oracle_nhmmer").
//
// Reverts, as the pipeline reverts (<bg> holds the background a searcher's
// holds), until a revert changes nothing.
void Settle(P7_OPROFILE *om, P7_BG *bg) {
	const size_t cells = static_cast<size_t>(om->abc->Kp) * static_cast<size_t>(om->M + 1);
	// Zeroed, as the pipeline zeroes its copy: the call leaves some cells unset.
	std::vector<float> emissions(cells, 0.0f);
	std::vector<float> next(cells);
	std::vector<float> scores(static_cast<size_t>(om->abc->Kp) * 4);
	p7_oprofile_GetFwdEmissionArray(om, bg, emissions.data());
	for (int round = 1;; round++) {
		p7_oprofile_UpdateFwdEmissionScores(om, bg, emissions.data(), scores.data());
		std::fill(next.begin(), next.end(), 0.0f);
		p7_oprofile_GetFwdEmissionArray(om, bg, next.data());
		if (std::memcmp(next.data(), emissions.data(), cells * sizeof(float)) == 0) {
			return;
		}
		if (round == MAX_SETTLE_ROUNDS) {
			throw std::runtime_error(std::string("HMMER's profile of model '") + om->name + "' doesn't settle in " +
			                         std::to_string(MAX_SETTLE_ROUNDS) +
			                         " reverts: its search would depend on the order of its blocks");
		}
		std::swap(emissions, next);
	}
}

// Sets <pli>'s fields as nhmmer sets them from its options (nhmmer.c's option
// table and serial_master(), and p7_pipeline_Create()). <pli> holds
// p7_pipeline_Create()'s defaults without options, which are hmmsearch's where
// nhmmer's differ.
void Configure(P7_PIPELINE *pli, const LongTargetOptions &options) {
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
	// nhmmer's own F1, set after the pipeline is created whenever --F1 isn't
	// given (nhmmer.c:1021-1027): so under --max too, over the 0.3
	// p7_pipeline_Create() gives long targets. Each threshold is in (0, 1]
	// (CheckLongTargetOptions), so HMMER's ESL_MIN(1.0, x) would change none.
	pli->F1 = options.msv_threshold.value_or(0.02);
	pli->F2 = options.viterbi_threshold.value_or(3e-3); // --F2
	pli->F3 = options.forward_threshold.value_or(3e-5); // --F3
	pli->B1 = 110;                                      // --B1
	if (options.max_sensitivity.value_or(false)) {
		pli->do_max = TRUE;
		pli->do_biasfilter = FALSE;
		pli->F2 = pli->F3 = 1.0;
	}
	if (!options.null2.value_or(true)) {
		pli->do_null2 = FALSE;
	}
	if (!options.bias_filter.value_or(true)) {
		pli->do_biasfilter = FALSE;
	}
	// The domain definition shares this generator, and reseeds it with this
	// seed before each window's stochastic traceback.
	if (options.seed) {
		esl_randomness_Init(pli->r, static_cast<uint32_t>(*options.seed));
	}
	pli->block_length = static_cast<int>(options.block_length);
	switch (options.strand) {
	case Strand::BOTH:
		pli->strands = p7_STRAND_BOTH;
		break;
	case Strand::PLUS:
		pli->strands = p7_STRAND_TOPONLY;
		break;
	case Strand::MINUS:
		pli->strands = p7_STRAND_BOTTOMONLY;
		break;
	}
}

Pipeline CreatePipeline(const LongTargetOptions &options) {
	Pipeline pipeline(p7_pipeline_Create(nullptr, 100, 100, TRUE, p7_SEARCH_SEQS));
	if (!pipeline) {
		ThrowOutOfMemory();
	}
	Configure(pipeline.get(), options);
	return pipeline;
}

// A character of a sequence, as a message shows it (HmmerSearch.cpp's).
std::string Character(unsigned char c) {
	if (c >= ' ' && c <= '~') {
		return std::string("'") + static_cast<char>(c) + "'";
	}
	char text[16];
	std::snprintf(text, sizeof(text), "byte 0x%02X", c);
	return text;
}

// Digitizes <residues>, the target's residues from position <first> + 1 on,
// into <dsq>, by Searcher's rule (HmmerSearch.hpp, SequenceError).
void Digitize(std::string_view residues, int64_t first, const ESL_ALPHABET *abc, std::vector<ESL_DSQ> &dsq) {
	dsq.resize(residues.size());
	for (size_t i = 0; i < residues.size(); i++) {
		const auto c = static_cast<unsigned char>(residues[i]);
		const ESL_DSQ x = c < 128 && c != '-' ? abc->inmap[c] : eslDSQ_ILLEGAL;
		if (!esl_abc_XIsValid(abc, x)) {
			throw SequenceError("has " + Character(c) + " at position " +
			                    std::to_string(first + static_cast<int64_t>(i) + 1) + ", not a residue of alphabet " +
			                    esl_abc_DecodeType(abc->type));
		}
		dsq[i] = x;
	}
}

// <hit>, one of HMMER's long-target hits, as a row: with the values
// oracle_nhmmer prints (ext/hmmer/miint/oracle_nhmmer.c, print_hits()), each
// interval's stop one past HMMER's, and those that depend on N left for Finish.
LongTargetHit RowOf(const P7_HIT &hit, size_t model, uint64_t sequence, size_t block) {
	const P7_DOMAIN &dom = hit.dcl[0]; // nhmmer's hits have one domain each
	LongTargetHit row {};
	row.model = model;
	row.sequence = sequence;
	row.block = block;
	row.bit_score = hit.score;
	row.bias = dom.dombias * eslCONST_LOG2R; // nats to bits, as --tblout
	row.log_pvalue = hit.lnP;
	row.pvalue = std::exp(hit.lnP);
	row.mean_posterior = dom.oasc / (1.0 + std::fabs(static_cast<float>(dom.jenv - dom.ienv)));
	row.hmm_start = dom.ad->hmmfrom;
	row.hmm_stop = static_cast<int64_t>(dom.ad->hmmto) + 1;
	row.position = std::min(dom.iali, dom.jali);
	row.stop_position = std::max(dom.iali, dom.jali) + 1;
	row.envelope_position = std::min(dom.ienv, dom.jenv);
	row.envelope_stop_position = std::max(dom.ienv, dom.jenv) + 1;
	row.strand = dom.iali < dom.jali ? '+' : '-'; // as --tblout decides
	return row;
}

// Appends to <th> a hit holding what nhmmer's finishing calls read of <row>:
// its target, its alignment's ends in HMMER's order (descending on the reverse
// strand) and on the model, its score and its P-value.
void AppendHit(P7_TOPHITS *th, const LongTargetHit &row) {
	P7_HIT *hit = nullptr;
	if (p7_tophits_CreateNextHit(th, &hit) != eslOK) {
		ThrowOutOfMemory();
	}
	// What p7_tophits_Destroy() frees is set as soon as it is allocated.
	hit->ndom = 1;
	hit->best_domain = 0;
	hit->dcl = static_cast<P7_DOMAIN *>(std::calloc(1, sizeof(P7_DOMAIN)));
	if (!hit->dcl) {
		ThrowOutOfMemory();
	}
	P7_DOMAIN &dom = hit->dcl[0];
	dom.ad = static_cast<P7_ALIDISPLAY *>(std::calloc(1, sizeof(P7_ALIDISPLAY)));
	if (!dom.ad) {
		ThrowOutOfMemory();
	}
	hit->seqidx = static_cast<int64_t>(row.sequence);
	hit->score = dom.bitscore = static_cast<float>(row.bit_score);
	hit->lnP = dom.lnP = row.log_pvalue;
	const bool forward = row.strand == '+';
	dom.iali = forward ? row.position : row.stop_position - 1;
	dom.jali = forward ? row.stop_position - 1 : row.position;
	dom.ad->hmmfrom = static_cast<int>(row.hmm_start);
	dom.ad->hmmto = static_cast<int>(row.hmm_stop - 1);
}

} // namespace

void CheckLongTargetOptions(const LongTargetOptions &options) {
	// nhmmer's options are hmmsearch's but --domZ, with the same ranges and
	// exclusions, so hmmsearch's search checks them, in its words.
	SearchOptions search;
	search.z = options.z;
	search.seed = options.seed;
	search.max_evalue = options.max_evalue;
	search.min_bit_score = options.min_bit_score;
	search.include_max_evalue = options.include_max_evalue;
	search.include_min_bit_score = options.include_min_bit_score;
	search.cutoff = options.cutoff;
	search.max_sensitivity = options.max_sensitivity;
	search.msv_threshold = options.msv_threshold;
	search.viterbi_threshold = options.viterbi_threshold;
	search.forward_threshold = options.forward_threshold;
	search.bias_filter = options.bias_filter;
	search.null2 = options.null2;
	CheckSearchOptions(search);
}

void CheckTargetLength(uint64_t length) {
	// HMMER keeps a hit's positions in an int (p7_tophits_RemoveDuplicates()).
	constexpr auto MAX_LENGTH = static_cast<uint64_t>(std::numeric_limits<int>::max());
	if (length == 0) {
		throw SequenceError("is empty");
	}
	if (length > MAX_LENGTH) {
		throw SequenceError("has " + std::to_string(length) + " residues; nhmmer's search takes at most " +
		                    std::to_string(MAX_LENGTH));
	}
}

struct LongTargetModels::Parts {
	// The models' alphabet, which every profile borrows: declared first,
	// destroyed last.
	std::unique_ptr<ESL_ALPHABET, AlphabetDestroyer> abc;
	// Each model's optimized profile, configured as nhmmer configures it and
	// settled (Settle), with the model's name, accession and MAXL. Each
	// LongTargetSearcher copies them: the search rescales a profile's emissions.
	std::vector<OptimizedProfile> profiles;
	// Each model's score data, complete: the search only reads it, so every
	// searcher shares it.
	std::vector<ScoreData> score_data;
	LongTargetOptions options;
	int64_t longest = 0; // the longest MAXL
};

LongTargetModels::LongTargetModels(std::vector<Model> models, const LongTargetOptions &options)
    : parts(std::make_unique<Parts>()) {
	CheckModels(models, options);
	if (options.block_length <= 0) {
		throw std::invalid_argument("block_length must be > 0 (got " + std::to_string(options.block_length) + ")");
	}
	parts->options = options;
	// Anything an earlier call on this thread left must not be taken as this
	// setup's.
	TakeExceptionMessage();
	if (models.empty()) {
		return;
	}
	// CheckModels has refused mixed alphabets.
	parts->abc.reset(esl_alphabet_Create(models.front().Hmm().abc->type));
	if (!parts->abc) {
		ThrowOutOfMemory();
	}
	std::unique_ptr<P7_BG, BackgroundDestroyer> bg(p7_bg_Create(parts->abc.get()));
	if (!bg) {
		ThrowOutOfMemory();
	}
	for (auto &each : models) {
		// Freed once set up: the search needs only its profile.
		Model model = std::move(each);
		P7_HMM &hmm = model.Hmm();
		// As nhmmer gives a model without a MAXL one (nhmmer.c:941). BuildModel
		// leaves -1 for no MAXL, and any other value is in range. The only
		// failure in reach is memory's: eslERANGE needs a MAXL above the bound
		// the computation starts from.
		if (hmm.max_length == -1 && p7_Builder_MaxLength(&hmm, p7_DEFAULT_WINDOW_BETA) != eslOK) {
			ThrowOutOfMemory();
		}
		// As nhmmer sets up each query (nhmmer.c:983-1012): a profile for local
		// multihit alignment, its optimized form, and its score data, completed
		// here from the profile before Settle, as the pipeline completes it at
		// its first window (p7_hmm_ScoreDataComputeRest()), before any domain
		// definition.
		std::unique_ptr<P7_PROFILE, ProfileDestroyer> gm(p7_profile_Create(hmm.M, parts->abc.get()));
		OptimizedProfile om(p7_oprofile_Create(hmm.M, parts->abc.get()));
		if (!gm || !om) {
			ThrowOutOfMemory();
		}
		if (p7_ProfileConfig(&hmm, bg.get(), gm.get(), 100, p7_LOCAL) != eslOK ||
		    p7_oprofile_Convert(gm.get(), om.get()) != eslOK) {
			ThrowOutOfMemory();
		}
		ScoreData data(p7_hmm_ScoreDataCreate(om.get(), nullptr));
		if (!data || p7_hmm_ScoreDataComputeRest(om.get(), data.get()) != eslOK) {
			ThrowOutOfMemory();
		}
		// Without null2, the pipeline never rescales a profile, so nhmmer searches
		// every window with the profile as built.
		if (options.null2.value_or(true)) {
			Settle(om.get(), bg.get());
		}
		parts->longest = std::max<int64_t>(parts->longest, om->max_length);
		parts->profiles.push_back(std::move(om));
		parts->score_data.push_back(std::move(data));
	}
}

LongTargetModels::LongTargetModels(LongTargetModels &&other) noexcept = default;
LongTargetModels &LongTargetModels::operator=(LongTargetModels &&other) noexcept = default;
LongTargetModels::~LongTargetModels() = default;

size_t LongTargetModels::Size() const {
	return parts->profiles.size();
}

const char *LongTargetModels::Name(size_t model) const {
	return parts->profiles.at(model)->name;
}

const char *LongTargetModels::Accession(size_t model) const {
	return parts->profiles.at(model)->acc;
}

int64_t LongTargetModels::MaxLength(size_t model) const {
	return parts->profiles.at(model)->max_length;
}

size_t LongTargetModels::Blocks(int64_t length) const {
	if (length <= 0) {
		return 0;
	}
	const int64_t block_length = parts->options.block_length;
	return static_cast<size_t>((length + block_length - 1) / block_length);
}

void LongTargetModels::Finish(uint64_t residues, std::vector<LongTargetHit> &hits) const {
	const LongTargetOptions &options = parts->options;
	// N, as nhmmer sets it (nhmmer.c:1100-1117): -Z's megabases as whole
	// residues, doubled for both strands, or the residues searched, each once
	// per strand. nhmmer holds -Z's in a 64-bit integer, undefined past 9.2e18
	// residues; as a whole double it is the same number wherever that is
	// defined, and HMMER takes N as a double.
	const double strands = options.strand == Strand::BOTH ? 2 : 1;
	const double n = options.z ? std::trunc(1000000 * *options.z) * strands
	                           : static_cast<double>(static_cast<int64_t>(residues) * static_cast<int64_t>(strands));

	// Each model's hits in nhmmer --cpu 0's order: target by target, block by
	// block, and within a block as Search appended them. Where hits tie, the
	// order decides which RemoveDuplicates keeps.
	std::vector<size_t> order(hits.size());
	std::iota(order.begin(), order.end(), size_t {0});
	std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
		const LongTargetHit &x = hits[a];
		const LongTargetHit &y = hits[b];
		return std::tie(x.model, x.sequence, x.block) < std::tie(y.model, y.sequence, y.block);
	});

	TakeExceptionMessage();
	const Pipeline pipeline = CreatePipeline(options);
	std::vector<bool> kept(hits.size(), false);
	for (size_t first = 0; first < order.size();) {
		const size_t model = hits[order[first]].model;
		size_t last = first;
		while (last < order.size() && hits[order[last]].model == model) {
			last++;
		}
		// As nhmmer finishes a model's search (nhmmer.c:1119-1145), on a hit
		// list holding what those calls read.
		Hits th(p7_tophits_Create());
		if (!th) {
			ThrowOutOfMemory();
		}
		for (size_t i = first; i < last; i++) {
			AppendHit(th.get(), hits[order[i]]);
		}
		// Under a cutoff, the pipeline flags each hit by its model's cutoff as it
		// finds it (p7_Pipeline_LongTarget()), and RemoveDuplicates clears a
		// duplicate's flags; Threshold then flags nothing.
		if (pipeline->use_bit_cutoffs) {
			if (p7_pli_NewModelThresholds(pipeline.get(), parts->profiles[model].get()) != eslOK) {
				throw std::runtime_error(std::string("HMMER refused model '") + Name(model) + "': " +
				                         pipeline->errbuf); // a cutoff the model lacks: the constructor refused it
			}
			for (int h = 0; h < th->N; h++) {
				P7_HIT &hit = th->unsrt[h];
				if (p7_pli_TargetReportable(pipeline.get(), hit.score, hit.lnP)) {
					hit.flags |= p7_IS_REPORTED;
					if (p7_pli_TargetIncludable(pipeline.get(), hit.score, hit.lnP)) {
						hit.flags |= p7_IS_INCLUDED;
					}
				}
			}
		}
		p7_tophits_ComputeNhmmerEvalues(th.get(), n, static_cast<int>(MaxLength(model)));
		p7_tophits_SortBySeqidxAndAlipos(th.get());
		p7_tophits_RemoveDuplicates(th.get(), pipeline->use_bit_cutoffs);
		p7_tophits_Threshold(th.get(), pipeline.get());
		for (size_t i = first; i < last; i++) {
			const P7_HIT &hit = th->unsrt[i - first];
			if (!(hit.flags & p7_IS_REPORTED)) {
				continue;
			}
			LongTargetHit &row = hits[order[i]];
			row.evalue = std::exp(hit.lnP);
			row.included = (hit.flags & p7_IS_INCLUDED) != 0;
			kept[order[i]] = true;
		}
		first = last;
	}

	size_t out = 0;
	for (size_t i = 0; i < hits.size(); i++) {
		if (kept[i]) {
			hits[out++] = hits[i];
		}
	}
	hits.resize(out);
}

struct LongTargetSearcher::Parts {
	const LongTargetModels *models;
	// Copies of the models' profiles, which the search rescales and reverts
	// while it defines a domain.
	std::vector<OptimizedProfile> profiles;
	std::unique_ptr<P7_BG, BackgroundDestroyer> bg;
	Pipeline pipeline;
	Hits hits;
	// A model's window of the block, and its reverse complement.
	std::unique_ptr<ESL_SQ, SequenceDestroyer> window;
	std::unique_ptr<ESL_SQ, SequenceDestroyer> reverse;
	// The block's residues, digitized, after as many before them as the longest
	// MAXL asks for.
	std::vector<ESL_DSQ> block;
};

LongTargetSearcher::LongTargetSearcher(const LongTargetModels &models) : parts(std::make_unique<Parts>()) {
	parts->models = &models;
	const LongTargetModels::Parts &shared = *models.parts;
	if (shared.profiles.empty()) {
		return;
	}
	TakeExceptionMessage();
	for (const auto &om : shared.profiles) {
		OptimizedProfile copy(p7_oprofile_Copy(om.get()));
		if (!copy) {
			ThrowOutOfMemory();
		}
		parts->profiles.push_back(std::move(copy));
	}
	parts->bg.reset(p7_bg_Create(shared.abc.get()));
	parts->hits.reset(p7_tophits_Create());
	parts->window.reset(esl_sq_CreateDigital(shared.abc.get()));
	parts->reverse.reset(esl_sq_CreateDigital(shared.abc.get()));
	if (!parts->bg || !parts->hits || !parts->window || !parts->reverse) {
		ThrowOutOfMemory();
	}
	parts->pipeline = CreatePipeline(shared.options);
}

LongTargetSearcher::LongTargetSearcher(LongTargetSearcher &&other) noexcept = default;
LongTargetSearcher &LongTargetSearcher::operator=(LongTargetSearcher &&other) noexcept = default;
LongTargetSearcher::~LongTargetSearcher() = default;

void LongTargetSearcher::Search(std::string_view sequence, uint64_t index, size_t block,
                                std::vector<LongTargetHit> &hits, const std::function<void()> &check) {
	if (check) {
		check();
	}
	const LongTargetModels &models = *parts->models;
	const LongTargetModels::Parts &shared = *models.parts;
	if (shared.profiles.empty()) {
		return;
	}
	CheckTargetLength(sequence.size());
	const auto length = static_cast<int64_t>(sequence.size());
	if (block >= models.Blocks(length)) {
		throw std::out_of_range("block " + std::to_string(block) + " of a target of " + std::to_string(length) +
		                        " residues, which has " + std::to_string(models.Blocks(length)));
	}
	// Anything an earlier call on this thread left must not be taken as this
	// search's.
	TakeExceptionMessage();

	// The block's new residues are [begin, end) of <sequence>. Each model's
	// window holds them after its MAXL of residues before them, or all there are,
	// as esl_sqio_ReadWindow() keeps them for nhmmer's serial search.
	const int64_t begin = static_cast<int64_t>(block) * shared.options.block_length;
	const int64_t end = std::min(length, begin + shared.options.block_length);
	const int64_t context = std::min(shared.longest, begin);
	Digitize(sequence.substr(static_cast<size_t>(begin - context), static_cast<size_t>(end - begin + context)),
	         begin - context, shared.abc.get(), parts->block);

	P7_PIPELINE *pli = parts->pipeline.get();
	P7_BG *bg = parts->bg.get();
	P7_TOPHITS *th = parts->hits.get();
	ESL_SQ *window = parts->window.get();
	ESL_SQ *reverse = parts->reverse.get();
	// As nhmmer's serial_loop() searches a window on the strands asked for
	// (src/nhmmer.c), each strand's hits converted before the next call.
	const auto run = [&](size_t model, P7_OPROFILE *om, const ESL_SQ *sq, int complementarity) {
		p7_tophits_Reuse(th);
		p7_pipeline_Reuse(pli);
		const int status =
		    p7_Pipeline_LongTarget(pli, om, shared.score_data[model].get(), bg, th, static_cast<int64_t>(index), sq,
		                           complementarity, nullptr, nullptr, nullptr);
		if (status == eslEMEM) {
			ThrowOutOfMemory();
		}
		if (status != eslOK) {
			const std::string message = TakeExceptionMessage();
			throw std::runtime_error("HMMER's search failed: " +
			                         (message.empty() ? std::string(pli->errbuf) : message));
		}
		for (int h = 0; h < th->N; h++) {
			hits.push_back(RowOf(th->unsrt[h], model, index, block));
		}
	};
	for (size_t m = 0; m < parts->profiles.size(); m++) {
		P7_OPROFILE *om = parts->profiles[m].get();
		const int64_t before = std::min<int64_t>(om->max_length, begin);
		const int64_t n = end - begin + before;
		if (esl_sq_GrowTo(window, n) != eslOK) {
			ThrowOutOfMemory();
		}
		window->dsq[0] = eslDSQ_SENTINEL;
		std::memcpy(window->dsq + 1, parts->block.data() + (context - before), static_cast<size_t>(n));
		window->dsq[n + 1] = eslDSQ_SENTINEL;
		window->n = n;
		window->start = begin - before + 1;
		window->end = end;
		window->C = before;
		window->W = end - begin;
		window->L = -1; // as esl_sqio_ReadWindow() leaves it until the target's end

		// p7_pli_NewModel() sets the bias filter's composition and the model's
		// cutoffs, as nhmmer sets them before it searches a model.
		if (p7_pli_NewModel(pli, om, bg) != eslOK) {
			throw std::runtime_error(std::string("HMMER refused model '") + om->name + "': " + pli->errbuf);
		}
		if (shared.options.strand != Strand::MINUS) {
			run(m, om, window, p7_NOCOMPLEMENT);
		}
		if (shared.options.strand != Strand::PLUS) {
			if (esl_sq_Copy(window, reverse) != eslOK) {
				ThrowOutOfMemory();
			}
			if (esl_sq_ReverseComplement(reverse) != eslOK) {
				throw std::runtime_error("Easel can't reverse complement a window of alphabet " +
				                         std::string(esl_abc_DecodeType(shared.abc->type)));
			}
			run(m, om, reverse, p7_COMPLEMENT);
		}
	}
}

} // namespace hmmer
} // namespace miint
