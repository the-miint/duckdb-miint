#include "HmmerSearch.hpp"

#include <cmath>
#include <cstdio>
#include <utility>

#include "HmmerInternal.hpp"

namespace miint {
namespace hmmer {

namespace {

// The longest target HMMER's search pipeline takes (p7_Pipeline() refuses a
// longer one).
constexpr int64_t MAX_SEQUENCE_LENGTH = 100000;

void RequirePositive(const std::optional<double> &value, const char *name) {
	if (value && !(*value > 0)) {
		throw std::invalid_argument(std::string(name) + " must be > 0 (got " + Number(*value) + ")");
	}
}

void RequireProbability(const std::optional<double> &value, const char *name) {
	if (value && !(*value > 0 && *value <= 1)) {
		throw std::invalid_argument(std::string(name) + " must be in (0, 1] (got " + Number(*value) + ")");
	}
}

// Sets <pli>'s fields as p7_pipeline_Create() sets them from hmmsearch's
// options (src/p7_pipeline.c). <pli> holds p7_pipeline_Create()'s defaults,
// which are hmmsearch's.
void Configure(P7_PIPELINE *pli, const SearchOptions &options) {
	ConfigurePipeline(pli, options);
	// Without z, a Searcher raises Z to its own count of the sequences it has
	// searched, a lower bound on the final Z, as hmmsearch's worker threads
	// count theirs; SearchModels::Threshold sets the final Z.
	pli->Z = options.z.value_or(1.0);
	pli->Z_setby = p7_ZSETBY_OPTION;
	if (options.domain_z) {
		pli->domZ = *options.domain_z;
		pli->domZ_setby = p7_ZSETBY_OPTION;
	}
	// Each in (0, 1], so HMMER's ESL_MIN(1.0, x) would change none.
	if (options.msv_threshold) {
		pli->F1 = *options.msv_threshold;
	}
	if (options.viterbi_threshold) {
		pli->F2 = *options.viterbi_threshold;
	}
	if (options.forward_threshold) {
		pli->F3 = *options.forward_threshold;
	}
	if (options.max_sensitivity.value_or(false)) {
		pli->do_max = TRUE;
		pli->do_biasfilter = FALSE;
		pli->F1 = pli->F2 = pli->F3 = 1.0;
	}
}

// Puts <sequence> into <sq>, digitized in <abc> (DigitizeResidue).
void Digitize(std::string_view sequence, const ESL_ALPHABET *abc, ESL_SQ *sq) {
	CheckLength(sequence.size(), static_cast<uint64_t>(MAX_SEQUENCE_LENGTH), "HMMER's search");
	const auto n = static_cast<int64_t>(sequence.size());
	if (esl_sq_GrowTo(sq, n) != eslOK) {
		ThrowOutOfMemory();
	}
	sq->dsq[0] = eslDSQ_SENTINEL;
	for (int64_t i = 0; i < n; i++) {
		sq->dsq[i + 1] = DigitizeResidue(abc, static_cast<unsigned char>(sequence[i]), i + 1);
	}
	sq->dsq[n + 1] = eslDSQ_SENTINEL;
	sq->n = n;
}

// Appends a row for each domain of <hit>, a hit of model <model> on the
// caller's sequence <sequence>, with the values that don't depend on Z or domZ;
// SearchModels::Threshold sets the rest. A duplicate of another domain's
// alignment (HMMER's bug h74) is left out, as p7_tophits_Threshold() leaves it
// out of HMMER's reports, and the count and numbering are of the rest.
void AppendRows(const P7_HIT &hit, size_t model, uint64_t sequence, std::vector<DomainHit> &hits) {
	std::vector<int> domains;
	for (int d = 0; d < hit.ndom; d++) {
		if (!p7_hit_IsDuplicateDomain(&hit, d)) {
			domains.push_back(d);
		}
	}
	for (size_t i = 0; i < domains.size(); i++) {
		const P7_DOMAIN &dom = hit.dcl[domains[i]];
		DomainHit row {};
		row.model = model;
		row.sequence = sequence;
		// The values as hmmsearch's --tblout and --domtblout compute them
		// (p7_tophits_TabularTargets(), _TabularDomains()), with each interval's
		// stop one past HMMER's.
		row.sequence_bit_score = hit.score;
		row.sequence_bias = hit.pre_score - hit.score;
		row.sequence_log_pvalue = hit.lnP;
		row.sequence_pvalue = std::exp(hit.lnP);
		row.domain_count = static_cast<int32_t>(domains.size());
		row.domain_index = static_cast<int32_t>(i + 1);
		row.domain_bit_score = dom.bitscore;
		row.domain_bias = dom.dombias * eslCONST_LOG2R; // nats to bits
		row.domain_log_pvalue = dom.lnP;
		row.domain_pvalue = std::exp(dom.lnP);
		row.domain_mean_posterior = dom.oasc / (1.0 + std::fabs(static_cast<float>(dom.jenv - dom.ienv)));
		row.hmm_start = dom.ad->hmmfrom;
		row.hmm_stop = static_cast<int64_t>(dom.ad->hmmto) + 1;
		row.position = dom.ad->sqfrom;
		row.stop_position = dom.ad->sqto + 1;
		row.envelope_position = dom.ienv;
		row.envelope_stop_position = dom.jenv + 1;
		hits.push_back(row);
	}
}

// Throws what the SearchModels constructor says it throws.
void CheckModels(const std::vector<Model> &models, const SearchOptions &options) {
	CheckOneAlphabet(models);
	CheckCutoff(models, options.cutoff);
}

} // namespace

void CheckSearchOptions(const SearchOptions &options) {
	CheckSearchOptions(options, "it turns every filter off");
}

void CheckSearchOptions(const SearchOptions &options, const char *max_sensitivity_reason) {
	RequirePositive(options.z, "z");
	RequirePositive(options.domain_z, "domain_z");
	if (options.seed && *options.seed <= 0) {
		throw std::invalid_argument("seed must be > 0 (got " + std::to_string(*options.seed) +
		                            "): HMMER takes 0 to mean an arbitrary seed, so results would vary between runs");
	}
	RequirePositive(options.max_evalue, "max_evalue");
	RequirePositive(options.include_max_evalue, "include_max_evalue");
	RequireProbability(options.msv_threshold, "msv_threshold");
	RequireProbability(options.viterbi_threshold, "viterbi_threshold");
	RequireProbability(options.forward_threshold, "forward_threshold");

	if (options.max_evalue && options.min_bit_score) {
		throw std::invalid_argument("max_evalue and min_bit_score exclude each other, as HMMER's -E and -T do");
	}
	if (options.include_max_evalue && options.include_min_bit_score) {
		throw std::invalid_argument(
		    "include_max_evalue and include_min_bit_score exclude each other, as HMMER's --incE and --incT do");
	}
	if (options.cutoff != Cutoff::NONE) {
		const std::pair<const char *, bool> thresholds[] = {
		    {"max_evalue", options.max_evalue.has_value()},
		    {"min_bit_score", options.min_bit_score.has_value()},
		    {"include_max_evalue", options.include_max_evalue.has_value()},
		    {"include_min_bit_score", options.include_min_bit_score.has_value()},
		};
		for (const auto &threshold : thresholds) {
			if (threshold.second) {
				throw std::invalid_argument(std::string("cutoff excludes ") + threshold.first +
				                            ": the model's cutoffs take the place of the reporting and inclusion "
				                            "thresholds");
			}
		}
	}
	if (options.max_sensitivity.value_or(false)) {
		const std::pair<const char *, bool> filters[] = {
		    {"msv_threshold", options.msv_threshold.has_value()},
		    {"viterbi_threshold", options.viterbi_threshold.has_value()},
		    {"forward_threshold", options.forward_threshold.has_value()},
		    {"bias_filter", options.bias_filter.has_value()},
		};
		for (const auto &filter : filters) {
			if (filter.second) {
				throw std::invalid_argument(std::string("max_sensitivity excludes ") + filter.first + ": " +
				                            max_sensitivity_reason);
			}
		}
	}
}

struct SearchModels::Parts {
	// The models' alphabet, which every profile borrows: declared first,
	// destroyed last.
	std::unique_ptr<ESL_ALPHABET, AlphabetDestroyer> abc;
	// Each model's optimized profile, configured as hmmsearch configures it,
	// with the model's name and accession. A Searcher clones them: a clone
	// shares the scores and has its own length settings.
	std::vector<OptimizedProfile> profiles;
	SearchOptions options;
};

SearchModels::SearchModels(std::vector<Model> models, const SearchOptions &options, const ForEach &for_each)
    : parts(std::make_unique<Parts>()) {
	CheckModels(models, options);

	// As hmmsearch sets up each model (src/hmmsearch.c): a profile configured
	// for local multihit alignment, at a length the search resets for each
	// sequence, converted to its optimized form.
	TakeExceptionMessage();
	if (!models.empty()) {
		// CheckModels has refused mixed alphabets.
		parts->abc = NewAlphabet(models.front().Hmm().abc->type);
		const auto bg = NewBackground(parts->abc.get());
		// Each range writes only its own models' places; every range only reads
		// the background.
		parts->profiles.resize(models.size());
		RunRanges(for_each, models.size(), [&](size_t begin, size_t end) {
			for (size_t m = begin; m < end; m++) {
				// Freed once converted: the search needs only its profile.
				const Model converted = std::move(models[m]);
				parts->profiles[m] = NewProfile(converted.Hmm(), parts->abc.get(), bg.get());
			}
		});
	}
	parts->options = options;
}
SearchModels::SearchModels(SearchModels &&other) noexcept = default;
SearchModels &SearchModels::operator=(SearchModels &&other) noexcept = default;
SearchModels::~SearchModels() = default;

size_t SearchModels::Size() const {
	return parts->profiles.size();
}
const char *SearchModels::Name(size_t model) const {
	return parts->profiles.at(model)->name;
}
const char *SearchModels::Accession(size_t model) const {
	return parts->profiles.at(model)->acc;
}

struct Searcher::Parts {
	std::vector<OptimizedProfile> profiles; // clones of the models'
	const ESL_ALPHABET *abc = nullptr;      // the models'
	std::unique_ptr<P7_BG, BackgroundDestroyer> bg;
	Pipeline pipeline;
	std::unique_ptr<P7_TOPHITS, HitsDestroyer> hits;
	std::unique_ptr<ESL_SQ, SequenceDestroyer> sequence;
	bool z_given = false;
	uint64_t searched = 0; // the sequences this Searcher has searched
};

Searcher::Searcher(const SearchModels &models) : parts(std::make_unique<Parts>()) {
	const SearchModels::Parts &shared = *models.parts;
	if (shared.profiles.empty()) {
		return;
	}
	parts->z_given = shared.options.z.has_value();
	TakeExceptionMessage();
	for (const auto &om : shared.profiles) {
		OptimizedProfile clone(p7_oprofile_Clone(om.get()));
		if (!clone) {
			ThrowOutOfMemory();
		}
		parts->profiles.push_back(std::move(clone));
	}
	parts->abc = shared.abc.get();
	parts->bg = NewBackground(parts->abc);
	parts->pipeline = NewPipeline(false);
	parts->hits.reset(p7_tophits_Create());
	parts->sequence.reset(esl_sq_CreateDigital(parts->abc));
	if (!parts->hits || !parts->sequence) {
		ThrowOutOfMemory();
	}
	Configure(parts->pipeline.get(), shared.options);
}
Searcher::Searcher(Searcher &&other) noexcept = default;
Searcher &Searcher::operator=(Searcher &&other) noexcept = default;
Searcher::~Searcher() = default;

void SearchModels::Threshold(uint64_t sequences_searched, std::vector<DomainHit> &hits) const {
	// A pipeline with the search's settings, for HMMER's own reporting and
	// inclusion tests.
	const Pipeline pipeline = NewPipeline(false);
	P7_PIPELINE *pli = pipeline.get();
	Configure(pli, parts->options);
	pli->Z = parts->options.z.value_or(static_cast<double>(sequences_searched));

	std::vector<std::vector<size_t>> rows_of(parts->profiles.size());
	for (size_t i = 0; i < hits.size(); i++) {
		rows_of.at(hits[i].model).push_back(i);
	}
	std::vector<bool> kept(hits.size(), false);
	for (size_t m = 0; m < rows_of.size(); m++) {
		// The model's cutoffs, as p7_pli_NewModel() sets them for the search.
		if (pli->use_bit_cutoffs && p7_pli_NewModelThresholds(pli, parts->profiles[m].get()) != eslOK) {
			ThrowModelRefused(Name(m), *pli);
		}
		// The sequences the model reports, each with its flags; every hit has
		// exactly one row whose domain_index is 1.
		uint64_t reported = 0;
		for (const size_t i : rows_of[m]) {
			DomainHit &row = hits[i];
			const auto score = static_cast<float>(row.sequence_bit_score);
			if (!p7_pli_TargetReportable(pli, score, row.sequence_log_pvalue)) {
				continue;
			}
			kept[i] = true;
			row.sequence_evalue = row.sequence_pvalue * pli->Z;
			row.sequence_included = p7_pli_TargetIncludable(pli, score, row.sequence_log_pvalue) != 0;
			row.domain_i_evalue = row.domain_pvalue * pli->Z;
			reported += row.domain_index == 1 ? 1 : 0;
		}
		// Each domain of a reported sequence, with domZ. Under a model's cutoffs
		// p7_Pipeline() includes a domain only when it reports it; otherwise
		// p7_tophits_Threshold() includes one only when its sequence is included.
		pli->domZ = parts->options.domain_z.value_or(static_cast<double>(reported));
		for (const size_t i : rows_of[m]) {
			if (!kept[i]) {
				continue;
			}
			DomainHit &row = hits[i];
			const auto score = static_cast<float>(row.domain_bit_score);
			row.domain_c_evalue = row.domain_pvalue * pli->domZ;
			row.domain_reported = p7_pli_DomainReportable(pli, score, row.domain_log_pvalue) != 0;
			row.domain_included = (pli->use_bit_cutoffs ? row.domain_reported : row.sequence_included) &&
			                      p7_pli_DomainIncludable(pli, score, row.domain_log_pvalue) != 0;
		}
	}

	size_t out = 0;
	for (size_t i = 0; i < hits.size(); i++) {
		if (kept[i]) {
			hits[out++] = std::move(hits[i]);
		}
	}
	hits.resize(out);
}

void Searcher::Search(std::string_view sequence, uint64_t index, std::vector<DomainHit> &hits,
                      const std::function<void()> &check) {
	if (parts->profiles.empty()) {
		return;
	}
	// Anything an earlier call on this thread left must not be taken as this
	// search's.
	TakeExceptionMessage();
	ESL_SQ *sq = parts->sequence.get();
	Digitize(sequence, parts->abc, sq);

	P7_PIPELINE *pli = parts->pipeline.get();
	if (!parts->z_given) {
		pli->Z = static_cast<double>(++parts->searched);
	}
	P7_BG *bg = parts->bg.get();
	P7_TOPHITS *th = parts->hits.get();
	for (size_t m = 0; m < parts->profiles.size(); m++) {
		if (check) {
			check();
		}
		P7_OPROFILE *om = parts->profiles[m].get();
		// As hmmsearch's serial_loop() searches a sequence (src/hmmsearch.c),
		// after p7_pli_NewModel(), which sets the bias filter's composition and
		// the model's cutoffs. Reused first, so that a search that failed part
		// way leaves nothing behind.
		p7_tophits_Reuse(th);
		p7_pipeline_Reuse(pli);
		if (p7_pli_NewModel(pli, om, bg) != eslOK) { // a cutoff the model lacks: SearchModels refused it
			ThrowModelRefused(om->name, *pli);
		}
		p7_pli_NewSeq(pli, sq);
		p7_bg_SetLength(bg, static_cast<int>(sq->n));
		p7_oprofile_ReconfigLength(om, static_cast<int>(sq->n));
		CheckSearchStatus(p7_Pipeline(pli, om, bg, sq, nullptr, th), *pli);

		// One sequence, so at most one hit: one p7_Pipeline() kept because it
		// could be reported once Z is known (or, under a model's cutoffs, is).
		// The hits are in th->unsrt: th->hit is filled only by sorting the list.
		for (int h = 0; h < th->N; h++) {
			AppendRows(th->unsrt[h], m, index, hits);
		}
	}
}

} // namespace hmmer
} // namespace miint
