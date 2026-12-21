#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "HmmerModel.hpp"

// HMMER's hmmsearch, in process: sequences searched against profile HMMs built
// from rows (HmmerModel.hpp); and what both searches take (HmmerLongTarget.hpp
// is the other): cutoffs, the pipeline's options, setup across threads and a
// target's errors. Nothing here exposes a HMMER or Easel type.
namespace miint {
namespace hmmer {

// A model's own score cutoffs, which take the place of the reporting and
// inclusion thresholds: HMMER's --cut_ga, --cut_tc and --cut_nc.
enum class Cutoff { NONE, GATHERING, TRUSTED, NOISE };

// The settings of HMMER's pipeline that both searches take (SearchOptions here,
// LongTargetOptions in HmmerLongTarget.hpp), each named for the parameter of
// the search table functions it comes from. An optional left empty takes the
// search's default (hmmsearch's or nhmmer's options table, which differ only
// in --F2 and --F3); one that is set was given, which matters for the options
// that exclude each other, as HMMER's do.
struct PipelineOptions {
	std::optional<int64_t> seed;                 // --seed, 42
	std::optional<double> max_evalue;            // -E, 10
	std::optional<double> min_bit_score;         // -T
	std::optional<double> include_max_evalue;    // --incE, 0.01
	std::optional<double> include_min_bit_score; // --incT
	Cutoff cutoff = Cutoff::NONE;                // --cut_ga, --cut_tc, --cut_nc
	std::optional<bool> max_sensitivity;         // --max, false
	std::optional<double> msv_threshold;         // --F1, 0.02
	std::optional<double> viterbi_threshold;     // --F2: hmmsearch 0.001, nhmmer 0.003
	std::optional<double> forward_threshold;     // --F3: hmmsearch 1e-5, nhmmer 3e-5
	std::optional<bool> bias_filter;             // true; false is --nobias
	std::optional<bool> null2;                   // true; false is --nonull2
};

// A search's settings: the pipeline's, and hmmsearch's own, each named for the
// search_sequences_hmmsearch parameter it comes from.
struct SearchOptions : PipelineOptions {
	std::optional<double> z;        // -Z; without it, the number of sequences searched
	std::optional<double> domain_z; // --domZ; without it, the sequences a model reports
};

// Checks a search's settings as HMMER checks its options, and more strictly
// where noted:
// - z, domain_z, max_evalue and include_max_evalue are > 0;
// - seed is > 0 (HMMER takes 0 to mean an arbitrary seed, so results would vary
//   between runs);
// - each filter threshold is in (0, 1] (HMMER takes any real, and filters
//   everything at 0 or below);
// - max_evalue excludes min_bit_score, and include_max_evalue excludes
//   include_min_bit_score;
// - a cutoff excludes all four of those;
// - max_sensitivity, when true, excludes the three filter thresholds and
//   bias_filter.
// Throws std::invalid_argument naming the parameter. A NULL parameter is the
// caller's to refuse: an option here is given or not.
void CheckSearchOptions(const SearchOptions &options);

// One row of a search: a domain of a sequence the search reports, with that
// sequence's values (repeated on each of its domains). Every interval is
// 1-based and half-open; hmm_ marks one on the model, the rest are on the
// sequence. A domain whose alignment duplicates another's (HMMER's bug h74),
// which HMMER leaves out of its reports, has no row.
//
// Searcher::Search gives the rows of each hit HMMER keeps; SearchModels::
// Threshold then sets the values that depend on Z and domZ, and the flags.
struct DomainHit {
	size_t model;      // the model's index in its SearchModels
	uint64_t sequence; // the caller's index for the sequence, given to Search
	double sequence_bit_score;
	double sequence_bias;
	double sequence_log_pvalue; // natural log
	double sequence_pvalue;
	double sequence_evalue; // the P-value times Z
	bool sequence_included;
	int32_t domain_count; // the domains HMMER defined in the sequence, less any duplicate (below)
	int32_t domain_index; // 1..domain_count, in HMMER's order
	double domain_bit_score;
	double domain_bias; // in bits
	double domain_log_pvalue;
	double domain_pvalue;
	double domain_i_evalue;       // the P-value times Z
	double domain_c_evalue;       // the P-value times domZ
	bool domain_reported = false; // as HMMER reports it (--domE, or the model's domain cutoff)
	bool domain_included = false; // as HMMER includes it (--incdomE, or the model's domain cutoff)
	double domain_mean_posterior;
	int64_t hmm_start;
	int64_t hmm_stop;
	int64_t position;
	int64_t stop_position;
	int64_t envelope_position;
	int64_t envelope_stop_position;
};

// Work on the items in [begin, end).
using RangeWork = std::function<void(size_t begin, size_t end)>;

// Runs <work>(begin, end) over ranges that together cover [0, <n>) exactly
// once, perhaps at the same time on several threads, and returns once every
// range is done. It may instead throw, when a range throws or on its own (on a
// cancel, say), once the ranges begun have stopped: ranges not yet begun are
// skipped, and the exception need not be of the type a range threw.
using ForEach = std::function<void(size_t n, const RangeWork &work)>;

// A search's models, set up once and shared by every thread's Searcher, which
// only reads them: each model's profile, configured as hmmsearch configures it,
// with the settings checked and applied.
class SearchModels {
public:
	// Converts the models' profiles in the ranges of models <for_each> gives
	// (without it, in one range on the calling thread), and frees each model
	// once its profile is converted. Throws std::invalid_argument when <models>
	// mix alphabets (naming the first model and the first of another alphabet),
	// or when the cutoff <options> uses is one a model lacks (naming the
	// model), before any is converted. Each message starts "Model '<name>'", as
	// BuildModel's do.
	SearchModels(std::vector<Model> models, const SearchOptions &options, const ForEach &for_each = {});
	SearchModels(SearchModels &&other) noexcept;
	SearchModels &operator=(SearchModels &&other) noexcept;
	~SearchModels();

	size_t Size() const;
	const char *Name(size_t model) const;
	const char *Accession(size_t model) const; // nullptr when the model has none

	// Once every sequence has been searched, as hmmsearch's
	// p7_tophits_Threshold() finishes a search: with Z (options.z, or
	// <sequences_searched>), sets each row's E-values and its sequence's flags,
	// removes the rows of each sequence a model doesn't report, and with domZ
	// (options.domain_z, or the sequences the model reports) sets each domain's
	// c-Evalue and flags. <hits> are every Searcher's rows for the search.
	void Threshold(uint64_t sequences_searched, std::vector<DomainHit> &hits) const;

private:
	struct Parts; // defined in HmmerSearch.cpp
	std::unique_ptr<Parts> parts;

	friend class Searcher;
};

// A sequence a search can't take. what() continues "sequence '<read_id>' ...":
// "is empty", "has '1' at position 4, not a residue of alphabet amino", or, past
// the 100000 residues HMMER's search takes, "has 100001 residues; ...".
//
// The residues are those hmmsearch's FASTA reader takes: each symbol of the
// alphabet or a synonym of one, in either case, and '*', but not the gap '-'.
// Whitespace, which that reader skips, is refused, so that every position of a
// hit is a position in the sequence given.
class SequenceError : public std::runtime_error {
public:
	explicit SequenceError(const std::string &message) : std::runtime_error(message) {
	}
};

// One thread's search: its own copies of the models' profiles (each a clone,
// which shares the model's scores), and one HMMER pipeline. It borrows the
// scores and the alphabet from <models>, so it must not outlive them.
class Searcher {
public:
	explicit Searcher(const SearchModels &models);
	Searcher(Searcher &&other) noexcept;
	Searcher &operator=(Searcher &&other) noexcept;
	~Searcher();

	// Searches one sequence, the caller's <index>, against every model. Appends
	// a DomainHit for each domain of each hit HMMER keeps for it, model by
	// model, in HMMER's order of the domains; SearchModels::Threshold finishes
	// them. Throws SequenceError for a sequence it can't take, std::bad_alloc
	// when HMMER runs out of memory, and std::runtime_error when HMMER's search
	// fails otherwise. With no models, it does nothing.
	//
	// Calls <check>, when given, before each model: what it throws ends the
	// search, with the rows of the models before it appended.
	void Search(std::string_view sequence, uint64_t index, std::vector<DomainHit> &hits,
	            const std::function<void()> &check = {});

private:
	struct Parts; // defined in HmmerSearch.cpp
	std::unique_ptr<Parts> parts;
};

} // namespace hmmer
} // namespace miint
