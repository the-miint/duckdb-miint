#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <string_view>
#include <vector>

#include "HmmerModel.hpp"
#include "HmmerSearch.hpp" // Cutoff, SequenceError

// HMMER's nhmmer, in process: long sequences searched, both strands, against
// DNA or RNA profile HMMs built from rows (HmmerModel.hpp). Nothing here exposes
// a HMMER or Easel type.
namespace miint {
namespace hmmer {

// The strands a long-target search searches: nhmmer's default, --watson, --crick.
enum class Strand { BOTH, PLUS, MINUS };

// A long-target search's settings, each named for the search_sequences_nhmmer
// parameter it comes from, but block_length, which only tests set. An optional
// left empty takes nhmmer's default (nhmmer.c's options table); one that is set
// was given, which matters for the options that exclude each other, as nhmmer's
// do.
struct LongTargetOptions {
	std::optional<double> z;                     // -Z, megabases per strand; without it, the residues searched
	Strand strand = Strand::BOTH;                // --watson (PLUS), --crick (MINUS)
	std::optional<int64_t> seed;                 // --seed, 42
	std::optional<double> max_evalue;            // -E, 10
	std::optional<double> min_bit_score;         // -T
	std::optional<double> include_max_evalue;    // --incE, 0.01
	std::optional<double> include_min_bit_score; // --incT
	Cutoff cutoff = Cutoff::NONE;                // --cut_ga, --cut_tc, --cut_nc
	std::optional<bool> max_sensitivity;         // --max, false
	std::optional<double> msv_threshold;         // --F1, 0.02
	std::optional<double> viterbi_threshold;     // --F2, 0.003
	std::optional<double> forward_threshold;     // --F3, 3e-5
	std::optional<bool> bias_filter;             // true; false is --nobias
	std::optional<bool> null2;                   // true; false is --nonull2
	// The new residues of each block a target is cut into, as nhmmer's
	// --block_length (NHMMER_MAX_RESIDUE_COUNT by default).
	int64_t block_length = 262144;
};

// Checks a long-target search's settings as nhmmer checks its options, and
// more strictly where noted, with CheckSearchOptions' rules and messages
// (HmmerSearch.hpp):
// - z, max_evalue and include_max_evalue are > 0;
// - seed is > 0 (nhmmer takes 0 to mean an arbitrary seed);
// - each filter threshold is in (0, 1] (nhmmer takes any real);
// - max_evalue excludes min_bit_score, and include_max_evalue excludes
//   include_min_bit_score;
// - a cutoff excludes all four of those;
// - max_sensitivity, when true, excludes the three filter thresholds and
//   bias_filter.
// Throws std::invalid_argument naming the parameter. A NULL parameter is the
// caller's to refuse: an option here is given or not.
void CheckLongTargetOptions(const LongTargetOptions &options);

// Throws SequenceError for a target a long-target search can't take for its
// length alone: an empty one ("is empty"), or one of more than 2147483647
// residues ("has <length> residues; nhmmer's search takes at most
// 2147483647"), as HMMER keeps a hit's positions in an int
// (p7_tophits_RemoveDuplicates()). LongTargetSearcher::Search checks each
// target; a caller that knows a target's length before it holds its residues
// can check it first.
void CheckTargetLength(uint64_t length);

// One row of a long-target search: a hit nhmmer reports, one alignment of a
// model to a target on one strand. Every interval is 1-based and half-open, on
// the target's forward strand whatever the hit's strand; hmm_ marks one on the
// model.
//
// LongTargetSearcher::Search gives the hits of a block; LongTargetModels::Finish
// then sets the values that depend on N, and the flags, and removes the hits
// nhmmer doesn't report.
struct LongTargetHit {
	size_t model;      // the model's index in its LongTargetModels
	uint64_t sequence; // the caller's index for the target, given to Search
	size_t block;      // the block of the target it was found in
	double bit_score;
	double bias;       // in bits
	double log_pvalue; // natural log, for the window: before N and W
	double pvalue;
	double evalue = 0;     // the P-value times N / W
	bool included = false; // as nhmmer includes it (--incE, --incT)
	double mean_posterior;
	int64_t hmm_start;
	int64_t hmm_stop;
	int64_t position;
	int64_t stop_position;
	int64_t envelope_position;
	int64_t envelope_stop_position;
	char strand; // '+' or '-'
};

// A long-target search's models, set up once and shared by every thread's
// LongTargetSearcher, which only reads them.
class LongTargetModels {
public:
	// Takes <models> as nhmmer takes its queries. Throws std::invalid_argument
	// when a model is neither DNA nor RNA (naming the first such model), or when
	// the models mix DNA and RNA (naming the first model and the first of the
	// other alphabet), or when <options>' cutoff is one a model lacks (naming the
	// model). Each message starts "Model '<name>'", as BuildModel's do.
	// A model without a MAXL (its row's max_instance_length NULL) gets the one
	// nhmmer computes for it: p7_Builder_MaxLength() at nhmmer's default tail
	// mass, p7_DEFAULT_WINDOW_BETA.
	// Sets the models up in the ranges of models <for_each> gives (without it,
	// in one range on the calling thread), after the checks above, and frees
	// each model once its profile is set up.
	explicit LongTargetModels(std::vector<Model> models, const LongTargetOptions &options = {},
	                          const ForEach &for_each = {});
	LongTargetModels(LongTargetModels &&other) noexcept;
	LongTargetModels &operator=(LongTargetModels &&other) noexcept;
	~LongTargetModels();

	size_t Size() const;
	const char *Name(size_t model) const;
	const char *Accession(size_t model) const; // nullptr when the model has none

	// The model's MAXL: the longest an instance of it is expected to be, which
	// sizes nhmmer's windows and its E-values' W.
	int64_t MaxLength(size_t model) const;

	// The blocks a target of <length> residues is cut into, as nhmmer's serial
	// search cuts it: block_length new residues each, the last fewer.
	size_t Blocks(int64_t length) const;

	// Once every block of every target has been searched, as nhmmer finishes a
	// search (nhmmer.c:1099-1145), model by model: N is z (megabases per strand)
	// or <residues>, the targets' summed length, each counted once per strand
	// searched; each hit's E-value is its P-value times N / W; then, per target
	// and strand, the hits that duplicate another (from overlapping windows) are
	// dropped, and the thresholds set the rest's flags. Removes every hit nhmmer
	// doesn't report. <hits> are every searcher's, in any order of blocks, but
	// with each block's hits together, as Search appended them: where hits tie,
	// nhmmer's order decides which it keeps.
	void Finish(uint64_t residues, std::vector<LongTargetHit> &hits) const;

private:
	struct Parts; // defined in HmmerLongTarget.cpp
	std::unique_ptr<Parts> parts;

	friend class LongTargetSearcher;
};

// One thread's long-target search: its own copies of the models' profiles and
// one HMMER pipeline. It borrows from <models>, so it must not outlive them.
class LongTargetSearcher {
public:
	explicit LongTargetSearcher(const LongTargetModels &models);
	LongTargetSearcher(LongTargetSearcher &&other) noexcept;
	LongTargetSearcher &operator=(LongTargetSearcher &&other) noexcept;
	~LongTargetSearcher();

	// Searches block <block> of a target, the caller's <index>, whose residues
	// are <sequence> (the whole target), against every model, as nhmmer's serial
	// search searches it: the block's new residues with the model's MAXL of
	// residues before them as context, on the top strand, then reverse
	// complemented. Appends a LongTargetHit for each hit, model by model, in
	// HMMER's order; LongTargetModels::Finish finishes them.
	//
	// Throws SequenceError for a target it can't take: for its length
	// (CheckTargetLength), or for a character of the block's window outside the
	// models' alphabet, at its position in the target (SequenceError's rule).
	//
	// Calls <check>, when given, once before the block: what it throws ends the
	// search, with nothing of the block appended.
	void Search(std::string_view sequence, uint64_t index, size_t block, std::vector<LongTargetHit> &hits,
	            const std::function<void()> &check = {});

private:
	struct Parts; // defined in HmmerLongTarget.cpp
	std::unique_ptr<Parts> parts;
};

} // namespace hmmer
} // namespace miint
