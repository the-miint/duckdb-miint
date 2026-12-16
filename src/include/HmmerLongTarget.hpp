#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <string_view>
#include <vector>

#include "HmmerModel.hpp"

// HMMER's nhmmer, in process: long sequences searched, both strands, against
// DNA or RNA profile HMMs built from rows (HmmerModel.hpp). Nothing here exposes
// a HMMER or Easel type.
namespace miint {
namespace hmmer {

// The strands a long-target search searches: nhmmer's default, --watson, --crick.
enum class Strand { BOTH, PLUS, MINUS };

// A long-target search's settings, each named for the search_sequences_nhmmer
// parameter it comes from, but block_length, which only tests set.
struct LongTargetOptions {
	std::optional<double> z;      // -Z, megabases per strand; without it, the residues searched
	Strand strand = Strand::BOTH; // --watson (PLUS), --crick (MINUS)
	// The new residues of each block a target is cut into, as nhmmer's
	// --block_length (NHMMER_MAX_RESIDUE_COUNT by default).
	int64_t block_length = 262144;
};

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
	// other alphabet). Each message starts "Model '<name>'", as BuildModel's do.
	// A model without a MAXL (its row's max_instance_length NULL) gets the one
	// nhmmer computes for it: p7_Builder_MaxLength() at nhmmer's default tail
	// mass, p7_DEFAULT_WINDOW_BETA.
	explicit LongTargetModels(std::vector<Model> models, const LongTargetOptions &options = {});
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
