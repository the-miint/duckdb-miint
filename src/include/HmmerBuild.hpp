#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "HmmerProfile.hpp" // ProfileHmm

// Building HMMER profile HMMs from alignments, as HMMER's hmmbuild builds them
// (HMMER 3.4, Easel 0.49). Nothing here exposes a HMMER or Easel type.
namespace miint {
namespace hmmer {

// One sequence of an alignment.
struct AlignedSequence {
	std::string name;     // its name, which HMMER's messages use
	std::string residues; // one character per column: residues, '*', the gaps '-', '.' and '_', and '~'
};

// One model's alignment: its sequences in the order they were read. That order
// is HMMER's: it sets the model's checksum, and under weighting GSC the model
// itself.
struct Alignment {
	std::string name; // the model's name (HMMER's NAME)
	std::vector<AlignedSequence> sequences;
};

enum class Weighting { POSITION_BASED, GSC, BLOSUM, NONE }; // --wpb, --wgsc, --wblosum, --wnone
enum class EffectiveWeighting { ENTROPY, CLUSTER, NONE };   // --eent, --eclust, --enone
enum class Prior { DEFAULT, NONE, LAPLACE };                // HMMER's mixture Dirichlet, --pnone, --plaplace

// A build's settings, each named for the build_hmm parameter it comes from,
// with the hmmbuild option it stands for and hmmbuild's default. A field that
// is nullopt takes the default; one that is set was given, which matters for
// the options that belong to another.
struct BuildOptions {
	std::string alphabet;                                  // --amino, --dna, --rna: amino, DNA or RNA, in any case
	std::optional<double> symbol_fraction;                 // --symfrac, 0.5
	std::optional<double> fragment_threshold;              // --fragthresh, 0.5
	std::optional<Weighting> weighting;                    // POSITION_BASED
	std::optional<double> weighting_identity;              // --wid, 0.62; BLOSUM only
	std::optional<EffectiveWeighting> effective_weighting; // ENTROPY
	std::optional<double> effective_sequence_count;        // --eset; excludes effective_weighting
	std::optional<double> relative_entropy;                // --ere, HMMER's target for the alphabet; ENTROPY only
	std::optional<double> entropy_sigma;                   // --esigma, 45; ENTROPY only
	std::optional<double> cluster_identity;                // --eid, 0.62; CLUSTER only
	std::optional<Prior> prior;                            // DEFAULT
	std::optional<bool> single_matrix;                     // --singlemx, false
	std::optional<std::string> matrix;        // --mx, BLOSUM62 (amino) or DNA1 (DNA, RNA); single_matrix only.
	                                          // BLOSUM62 under DNA or RNA is DNA1, as hmmbuild takes --mx given
	                                          // its default text as not given
	std::optional<double> gap_open;           // --popen; under single_matrix 0.02 (amino), 0.03125
	std::optional<double> gap_extend;         // --pextend; under single_matrix 0.4 (amino), 0.75
	std::optional<int32_t> msv_length;        // --EmL, 200
	std::optional<int32_t> msv_count;         // --EmN, 200
	std::optional<int32_t> viterbi_length;    // --EvL, 200
	std::optional<int32_t> viterbi_count;     // --EvN, 200
	std::optional<int32_t> forward_length;    // --EfL, 100
	std::optional<int32_t> forward_count;     // --EfN, 200
	std::optional<double> forward_tail_mass;  // --Eft, 0.04
	std::optional<int32_t> seed;              // --seed, 42
	std::optional<double> window_beta;        // --w_beta, p7_DEFAULT_WINDOW_BETA (1e-7)
	std::optional<int32_t> window_length;     // --w_length
	std::optional<int32_t> max_insert_length; // --maxinsertlen
};

// Checks a build's settings as hmmbuild checks its options, and more strictly
// where noted:
// - alphabet is amino, DNA or RNA, in any case (hmmbuild would guess one);
// - symbol_fraction, fragment_threshold, weighting_identity, cluster_identity
//   and window_beta are in [0, 1];
// - effective_sequence_count, relative_entropy and entropy_sigma are > 0
//   (hmmbuild takes any effective_sequence_count, and writes a model its own
//   reader refuses at 0);
// - gap_open is in [0, 0.5), gap_extend in [0, 1), forward_tail_mass in (0, 1);
// - the six calibration lengths and counts, window_length and seed are > 0
//   (hmmbuild ignores a window length of 0 or less, and takes seed 0 to mean an
//   arbitrary seed); max_insert_length is >= 5;
// - the calibration lengths are at most 16,777,215 (above it HMMER's scores are
//   infinite), and the counts at least 2 (HMMER can't fit a distribution to one
//   score) and at most 100,000,000 (HMMER's arrays, in wasm);
//   1 - forward_tail_mass is below 1 in a double; and window_length is at most
//   20,000,000, the longest read_hmm and the searches take;
// - weighting_identity needs weighting BLOSUM and cluster_identity effective
//   weighting CLUSTER, as hmmbuild's --wid and --eid do; relative_entropy and
//   entropy_sigma need effective weighting ENTROPY, and matrix needs
//   single_matrix (hmmbuild ignores them otherwise); effective_sequence_count
//   and effective_weighting exclude each other, as hmmbuild's --eset and the
//   other effective weightings do.
// Throws std::invalid_argument naming the parameter.
void CheckBuildOptions(const BuildOptions &options);

// Checks a model's name: not empty, with no NUL and no whitespace (isspace() in
// the C locale: space, tab, newline, vertical tab, form feed, carriage return),
// and not starting with '#'. A HMMER file holds a name as one word: hmmbuild
// writes an empty one, or one HMMER reads as a comment, as a file HMMER can't
// read; HMMER reads back the first word of one with whitespace, and
// p7_hmm_SetName() drops whitespace at the end. Throws std::invalid_argument
// with a message that starts with "name".
void CheckModelName(const std::string &name);

// A model that can't be built from its alignment, or no model from a build's
// settings. what() says why: HMMER's own message where HMMER refuses them, this
// layer's where the alignment is not one. Sequence() is the index in
// Alignment::sequences of the sequence at fault, when this layer refused one.
class BuildError : public std::runtime_error {
public:
	explicit BuildError(const std::string &message, std::optional<size_t> sequence = std::nullopt)
	    : std::runtime_error(message), sequence(sequence) {
	}
	std::optional<size_t> Sequence() const {
		return sequence;
	}

private:
	std::optional<size_t> sequence;
};

// HMMER's model builder, set up once for a build's settings and reused for each
// model, as hmmbuild reuses one: a model doesn't depend on those built before
// it. One thread uses a builder at a time.
//
// Build builds each model as hmmbuild's serial loop does:
// - an alignment of one sequence under single_matrix from the matrix, by
//   p7_SingleBuilder; any other by p7_Builder;
// - each model named by its alignment, where hmmbuild names a model of one
//   sequence under single_matrix after that sequence;
// - then, for an alignment of more than one sequence under single_matrix, or
//   any alignment given gap_open or gap_extend, the transitions are set from
//   them, after calibration (hmmbuild's apply_fixed_gap_params).
// Each sequence is read as Easel reads an aligned FASTA file: residues and
// their synonyms in either case, '*', the gaps '-', '.' and '_', and '~'
// (missing data, which HMMER takes only at a sequence's ends). Unlike that
// reader, it refuses whitespace, so that a column of the alignment is a column
// of each sequence.
//
// The constructor throws std::invalid_argument as CheckBuildOptions does, and
// BuildError where HMMER can't load single_matrix's score system, a matrix
// Easel doesn't have for the alphabet among them: hmmbuild loads it before it
// reads an alignment. Build throws BuildError for an alignment it can't build,
// naming the sequence when one has a character the alphabet doesn't take, no
// columns, or another number of columns than the first, or when the one
// sequence of a model built from the matrix has no residues (hmmbuild aborts
// there, on gaps, '~' and '*' alone); BuildError too, naming none, for more
// columns, or under weighting GSC more sequences, than Easel's matrices take
// (hmmbuild writes outside them there), or where calibration gives a statistic
// that is not finite (hmmbuild writes it); std::invalid_argument for a name
// CheckModelName refuses, and for an alignment of no sequences, or of more than
// HMMER takes (INT_MAX).
// Either throws std::bad_alloc when HMMER runs out of memory. Initialize()
// must have run.
class ProfileBuilder {
public:
	explicit ProfileBuilder(const BuildOptions &options);
	~ProfileBuilder();
	ProfileBuilder(ProfileBuilder &&other) noexcept;
	ProfileBuilder &operator=(ProfileBuilder &&other) noexcept;
	ProfileBuilder(const ProfileBuilder &) = delete;
	ProfileBuilder &operator=(const ProfileBuilder &) = delete;

	// The model built from <alignment>, in the fields read_hmm fills from the file
	// hmmbuild writes (HMMER3/f), but with the values hmmbuild holds before it
	// rounds them for the file.
	ProfileHmm Build(const Alignment &alignment);

private:
	struct State;
	std::unique_ptr<State> state;
};

// One model with a builder of its own: ProfileBuilder(options).Build(alignment).
ProfileHmm BuildProfile(const Alignment &alignment, const BuildOptions &options);

} // namespace hmmer
} // namespace miint
