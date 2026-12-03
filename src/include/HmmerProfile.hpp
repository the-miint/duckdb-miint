#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

// HMMER profile HMMs (HMMER 3.4, Easel 0.49), read one model at a time. Nothing
// here exposes a HMMER or Easel type: code that includes only this header needs
// neither library's headers nor their include path.
namespace miint {
namespace hmmer {

// Prepares HMMER for use in this process. Call it once at extension load,
// before anything can call into HMMER; later calls do nothing, from any thread.
//
// - Installs Easel's exception handler. It is one process-global pointer, read
//   without a lock, so it is set before any query can be inside HMMER; the
//   default handler aborts the process. This one records the message for the
//   thread that raised it (TakeExceptionMessage) and returns, so the HMMER call
//   that raised returns its error code instead.
// - Fills HMMER's logsum lookup table (p7_FLogsumInit). Nothing ParseProfile
//   runs reads it: HMMER2 calibration runs HMMER's SIMD filters. HMMER's generic
//   Forward and Backward fill it themselves, behind an unsynchronized "first
//   time" flag that is cleared before the table is filled, so a second thread
//   could read it part-filled. Filled here, before any query, it is complete for
//   every later caller.
void Initialize();

// The message of the latest Easel exception raised on this thread, or "" if
// none was raised since the last call. Clears it.
std::string TakeExceptionMessage();

// One node's transition probabilities, named as HMMER's file header names them
// (m->m ... d->d) and in HMMER's order (its t[k][0..6]).
struct NodeTransitions {
	float mm = 0, mi = 0, md = 0; // M_k -> M_k+1, I_k, D_k+1
	float im = 0, ii = 0;         // I_k -> M_k+1, I_k
	float dm = 0, dd = 0;         // D_k -> M_k+1, D_k+1

	bool operator==(const NodeTransitions &other) const {
		return mm == other.mm && mi == other.mi && md == other.md && im == other.im && ii == other.ii &&
		       dm == other.dm && dd == other.dd;
	}
	bool operator!=(const NodeTransitions &other) const {
		return !(*this == other);
	}
};

// One model, which is one row of read_hmm. A field the model does not have is
// nullopt: HMMER's own flags decide, never its placeholder values. Every
// probability is HMMER's after its read: a probability, not the file's score,
// with "*" read as 0, and for a HMMER2 model the HMMER3 model HMMER converts it
// to.
struct ProfileHmm {
	std::string name;                                  // NAME
	std::optional<std::string> accession;              // ACC
	std::optional<std::string> description;            // DESC
	int64_t length = 0;                                // LENG: the number of match states
	std::string alphabet;                              // ALPH, under Easel's names: amino, DNA, RNA, ...
	std::string format;                                // HMMER3/a ... HMMER3/f, or HMMER2.0
	std::optional<int64_t> max_instance_length;        // MAXL
	std::optional<int64_t> sequence_count;             // NSEQ
	std::optional<float> effective_sequence_count;     // EFFN
	std::optional<uint32_t> checksum;                  // CKSUM
	std::optional<float> gathering_threshold_sequence; // GA, per-sequence
	std::optional<float> gathering_threshold_domain;   // GA, per-domain
	std::optional<float> trusted_cutoff_sequence;      // TC, per-sequence
	std::optional<float> trusted_cutoff_domain;        // TC, per-domain
	std::optional<float> noise_cutoff_sequence;        // NC, per-sequence
	std::optional<float> noise_cutoff_domain;          // NC, per-domain
	std::string consensus;                             // the CONS column, or computed by HMMER when the model has none
	std::optional<float> msv_mu;                       // STATS LOCAL MSV
	std::optional<float> msv_lambda;                   // STATS LOCAL MSV
	std::optional<float> viterbi_mu;                   // STATS LOCAL VITERBI
	std::optional<float> viterbi_lambda;               // STATS LOCAL VITERBI
	std::optional<float> forward_tau;                  // STATS LOCAL FORWARD
	std::optional<float> forward_lambda;               // STATS LOCAL FORWARD

	// The model's nodes, 1..M (length). Node 0 holds only insert state 0's
	// emissions and the begin and I0 transitions, so it has fields of its own.
	// An emission list holds alphabet_size values per node, in Easel's residue
	// order (ACDEFGHIKLMNPQRSTVWY, ACGT, ACGU), node after node: node k's are
	// [(k - 1) * alphabet_size, k * alphabet_size).
	int64_t alphabet_size = 0;                         // K
	std::vector<float> match_emissions;                // nodes 1..M
	std::vector<float> insert_emissions;               // nodes 1..M
	std::vector<NodeTransitions> transitions;          // nodes 1..M; at M, as HMMER writes it, md and dd 0, dm 1
	std::vector<float> node0_insert_emissions;         // insert state 0
	NodeTransitions node0_transitions;                 // B->M1, B->I0, B->D1, I0->M1, I0->I0; dm 1, dd 0 as written
	std::optional<std::vector<float>> composition;     // COMPO: alphabet_size values
	std::optional<std::vector<int32_t>> alignment_map; // MAP: nodes 1..M
	std::optional<std::string> reference_annotation;   // RF: nodes 1..M
	std::optional<std::string> model_mask;             // MM: nodes 1..M, as written; 'm' masks a node
	std::optional<std::string> consensus_structure;    // CS: nodes 1..M
};

// A model HMMER could not read. what() is HMMER's message, or this layer's
// where HMMER gives none. Line() is the line of the record, counting from 1,
// at which the reader stopped.
class ProfileParseError : public std::runtime_error {
public:
	ProfileParseError(const std::string &message, int64_t line) : std::runtime_error(message), line(line) {
	}
	int64_t Line() const {
		return line;
	}

private:
	int64_t line;
};

// How HMMER reads the lines of a model file, for a caller splitting a file into
// records. HMMER takes each line's first word as Easel's fileparser does: it
// skips leading whitespace, vertical tab and form feed included, and the word
// ends at a space, tab, CR or LF. It skips a line with no word (blank) or whose
// first word starts with '#' (a comment); a model's first line it doesn't skip
// starts with the model's format tag; and a model ends at a line whose first
// word is "//".
std::string_view FirstWord(std::string_view line);
bool IsBlankOrComment(std::string_view first_word);
bool IsFormatTag(std::string_view first_word); // HMMER3/a ... HMMER3/f, or HMMER2.0
bool IsModelEnd(std::string_view first_word);

// The largest record ParseProfile reads, one byte under 1 GiB: a limit of
// read_hmm's, not of HMMER's. Easel's buffer reader sizes a line's buffer as
// twice the line's length, its newline included, in an int (esl_fileparser.c,
// nextline()), which overflows for a line of 2^30 bytes or more. A record no
// longer than this holds no such line.
constexpr size_t MAX_RECORD_BYTES = static_cast<size_t>(std::numeric_limits<int>::max() / 2);

// Reads one model: the text of one record, from its format line ("HMMER3/f
// ...", "HMMER2.0 ...") through its closing "//". Blank and comment lines
// before the format line are skipped, as is whitespace before the tag; text
// after the "//" is not read. Splitting a file into records is the caller's job.
//
// For a HMMER2 model, HMMER calibrates the E-value statistics as it reads, as
// the HMMER programs do. Its random seed is fixed, so a model always gets the
// same values.
//
// Throws ProfileParseError when HMMER rejects the model, and std::bad_alloc
// when HMMER runs out of memory. Initialize() must have run.
ProfileHmm ParseProfile(std::string_view record);

namespace detail {
// What ParseProfile makes of p7_hmmfile_Read's result: returns when the read
// gave a model and throws as ParseProfile documents otherwise. <status> is the
// HMMER return code, <errbuf> HMMER's error buffer, and <line> the line the
// reader stopped at. Takes this thread's exception message.
//
// Exposed for the tests: one outcome, a success code with no model and no
// exception, can't be produced from any input. HMMER returns success with no
// model when allocating a HMMER2 model's background fails, but that allocation
// raises eslEMEM too, which ends as std::bad_alloc.
void ThrowIfReadFailed(int status, bool have_model, const char *errbuf, int64_t line);
} // namespace detail

} // namespace hmmer
} // namespace miint
