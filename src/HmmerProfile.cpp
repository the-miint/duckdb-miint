#include "HmmerProfile.hpp"

#include <cstdarg>
#include <cstdio>
#include <memory>
#include <mutex>
#include <new>

extern "C" {
#include "hmmer.h"
}

namespace miint {
namespace hmmer {

namespace {

// The latest Easel exception on this thread: its message, and its code (eslOK
// when there is none). A fixed buffer, so the handler, which runs inside C
// frames, neither allocates nor can throw.
thread_local char exception_message[512] = "";
thread_local int exception_code = eslOK;

// Easel's exception handler. Records the exception and returns, so the call
// that raised returns its error code. The source file and line, which Easel's
// default handler prints, are left out: they locate HMMER's code, not the
// user's input. So is errno, which Easel passes for failed system calls: the
// read path here makes none, as it reads from memory.
void RecordException(int code, int, char *, int, char *format, va_list argp) {
	exception_code = code;
	if (std::vsnprintf(exception_message, sizeof(exception_message), format, argp) < 0) {
		std::snprintf(exception_message, sizeof(exception_message), "%s",
		              "Easel exception with an unprintable message");
	}
}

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

// Every format p7_hmmfile_OpenBuffer reads from text, each named by its tag.
constexpr int TEXT_FORMATS[] = {p7_HMMFILE_20, p7_HMMFILE_3a, p7_HMMFILE_3b, p7_HMMFILE_3c,
                                p7_HMMFILE_3d, p7_HMMFILE_3e, p7_HMMFILE_3f};

const char *FormatName(int format) {
	switch (format) {
	case p7_HMMFILE_20:
		return "HMMER2.0";
	case p7_HMMFILE_3a:
		return "HMMER3/a";
	case p7_HMMFILE_3b:
		return "HMMER3/b";
	case p7_HMMFILE_3c:
		return "HMMER3/c";
	case p7_HMMFILE_3d:
		return "HMMER3/d";
	case p7_HMMFILE_3e:
		return "HMMER3/e";
	case p7_HMMFILE_3f:
		return "HMMER3/f";
	default:
		// p7_hmmfile_OpenBuffer sets one of the above or fails.
		throw std::logic_error("HMMER profile: unexpected format code " + std::to_string(format));
	}
}

// Where a record's format tag is, as HMMER's programs find it: the first word
// of the first line that is neither blank nor a comment. Returns its offset in
// <record>, and sets <line> to its line, counting from 1; npos if there is none.
size_t FindFormatTag(std::string_view record, int64_t &line) {
	line = 0;
	size_t start = 0;
	while (start < record.size()) {
		size_t end = record.find('\n', start);
		if (end == std::string_view::npos) {
			end = record.size();
		}
		line++;
		const auto word = FirstWord(record.substr(start, end - start));
		if (!IsBlankOrComment(word)) {
			return static_cast<size_t>(word.data() - record.data());
		}
		start = end + 1;
	}
	return std::string_view::npos;
}

// HMMER ends some of its messages with a newline, which the error's reader
// does not need.
std::string WithoutTrailingWhitespace(std::string_view message) {
	const size_t end = message.find_last_not_of(" \t\r\n");
	return std::string(message.substr(0, end == std::string_view::npos ? 0 : end + 1));
}

// One node's row of HMMER's transitions, t[k][0..p7H_NTRANSITIONS).
NodeTransitions Transitions(const float *t) {
	NodeTransitions n;
	n.mm = t[p7H_MM];
	n.mi = t[p7H_MI];
	n.md = t[p7H_MD];
	n.im = t[p7H_IM];
	n.ii = t[p7H_II];
	n.dm = t[p7H_DM];
	n.dd = t[p7H_DD];
	return n;
}

} // namespace

std::string_view FirstWord(std::string_view line) {
	// As esl_fileparser_NextLine() and GetTokenOnLine() take it: NextLine skips
	// what isspace() skips in the C locale, and a token ends at a space, tab, CR
	// or LF. Spelled out, as isspace() depends on the locale and this file uses
	// nothing of DuckDB's.
	constexpr std::string_view leading = " \t\n\v\f\r";
	constexpr std::string_view separators = " \t\r\n";
	const size_t begin = line.find_first_not_of(leading);
	if (begin == std::string_view::npos) {
		return {};
	}
	const size_t end = line.find_first_of(separators, begin);
	return line.substr(begin, end == std::string_view::npos ? std::string_view::npos : end - begin);
}

bool IsBlankOrComment(std::string_view first_word) {
	return first_word.empty() || first_word[0] == '#';
}

bool IsFormatTag(std::string_view first_word) {
	for (int format : TEXT_FORMATS) {
		if (first_word == FormatName(format)) {
			return true;
		}
	}
	return false;
}

bool IsModelEnd(std::string_view first_word) {
	return first_word == "//";
}

void Initialize() {
	static std::once_flag initialized;
	std::call_once(initialized, [] {
		esl_exception_SetHandler(RecordException);
		p7_FLogsumInit();
	});
}

std::string TakeExceptionMessage() {
	std::string message(exception_message);
	exception_message[0] = '\0';
	exception_code = eslOK;
	return message;
}

ProfileHmm ParseProfile(std::string_view record) {
	// Anything an earlier call on this thread left must not be taken as this
	// read's.
	TakeExceptionMessage();

	if (record.size() > MAX_RECORD_BYTES) {
		throw ProfileParseError("Model record of " + std::to_string(record.size()) +
		                            " bytes is 1 GiB or more, more than read_hmm reads",
		                        1);
	}
	int64_t tag_line = 1;
	const size_t tag = FindFormatTag(record, tag_line);
	if (tag == std::string_view::npos) {
		// No line to point at: the record's first is reported.
		throw ProfileParseError("Empty record: no HMMER format tag", 1);
	}
	// HMMER reads from the tag on. p7_hmmfile_OpenBuffer reads the tag with
	// Easel's GetToken, which skips blank and comment lines but not a vertical
	// tab or form feed before the tag. HMMER's programs, which open a file, skip
	// those too, so the text given to HMMER starts at the tag. OpenBuffer's line
	// numbers then miss the lines before the tag's.
	const std::string_view text = record.substr(tag);
	const int64_t lines_before = tag_line - 1;

	// HMMER parses the buffer in place: it is not copied, and must outlive the
	// handle.
	P7_HMMFILE *opened = nullptr;
	int status = p7_hmmfile_OpenBuffer(text.data(), static_cast<int>(text.size()), &opened);
	if (status == eslEMEM) {
		throw std::bad_alloc();
	}
	if (status != eslOK) {
		// A format error, which HMMER reports with no message: the tag is not one.
		throw ProfileParseError("Format tag is '" + std::string(FirstWord(text)) +
		                            "': unrecognized (expected HMMER3/a to HMMER3/f, or HMMER2.0)",
		                        tag_line);
	}
	std::unique_ptr<P7_HMMFILE, HmmFileCloser> hfp(opened);

	// One read per handle, and so one model per record. A second read from a
	// buffer handle crashes in HMMER 3.4 (ftello on its NULL FILE *).
	//
	// A fresh alphabet each time: HMMER creates it from the model's ALPH line,
	// so a file may mix alphabets. Declared before the model, which borrows it
	// (hmm->abc), so the model is destroyed first.
	ESL_ALPHABET *abc_read = nullptr;
	P7_HMM *hmm_read = nullptr;
	status = p7_hmmfile_Read(hfp.get(), &abc_read, &hmm_read);
	std::unique_ptr<ESL_ALPHABET, AlphabetDestroyer> abc(abc_read);
	std::unique_ptr<P7_HMM, ModelDestroyer> hmm(hmm_read);
	detail::ThrowIfReadFailed(status, hmm != nullptr, hfp->errbuf, hfp->efp->linenumber + lines_before);

	// HMMER sets the consensus itself only for formats older than HMMER3/e; a
	// later file can say CONS no.
	if (!(hmm->flags & p7H_CONS) && p7_hmm_SetConsensus(hmm.get(), nullptr) != eslOK) {
		throw std::bad_alloc(); // its only failure
	}

	ProfileHmm h;
	h.name = hmm->name; // HMMER rejects a model without one
	if (hmm->flags & p7H_ACC) {
		h.accession = hmm->acc;
	}
	if (hmm->flags & p7H_DESC) {
		h.description = hmm->desc;
	}
	h.length = hmm->M;
	h.alphabet = esl_abc_DecodeType(hmm->abc->type);
	h.format = FormatName(hfp->format);
	// No flag marks these three: they are present when HMMER would write them
	// back out (p7_hmmfile_WriteASCII).
	if (hmm->max_length > 0) {
		h.max_instance_length = hmm->max_length;
	}
	if (hmm->nseq > 0) {
		h.sequence_count = hmm->nseq;
	}
	if (hmm->eff_nseq >= 0) {
		h.effective_sequence_count = hmm->eff_nseq;
	}
	if (hmm->flags & p7H_CHKSUM) {
		h.checksum = hmm->checksum;
	}
	if (hmm->flags & p7H_GA) {
		h.gathering_threshold_sequence = hmm->cutoff[p7_GA1];
		h.gathering_threshold_domain = hmm->cutoff[p7_GA2];
	}
	if (hmm->flags & p7H_TC) {
		h.trusted_cutoff_sequence = hmm->cutoff[p7_TC1];
		h.trusted_cutoff_domain = hmm->cutoff[p7_TC2];
	}
	if (hmm->flags & p7H_NC) {
		h.noise_cutoff_sequence = hmm->cutoff[p7_NC1];
		h.noise_cutoff_domain = hmm->cutoff[p7_NC2];
	}
	h.consensus = hmm->consensus + 1; // [0] is a blank; [1..M] are the nodes
	if (hmm->flags & p7H_STATS) {
		h.msv_mu = hmm->evparam[p7_MMU];
		h.msv_lambda = hmm->evparam[p7_MLAMBDA];
		h.viterbi_mu = hmm->evparam[p7_VMU];
		h.viterbi_lambda = hmm->evparam[p7_VLAMBDA];
		h.forward_tau = hmm->evparam[p7_FTAU];
		h.forward_lambda = hmm->evparam[p7_FLAMBDA];
	}

	// The probabilities: rows 1..M of HMMER's [node][...] arrays, and row 0's
	// insert emissions and transitions apart. mat[0] is not in the file: HMMER
	// sets it by convention.
	const int M = hmm->M;
	const int K = hmm->abc->K;
	h.alphabet_size = K;
	h.match_emissions.reserve(static_cast<size_t>(M) * K);
	h.insert_emissions.reserve(static_cast<size_t>(M) * K);
	h.transitions.reserve(static_cast<size_t>(M));
	for (int k = 1; k <= M; k++) {
		h.match_emissions.insert(h.match_emissions.end(), hmm->mat[k], hmm->mat[k] + K);
		h.insert_emissions.insert(h.insert_emissions.end(), hmm->ins[k], hmm->ins[k] + K);
		h.transitions.push_back(Transitions(hmm->t[k]));
	}
	h.node0_insert_emissions.assign(hmm->ins[0], hmm->ins[0] + K);
	h.node0_transitions = Transitions(hmm->t[0]);
	if (hmm->flags & p7H_COMPO) {
		h.composition.emplace(hmm->compo, hmm->compo + K);
	}
	// The per-node lines hold node k at [k]; [0] is a blank, or 0 in the map.
	if (hmm->flags & p7H_MAP) {
		h.alignment_map.emplace(hmm->map + 1, hmm->map + M + 1);
	}
	if (hmm->flags & p7H_RF) {
		h.reference_annotation = hmm->rf + 1;
	}
	if (hmm->flags & p7H_MMASK) {
		h.model_mask = hmm->mm + 1;
	}
	if (hmm->flags & p7H_CS) {
		h.consensus_structure = hmm->cs + 1;
	}
	return h;
}

namespace detail {
void ThrowIfReadFailed(int status, bool have_model, const char *errbuf, int64_t line) {
	// Taken whatever the outcome, so it cannot be blamed on a later read.
	const int code = exception_code;
	std::string exception = TakeExceptionMessage();
	if (status == eslEMEM || code == eslEMEM) {
		throw std::bad_alloc();
	}
	if (status == eslOK) {
		// HMMER's parser ignores what some calls it makes return (p7_hmm_SetName,
		// SetAccession, SetDescription), so a read can succeed without the field
		// such a call failed to set. The exception it raised says so. No read of a
		// valid model raises one: Easel's default handler would abort.
		if (!exception.empty()) {
			throw ProfileParseError(WithoutTrailingWhitespace(exception), line);
		}
		if (have_model) {
			return;
		}
		throw ProfileParseError("HMMER reported success but returned no model", line);
	}
	// The parser's own message says where in the model it stopped; an
	// exception's comes from a function the parser called.
	if (errbuf && *errbuf) {
		throw ProfileParseError(WithoutTrailingWhitespace(errbuf), line);
	}
	// The record ended before the header did. HMMER takes that as the end of
	// the file, with no message.
	if (status == eslEOF) {
		throw ProfileParseError("Premature end of data in the header: no HMM line", line);
	}
	if (!exception.empty()) {
		throw ProfileParseError(WithoutTrailingWhitespace(exception), line);
	}
	throw ProfileParseError("HMMER failed with status " + std::to_string(status) + " and no message", line);
}
} // namespace detail

} // namespace hmmer
} // namespace miint
