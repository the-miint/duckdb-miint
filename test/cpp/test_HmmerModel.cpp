#ifdef MIINT_HAS_HMMER
// miint::hmmer::BuildModel, which builds HMMER's model from a row in read_hmm's
// schema, checking the row first.
//
// A model built from the values read_hmm returns for a model file equals
// HMMER's own read of that file, in every field a search reads, for every model
// file in data/hmmer/. The checks run on a small model written here, whose
// probabilities are exact in binary, so that each sum is exact.
#include <catch2/catch_test_macros.hpp>

#include <cstdint>
#include <cstring>
#include <functional>
#include <iomanip>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#ifndef __EMSCRIPTEN__
#include <zlib.h>
#endif

#include "HmmerModel.hpp"
#include "HmmerProfile.hpp"

extern "C" {
#include "hmmer.h"
}

using miint::hmmer::BuildModel;
using miint::hmmer::FloatList;
using miint::hmmer::FloatLists;
using miint::hmmer::Initialize;
using miint::hmmer::Model;
using miint::hmmer::ModelRow;
using miint::hmmer::ModelRowError;
using miint::hmmer::TransitionsRow;

namespace {

constexpr float INF = std::numeric_limits<float>::infinity();
constexpr float NOT_A_NUMBER = std::numeric_limits<float>::quiet_NaN();

TransitionsRow Transitions(float mm, float mi, float md, float im, float ii, float dm, float dd) {
	TransitionsRow t;
	t.mm = mm;
	t.mi = mi;
	t.md = md;
	t.im = im;
	t.ii = ii;
	t.dm = dm;
	t.dd = dd;
	return t;
}

// A valid DNA model of three nodes, with every column a search reads set.
ModelRow ValidRow() {
	ModelRow row;
	row.hmm_name = "toy";
	row.hmm_accession = "TOY00001.1";
	row.hmm_length = 3;
	row.alphabet = "DNA";
	row.gathering_threshold_sequence = 25.5f;
	row.gathering_threshold_domain = 20.25f;
	row.trusted_cutoff_sequence = 30.5f;
	row.trusted_cutoff_domain = 25.25f;
	row.noise_cutoff_sequence = 15.5f;
	row.noise_cutoff_domain = 10.25f;
	row.consensus = "acG";
	row.msv_mu = -8.5f;
	row.msv_lambda = 0.75f;
	row.viterbi_mu = -9.25f;
	row.viterbi_lambda = 0.6875f;
	row.forward_tau = -3.5f;
	row.forward_lambda = 0.625f;
	row.match_emissions = FloatLists {FloatList {0.5f, 0.25f, 0.125f, 0.125f}, FloatList {0.125f, 0.5f, 0.25f, 0.125f},
	                                  FloatList {0.125f, 0.125f, 0.5f, 0.25f}};
	row.insert_emissions = FloatLists {FloatList {0.25f, 0.25f, 0.25f, 0.25f}, FloatList {0.375f, 0.125f, 0.25f, 0.25f},
	                                   FloatList {0.125f, 0.375f, 0.25f, 0.25f}};
	row.transitions =
	    std::vector<std::optional<TransitionsRow>> {Transitions(0.75f, 0.125f, 0.125f, 0.5f, 0.5f, 0.75f, 0.25f),
	                                                Transitions(0.625f, 0.25f, 0.125f, 0.375f, 0.625f, 0.5f, 0.5f),
	                                                Transitions(0.875f, 0.125f, 0.0f, 0.25f, 0.75f, 1.0f, 0.0f)};
	row.node0_insert_emissions = FloatList {0.25f, 0.25f, 0.375f, 0.125f};
	row.node0_transitions = Transitions(0.875f, 0.0625f, 0.0625f, 0.5f, 0.5f, 1.0f, 0.0f);
	row.composition = FloatList {0.3125f, 0.1875f, 0.25f, 0.25f};
	row.model_mask = "-m-";
	return row;
}

// ValidRow() with one change.
ModelRow Changed(const std::function<void(ModelRow &)> &change) {
	ModelRow row = ValidRow();
	change(row);
	return row;
}

// Building <row> fails a check, with <message>.
void ExpectRowError(const ModelRow &row, const std::string &message) {
	try {
		BuildModel(row);
	} catch (const ModelRowError &e) {
		CHECK(std::string(e.what()) == message);
		return;
	} catch (const std::exception &e) {
		FAIL_CHECK("expected ModelRowError \"" << message << "\", got: " << e.what());
		return;
	}
	FAIL_CHECK("no ModelRowError was thrown; expected \"" << message << "\"");
}

// A list's values, node after node; every element must be present.
std::vector<float> Flat(const FloatList &list) {
	std::vector<float> values;
	for (const auto &value : list) {
		REQUIRE(value.has_value());
		values.push_back(*value);
	}
	return values;
}
std::vector<float> Flat(const FloatLists &lists) {
	std::vector<float> values;
	for (const auto &list : lists) {
		REQUIRE(list.has_value());
		const std::vector<float> node = Flat(*list);
		values.insert(values.end(), node.begin(), node.end());
	}
	return values;
}
std::vector<float> Flat(const TransitionsRow &t) {
	return {*t.mm, *t.mi, *t.md, *t.im, *t.ii, *t.dm, *t.dd};
}
std::vector<float> Flat(const std::vector<std::optional<TransitionsRow>> &nodes) {
	std::vector<float> values;
	for (const auto &node : nodes) {
		REQUIRE(node.has_value());
		const std::vector<float> t = Flat(*node);
		values.insert(values.end(), t.begin(), t.end());
	}
	return values;
}

// HMMER's rows <first>..<last> of a [node][value] array, node after node.
std::vector<float> Nodes(float *const *rows, int first, int last, int values) {
	std::vector<float> flat;
	for (int k = first; k <= last; k++) {
		flat.insert(flat.end(), rows[k], rows[k] + values);
	}
	return flat;
}

// The flags of the fields a row carries: BuildModel sets no other.
constexpr int CARRIED_FLAGS = p7H_ACC | p7H_CONS | p7H_STATS | p7H_GA | p7H_TC | p7H_NC | p7H_COMPO | p7H_MMASK;

// The fields no row carries hold what p7_hmm_Create() gives them.
void CheckFieldsNotCarried(const P7_HMM &hmm) {
	CHECK(hmm.desc == nullptr);
	CHECK(hmm.rf == nullptr);
	CHECK(hmm.cs == nullptr);
	CHECK(hmm.ca == nullptr);
	CHECK(hmm.comlog == nullptr);
	CHECK(hmm.ctime == nullptr);
	CHECK(hmm.map == nullptr);
	CHECK(hmm.nseq == -1);
	CHECK(hmm.eff_nseq == -1.0f);
	CHECK(hmm.max_length == -1);
	CHECK(hmm.checksum == 0);
	CHECK(hmm.offset == 0);
}

// The model passes HMMER's own check, at the tolerance HMMER's tests give it.
void CheckHmmerValidates(const P7_HMM &hmm) {
	char errbuf[eslERRBUFSIZE] = "";
	CHECK(p7_hmm_Validate(const_cast<P7_HMM *>(&hmm), errbuf, 0.0001f) == eslOK);
	CHECK(std::string(errbuf) == "");
}

#ifndef __EMSCRIPTEN__
std::string Describe(float value) {
	std::ostringstream text;
	text << std::setprecision(9) << value;
	return text.str();
}

std::string Describe(const char *text) {
	return text ? "'" + std::string(text) + "'" : "NULL";
}

// "" when <n> values from <built> equal those from <expected>; otherwise the
// first that differs.
std::string Difference(const std::string &field, const float *built, const float *expected, int n) {
	for (int i = 0; i < n; i++) {
		if (built[i] != expected[i]) {
			return field + "[" + std::to_string(i) + "]: " + Describe(built[i]) + ", expected " + Describe(expected[i]);
		}
	}
	return "";
}

std::string Difference(const std::string &field, const char *built, const char *expected) {
	if ((built == nullptr) != (expected == nullptr) || (built && std::strcmp(built, expected) != 0)) {
		return field + ": " + Describe(built) + ", expected " + Describe(expected);
	}
	return "";
}

// "" when <built> equals <expected> in every field a row carries, value for
// value, mat[0] included; otherwise the first field that differs, so that a
// failure names one value instead of printing thousands.
std::string ModelDifference(const P7_HMM &built, const P7_HMM &expected) {
	if (built.M != expected.M) {
		return "M: " + std::to_string(built.M) + ", expected " + std::to_string(expected.M);
	}
	if (built.abc->type != expected.abc->type) {
		return "alphabet: " + std::string(esl_abc_DecodeType(built.abc->type)) + ", expected " +
		       esl_abc_DecodeType(expected.abc->type);
	}
	if (built.flags != (expected.flags & CARRIED_FLAGS)) {
		return "flags: " + std::to_string(built.flags) + ", expected " + std::to_string(expected.flags & CARRIED_FLAGS);
	}
	const int K = expected.abc->K;
	std::string difference;
	for (int k = 0; k <= expected.M; k++) {
		const std::string node = "[" + std::to_string(k) + "]";
		if (!(difference = Difference("mat" + node, built.mat[k], expected.mat[k], K)).empty() ||
		    !(difference = Difference("ins" + node, built.ins[k], expected.ins[k], K)).empty() ||
		    !(difference = Difference("t" + node, built.t[k], expected.t[k], p7H_NTRANSITIONS)).empty()) {
			return difference;
		}
	}
	if (!(difference = Difference("name", built.name, expected.name)).empty() ||
	    !(difference = Difference("acc", built.acc, expected.acc)).empty() ||
	    !(difference = Difference("consensus", built.consensus, expected.consensus)).empty() ||
	    !(difference = Difference("mm", built.mm, expected.mm)).empty() ||
	    !(difference = Difference("evparam", built.evparam, expected.evparam, p7_NEVPARAM)).empty() ||
	    !(difference = Difference("cutoff", built.cutoff, expected.cutoff, p7_NCUTOFFS)).empty() ||
	    !(difference = Difference("compo", built.compo, expected.compo, K)).empty()) {
		return difference;
	}
	return "";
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

// HMMER's own read of one record, with the consensus computed where the model
// has none, as ParseProfile computes it: what a model built from read_hmm's
// values must equal.
class HmmerRead {
public:
	explicit HmmerRead(const std::string &record) {
		P7_HMMFILE *opened = nullptr;
		REQUIRE(p7_hmmfile_OpenBuffer(record.data(), static_cast<int>(record.size()), &opened) == eslOK);
		hfp.reset(opened);
		ESL_ALPHABET *abc_read = nullptr;
		P7_HMM *hmm_read = nullptr;
		const int status = p7_hmmfile_Read(hfp.get(), &abc_read, &hmm_read);
		abc.reset(abc_read);
		hmm.reset(hmm_read);
		REQUIRE(status == eslOK);
		if (!(hmm->flags & p7H_CONS)) {
			REQUIRE(p7_hmm_SetConsensus(hmm.get(), nullptr) == eslOK);
		}
	}
	const P7_HMM &Model() const {
		return *hmm;
	}

private:
	std::unique_ptr<P7_HMMFILE, HmmFileCloser> hfp;
	std::unique_ptr<ESL_ALPHABET, AlphabetDestroyer> abc; // the model borrows it: declared first, destroyed last
	std::unique_ptr<P7_HMM, ModelDestroyer> hmm;
};

// The row read_hmm returns for <h>: its values, with each list of nodes nested
// by node.
ModelRow RowOf(const miint::hmmer::ProfileHmm &h) {
	const auto K = static_cast<size_t>(h.alphabet_size);
	const auto nodes = [K](const std::vector<float> &flat) {
		FloatLists lists;
		for (size_t at = 0; at < flat.size(); at += K) {
			lists.emplace_back(FloatList(flat.begin() + at, flat.begin() + at + K));
		}
		return lists;
	};
	const auto transitions = [](const miint::hmmer::NodeTransitions &n) {
		return Transitions(n.mm, n.mi, n.md, n.im, n.ii, n.dm, n.dd);
	};
	ModelRow row;
	row.hmm_name = h.name;
	row.hmm_accession = h.accession;
	row.hmm_length = h.length;
	row.alphabet = h.alphabet;
	row.gathering_threshold_sequence = h.gathering_threshold_sequence;
	row.gathering_threshold_domain = h.gathering_threshold_domain;
	row.trusted_cutoff_sequence = h.trusted_cutoff_sequence;
	row.trusted_cutoff_domain = h.trusted_cutoff_domain;
	row.noise_cutoff_sequence = h.noise_cutoff_sequence;
	row.noise_cutoff_domain = h.noise_cutoff_domain;
	row.consensus = h.consensus;
	row.msv_mu = h.msv_mu;
	row.msv_lambda = h.msv_lambda;
	row.viterbi_mu = h.viterbi_mu;
	row.viterbi_lambda = h.viterbi_lambda;
	row.forward_tau = h.forward_tau;
	row.forward_lambda = h.forward_lambda;
	row.match_emissions = nodes(h.match_emissions);
	row.insert_emissions = nodes(h.insert_emissions);
	std::vector<std::optional<TransitionsRow>> node_transitions;
	for (const auto &n : h.transitions) {
		node_transitions.emplace_back(transitions(n));
	}
	row.transitions = std::move(node_transitions);
	row.node0_insert_emissions = FloatList(h.node0_insert_emissions.begin(), h.node0_insert_emissions.end());
	row.node0_transitions = transitions(h.node0_transitions);
	if (h.composition) {
		row.composition = FloatList(h.composition->begin(), h.composition->end());
	}
	row.model_mask = h.model_mask;
	return row;
}

// The whole of a file, gzipped or not: zlib reads both. gzread returns what it
// could of a file cut short, and gzclose then fails, so its result is checked.
std::string ReadFile(const std::string &path) {
	gzFile in = gzopen(path.c_str(), "rb");
	REQUIRE(in != nullptr);
	std::string text;
	char buffer[1 << 16];
	int read;
	while ((read = gzread(in, buffer, sizeof(buffer))) > 0) {
		text.append(buffer, static_cast<size_t>(read));
	}
	const int closed = gzclose(in);
	REQUIRE(read == 0);
	REQUIRE(closed == Z_OK);
	return text;
}

// A file split at its // lines: each model with the lines before it, through
// its //. Text after the last // is dropped.
std::vector<std::string> Records(const std::string &text) {
	std::vector<std::string> records;
	size_t start = 0;
	size_t at = 0;
	while (at < text.size()) {
		size_t end = text.find('\n', at);
		end = end == std::string::npos ? text.size() : end + 1;
		if (miint::hmmer::IsModelEnd(miint::hmmer::FirstWord(std::string_view(text).substr(at, end - at)))) {
			records.push_back(text.substr(start, end - start));
			start = end;
		}
		at = end;
	}
	return records;
}
#endif

} // namespace

TEST_CASE("HMMER model - a row builds HMMER's model, holding the row's values", "[hmmer]") {
	Initialize();
	const ModelRow row = ValidRow();
	const Model model = BuildModel(row);
	const P7_HMM &hmm = model.Hmm();

	CHECK(hmm.M == 3);
	CHECK(hmm.abc->type == eslDNA);
	CHECK(std::string(hmm.name) == "toy");
	REQUIRE(hmm.acc != nullptr);
	CHECK(std::string(hmm.acc) == "TOY00001.1");
	CHECK(hmm.flags == CARRIED_FLAGS);

	// mat[0] is p7_hmm_CreateBody()'s convention; ins[0] and t[0] are node 0's.
	CHECK(Nodes(hmm.mat, 0, 0, 4) == std::vector<float> {1.0f, 0.0f, 0.0f, 0.0f});
	CHECK(Nodes(hmm.mat, 1, 3, 4) == Flat(*row.match_emissions));
	CHECK(Nodes(hmm.ins, 0, 0, 4) == Flat(*row.node0_insert_emissions));
	CHECK(Nodes(hmm.ins, 1, 3, 4) == Flat(*row.insert_emissions));
	CHECK(Nodes(hmm.t, 0, 0, p7H_NTRANSITIONS) == Flat(*row.node0_transitions));
	CHECK(Nodes(hmm.t, 1, 3, p7H_NTRANSITIONS) == Flat(*row.transitions));

	// The per-node lines hold a blank at [0], as HMMER's do.
	REQUIRE(hmm.consensus != nullptr);
	CHECK(std::string(hmm.consensus) == " acG");
	REQUIRE(hmm.mm != nullptr);
	CHECK(std::string(hmm.mm) == " -m-");

	CHECK(hmm.evparam[p7_MMU] == -8.5f);
	CHECK(hmm.evparam[p7_MLAMBDA] == 0.75f);
	CHECK(hmm.evparam[p7_VMU] == -9.25f);
	CHECK(hmm.evparam[p7_VLAMBDA] == 0.6875f);
	CHECK(hmm.evparam[p7_FTAU] == -3.5f);
	CHECK(hmm.evparam[p7_FLAMBDA] == 0.625f);
	CHECK(hmm.cutoff[p7_GA1] == 25.5f);
	CHECK(hmm.cutoff[p7_GA2] == 20.25f);
	CHECK(hmm.cutoff[p7_TC1] == 30.5f);
	CHECK(hmm.cutoff[p7_TC2] == 25.25f);
	CHECK(hmm.cutoff[p7_NC1] == 15.5f);
	CHECK(hmm.cutoff[p7_NC2] == 10.25f);
	CHECK(std::vector<float>(hmm.compo, hmm.compo + 4) == Flat(*row.composition));

	CheckFieldsNotCarried(hmm);
	CheckHmmerValidates(hmm);
}

// As HMMER reads a file without the field: no flag, and p7_hmm_Create()'s
// value.
TEST_CASE("HMMER model - the optional columns NULL: the model has no such field", "[hmmer]") {
	Initialize();
	const Model model = BuildModel(Changed([](ModelRow &r) {
		r.hmm_accession.reset();
		r.gathering_threshold_sequence.reset();
		r.gathering_threshold_domain.reset();
		r.trusted_cutoff_sequence.reset();
		r.trusted_cutoff_domain.reset();
		r.noise_cutoff_sequence.reset();
		r.noise_cutoff_domain.reset();
		r.composition.reset();
		r.model_mask.reset();
	}));
	const P7_HMM &hmm = model.Hmm();
	CHECK(hmm.flags == (p7H_CONS | p7H_STATS));
	CHECK(hmm.acc == nullptr);
	CHECK(hmm.mm == nullptr);
	for (int i = 0; i < p7_NCUTOFFS; i++) {
		CHECK(hmm.cutoff[i] == p7_CUTOFF_UNSET);
	}
	// Not p7_COMPO_UNSET: p7_hmm_CreateBody() zeroes the composition
	// (p7_hmm_Zero()), and HMMER's reader leaves it so for a file without COMPO.
	for (int x = 0; x < p7_MAXABET; x++) {
		CHECK(hmm.compo[x] == 0.0f);
	}
	CheckFieldsNotCarried(hmm);
	CheckHmmerValidates(hmm);
}

TEST_CASE("HMMER model - one cutoff pair NULL: the others are kept", "[hmmer]") {
	Initialize();
	const Model model = BuildModel(Changed([](ModelRow &r) {
		r.trusted_cutoff_sequence.reset();
		r.trusted_cutoff_domain.reset();
	}));
	const P7_HMM &hmm = model.Hmm();
	CHECK(hmm.flags == (CARRIED_FLAGS & ~p7H_TC));
	CHECK(hmm.cutoff[p7_GA1] == 25.5f);
	CHECK(hmm.cutoff[p7_GA2] == 20.25f);
	CHECK(hmm.cutoff[p7_TC1] == p7_CUTOFF_UNSET);
	CHECK(hmm.cutoff[p7_TC2] == p7_CUTOFF_UNSET);
	CHECK(hmm.cutoff[p7_NC1] == 15.5f);
	CHECK(hmm.cutoff[p7_NC2] == 10.25f);
}

// A sum is checked as HMMER checks it, and the values are kept as given, not
// renormalized: HMMER's reader keeps a file's.
TEST_CASE("HMMER model - a distribution within 0.0001 of 1 builds, unchanged", "[hmmer]") {
	Initialize();
	const Model model = BuildModel(Changed([](ModelRow &r) {
		(*r.match_emissions)[1] = FloatList {0.125f, 0.5f, 0.25f, 0.12505f};
	}));
	CHECK(Nodes(model.Hmm().mat, 2, 2, 4) == std::vector<float> {0.125f, 0.5f, 0.25f, 0.12505f});
}

// As HMMER reads ALPH: any case.
TEST_CASE("HMMER model - the alphabet is named as HMMER names it", "[hmmer]") {
	Initialize();
	for (const char *name : {"DNA", "dna", "Dna"}) {
		INFO(name);
		CHECK(BuildModel(Changed([name](ModelRow &r) { r.alphabet = name; })).Hmm().abc->type == eslDNA);
	}
	CHECK(BuildModel(Changed([](ModelRow &r) { r.alphabet = "RNA"; })).Hmm().abc->type == eslRNA);

	// The alphabet sets the number of values per node.
	ExpectRowError(Changed([](ModelRow &r) { r.alphabet = "amino"; }),
	               "Model 'toy': match_emissions[1] has 4 values; alphabet amino has 20 residues");

	// HMMER's reader refuses these too: 'custom' names an alphabet HMMER can't
	// create without its symbols.
	for (const char *name : {"protein", "custom", ""}) {
		ExpectRowError(Changed([name](ModelRow &r) { r.alphabet = name; }),
		               "Model 'toy': alphabet is '" + std::string(name) +
		                   "', not one HMMER reads (amino, DNA, RNA, coins or dice)");
	}
}

TEST_CASE("HMMER model - a NULL in a required column is an error naming it", "[hmmer]") {
	Initialize();
	ExpectRowError(Changed([](ModelRow &r) { r.hmm_name.reset(); }), "A model's hmm_name is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.hmm_length.reset(); }), "Model 'toy': hmm_length is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.alphabet.reset(); }), "Model 'toy': alphabet is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.consensus.reset(); }), "Model 'toy': consensus is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.match_emissions.reset(); }), "Model 'toy': match_emissions is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.insert_emissions.reset(); }), "Model 'toy': insert_emissions is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.transitions.reset(); }), "Model 'toy': transitions is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.node0_insert_emissions.reset(); }),
	               "Model 'toy': node0_insert_emissions is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.node0_transitions.reset(); }), "Model 'toy': node0_transitions is NULL");
}

// A model without statistics never reports a hit, where HMMER's CLI reads it
// without complaint: a search refuses it.
TEST_CASE("HMMER model - NULL statistics are an error naming the column", "[hmmer]") {
	Initialize();
	ExpectRowError(Changed([](ModelRow &r) { r.msv_mu.reset(); }), "Model 'toy': msv_mu is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.msv_lambda.reset(); }), "Model 'toy': msv_lambda is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.viterbi_mu.reset(); }), "Model 'toy': viterbi_mu is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.viterbi_lambda.reset(); }), "Model 'toy': viterbi_lambda is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.forward_tau.reset(); }), "Model 'toy': forward_tau is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.forward_lambda.reset(); }), "Model 'toy': forward_lambda is NULL");
}

TEST_CASE("HMMER model - a NULL inside a list is an error naming its place", "[hmmer]") {
	Initialize();
	ExpectRowError(Changed([](ModelRow &r) { (*r.match_emissions)[1].reset(); }),
	               "Model 'toy': match_emissions[2] is NULL");
	ExpectRowError(Changed([](ModelRow &r) { (*(*r.match_emissions)[1])[2].reset(); }),
	               "Model 'toy': match_emissions[2][3] is NULL");
	ExpectRowError(Changed([](ModelRow &r) { (*(*r.insert_emissions)[0])[0].reset(); }),
	               "Model 'toy': insert_emissions[1][1] is NULL");
	ExpectRowError(Changed([](ModelRow &r) { (*r.transitions)[1].reset(); }), "Model 'toy': transitions[2] is NULL");
	ExpectRowError(Changed([](ModelRow &r) { (*r.transitions)[1]->ii.reset(); }),
	               "Model 'toy': transitions[2].ii is NULL");
	ExpectRowError(Changed([](ModelRow &r) { (*r.node0_insert_emissions)[3].reset(); }),
	               "Model 'toy': node0_insert_emissions[4] is NULL");
	ExpectRowError(Changed([](ModelRow &r) { r.node0_transitions->dm.reset(); }),
	               "Model 'toy': node0_transitions.dm is NULL");
	ExpectRowError(Changed([](ModelRow &r) { (*r.composition)[1].reset(); }), "Model 'toy': composition[2] is NULL");
}

TEST_CASE("HMMER model - hmm_length outside 1 to HMMER's limit is an error", "[hmmer]") {
	Initialize();
	ExpectRowError(Changed([](ModelRow &r) { r.hmm_length = 0; }), "Model 'toy': hmm_length is 0, not in 1..100000");
	ExpectRowError(Changed([](ModelRow &r) { r.hmm_length = -3; }), "Model 'toy': hmm_length is -3, not in 1..100000");
	ExpectRowError(Changed([](ModelRow &r) { r.hmm_length = 100001; }),
	               "Model 'toy': hmm_length is 100001, not in 1..100000");
	ExpectRowError(Changed([](ModelRow &r) { r.hmm_length = int64_t(1) << 32; }),
	               "Model 'toy': hmm_length is 4294967296, not in 1..100000");
}

TEST_CASE("HMMER model - a list of the wrong length is an error naming it", "[hmmer]") {
	Initialize();
	// Nodes: hmm_length of them.
	ExpectRowError(Changed([](ModelRow &r) { r.match_emissions->pop_back(); }),
	               "Model 'toy': match_emissions has 2 nodes; hmm_length is 3");
	ExpectRowError(Changed([](ModelRow &r) { r.match_emissions->push_back(r.match_emissions->back()); }),
	               "Model 'toy': match_emissions has 4 nodes; hmm_length is 3");
	ExpectRowError(Changed([](ModelRow &r) { r.insert_emissions->pop_back(); }),
	               "Model 'toy': insert_emissions has 2 nodes; hmm_length is 3");
	ExpectRowError(Changed([](ModelRow &r) { r.transitions->pop_back(); }),
	               "Model 'toy': transitions has 2 nodes; hmm_length is 3");
	ExpectRowError(Changed([](ModelRow &r) { r.consensus = "ac"; }),
	               "Model 'toy': consensus has 2 characters; hmm_length is 3");
	ExpectRowError(Changed([](ModelRow &r) { r.model_mask = "-m--"; }),
	               "Model 'toy': model_mask has 4 characters; hmm_length is 3");

	// Values per node: one per residue.
	ExpectRowError(Changed([](ModelRow &r) { (*r.match_emissions)[1]->pop_back(); }),
	               "Model 'toy': match_emissions[2] has 3 values; alphabet DNA has 4 residues");
	ExpectRowError(Changed([](ModelRow &r) { (*r.match_emissions)[1]->push_back(0.0f); }),
	               "Model 'toy': match_emissions[2] has 5 values; alphabet DNA has 4 residues");
	ExpectRowError(Changed([](ModelRow &r) { (*r.insert_emissions)[2]->pop_back(); }),
	               "Model 'toy': insert_emissions[3] has 3 values; alphabet DNA has 4 residues");
	ExpectRowError(Changed([](ModelRow &r) { r.node0_insert_emissions->pop_back(); }),
	               "Model 'toy': node0_insert_emissions has 3 values; alphabet DNA has 4 residues");
	ExpectRowError(Changed([](ModelRow &r) { r.composition->push_back(0.0f); }),
	               "Model 'toy': composition has 5 values; alphabet DNA has 4 residues");
}

TEST_CASE("HMMER model - a probability outside [0, 1] is an error naming it", "[hmmer]") {
	Initialize();
	// Each node still sums to 1: the value alone is wrong.
	ExpectRowError(Changed([](ModelRow &r) {
		               (*r.match_emissions)[0] = FloatList {1.25f, -0.25f, 0.0f, 0.0f};
	               }),
	               "Model 'toy': match_emissions[1][1] is 1.25, not a probability in [0, 1]");
	ExpectRowError(Changed([](ModelRow &r) {
		               (*r.match_emissions)[0] = FloatList {-0.25f, 1.25f, 0.0f, 0.0f};
	               }),
	               "Model 'toy': match_emissions[1][1] is -0.25, not a probability in [0, 1]");
	// HMMER's own check lets NaN through: every comparison with it is false.
	ExpectRowError(Changed([](ModelRow &r) { (*(*r.match_emissions)[2])[3] = NOT_A_NUMBER; }),
	               "Model 'toy': match_emissions[3][4] is nan, not a probability in [0, 1]");
	ExpectRowError(Changed([](ModelRow &r) { (*(*r.insert_emissions)[1])[0] = INF; }),
	               "Model 'toy': insert_emissions[2][1] is inf, not a probability in [0, 1]");
	ExpectRowError(Changed([](ModelRow &r) {
		               (*r.transitions)[0] = Transitions(1.25f, -0.125f, -0.125f, 0.5f, 0.5f, 0.75f, 0.25f);
	               }),
	               "Model 'toy': transitions[1].mm is 1.25, not a probability in [0, 1]");
	ExpectRowError(Changed([](ModelRow &r) { (*r.transitions)[1]->dd = NOT_A_NUMBER; }),
	               "Model 'toy': transitions[2].dd is nan, not a probability in [0, 1]");
	ExpectRowError(Changed([](ModelRow &r) {
		               r.node0_insert_emissions = FloatList {0.25f, 0.25f, 1.5f, -1.0f};
	               }),
	               "Model 'toy': node0_insert_emissions[3] is 1.5, not a probability in [0, 1]");
	ExpectRowError(Changed([](ModelRow &r) {
		               r.node0_transitions->im = -0.5f;
		               r.node0_transitions->ii = 1.5f;
	               }),
	               "Model 'toy': node0_transitions.im is -0.5, not a probability in [0, 1]");
	ExpectRowError(Changed([](ModelRow &r) {
		               r.composition = FloatList {0.5f, 0.5f, 1.25f, -1.25f};
	               }),
	               "Model 'toy': composition[3] is 1.25, not a probability in [0, 1]");
}

TEST_CASE("HMMER model - a distribution off 1 by more than 0.0001 is an error naming it", "[hmmer]") {
	Initialize();
	ExpectRowError(Changed([](ModelRow &r) {
		               (*r.match_emissions)[1] = FloatList {0.125f, 0.5f, 0.25f, 0.25f};
	               }),
	               "Model 'toy': match_emissions[2] sums to 1.125, not 1 within 0.0001");
	ExpectRowError(Changed([](ModelRow &r) {
		               (*r.match_emissions)[1] = FloatList {0.125f, 0.5f, 0.25f, 0.1248f};
	               }),
	               "Model 'toy': match_emissions[2] sums to 0.9998, not 1 within 0.0001");
	ExpectRowError(Changed([](ModelRow &r) {
		               (*r.insert_emissions)[2] = FloatList {0.125f, 0.25f, 0.25f, 0.25f};
	               }),
	               "Model 'toy': insert_emissions[3] sums to 0.875, not 1 within 0.0001");
	ExpectRowError(Changed([](ModelRow &r) { (*r.transitions)[1]->mm = 0.75f; }),
	               "Model 'toy': transitions[2] mm + mi + md sums to 1.125, not 1 within 0.0001");
	ExpectRowError(Changed([](ModelRow &r) { (*r.transitions)[1]->ii = 0.5f; }),
	               "Model 'toy': transitions[2] im + ii sums to 0.875, not 1 within 0.0001");
	ExpectRowError(Changed([](ModelRow &r) { (*r.transitions)[0]->dd = 0.5f; }),
	               "Model 'toy': transitions[1] dm + dd sums to 1.25, not 1 within 0.0001");
	ExpectRowError(Changed([](ModelRow &r) { r.node0_transitions->mi = 0.125f; }),
	               "Model 'toy': node0_transitions mm + mi + md sums to 1.0625, not 1 within 0.0001");
	ExpectRowError(Changed([](ModelRow &r) { r.node0_transitions->im = 0.25f; }),
	               "Model 'toy': node0_transitions im + ii sums to 0.75, not 1 within 0.0001");
	ExpectRowError(Changed([](ModelRow &r) { r.node0_transitions->dd = 0.5f; }),
	               "Model 'toy': node0_transitions dm + dd sums to 1.5, not 1 within 0.0001");
	ExpectRowError(Changed([](ModelRow &r) { (*r.node0_insert_emissions)[0] = 0.5f; }),
	               "Model 'toy': node0_insert_emissions sums to 1.25, not 1 within 0.0001");
	ExpectRowError(Changed([](ModelRow &r) { (*r.composition)[0] = 0.25f; }),
	               "Model 'toy': composition sums to 0.9375, not 1 within 0.0001");
}

// As p7_hmm_Validate() requires, and as every HMMER3 file has it.
TEST_CASE("HMMER model - the last node's md, dm and dd are HMMER's", "[hmmer]") {
	Initialize();
	ExpectRowError(Changed([](ModelRow &r) {
		               (*r.transitions)[2] = Transitions(0.75f, 0.125f, 0.125f, 0.25f, 0.75f, 1.0f, 0.0f);
	               }),
	               "Model 'toy': transitions[3].md is 0.125; at the last node, HMMER requires 0");
	ExpectRowError(Changed([](ModelRow &r) {
		               (*r.transitions)[2] = Transitions(0.875f, 0.125f, 0.0f, 0.25f, 0.75f, 0.75f, 0.25f);
	               }),
	               "Model 'toy': transitions[3].dm is 0.75; at the last node, HMMER requires 1");
}

TEST_CASE("HMMER model - statistics and cutoffs are finite, and each lambda positive", "[hmmer]") {
	Initialize();
	ExpectRowError(Changed([](ModelRow &r) { r.msv_mu = INF; }), "Model 'toy': msv_mu is inf, not a finite number");
	ExpectRowError(Changed([](ModelRow &r) { r.forward_tau = -INF; }),
	               "Model 'toy': forward_tau is -inf, not a finite number");
	ExpectRowError(Changed([](ModelRow &r) { r.forward_lambda = NOT_A_NUMBER; }),
	               "Model 'toy': forward_lambda is nan, not a finite number");
	ExpectRowError(Changed([](ModelRow &r) { r.msv_lambda = -0.5f; }), "Model 'toy': msv_lambda is -0.5, not positive");
	ExpectRowError(Changed([](ModelRow &r) { r.viterbi_lambda = 0.0f; }),
	               "Model 'toy': viterbi_lambda is 0, not positive");
	ExpectRowError(Changed([](ModelRow &r) { r.gathering_threshold_sequence = INF; }),
	               "Model 'toy': gathering_threshold_sequence is inf, not a finite number");
	ExpectRowError(Changed([](ModelRow &r) { r.noise_cutoff_domain = NOT_A_NUMBER; }),
	               "Model 'toy': noise_cutoff_domain is nan, not a finite number");
}

// HMMER holds each cutoff as a pair, under one flag.
TEST_CASE("HMMER model - half a cutoff pair is an error naming the NULL one", "[hmmer]") {
	Initialize();
	ExpectRowError(Changed([](ModelRow &r) { r.gathering_threshold_domain.reset(); }),
	               "Model 'toy': gathering_threshold_domain is NULL and gathering_threshold_sequence is not; "
	               "HMMER's cutoffs come in pairs");
	ExpectRowError(Changed([](ModelRow &r) { r.trusted_cutoff_sequence.reset(); }),
	               "Model 'toy': trusted_cutoff_sequence is NULL and trusted_cutoff_domain is not; "
	               "HMMER's cutoffs come in pairs");
	ExpectRowError(Changed([](ModelRow &r) { r.noise_cutoff_domain.reset(); }),
	               "Model 'toy': noise_cutoff_domain is NULL and noise_cutoff_sequence is not; "
	               "HMMER's cutoffs come in pairs");
}

#ifndef __EMSCRIPTEN__
// read_hmm's values for every model of every model file in data/hmmer/, built
// back into a model, equal HMMER's own read of the file: the three HMMER3
// formats and the two HMMER2 files among them, amino, DNA and dice. The HMMER2
// models have no composition, so they show that a NULL composition gives what
// HMMER's reader leaves. The Emscripten test binary cannot open the source
// tree's files.
TEST_CASE("HMMER model - a model built from read_hmm's values equals HMMER's read of the file", "[hmmer]") {
	Initialize();
	const std::vector<std::pair<std::string, size_t>> files = {
	    {"data/hmmer/globins4.hmm.gz", 1}, {"data/hmmer/fn3.hmm.gz", 1},      {"data/hmmer/Pkinase.hmm.gz", 1},
	    {"data/hmmer/MADE1.hmm.gz", 1},    {"data/hmmer/example.hmm.gz", 2},  {"data/hmmer/XYPPX.hmm", 1},
	    {"data/hmmer/XYPPX.hmm.gz", 1},    {"data/hmmer/example.hmm2.gz", 2}, {"data/hmmer/ecori.hmm2", 1},
	    {"data/hmmer/dice.hmm", 1},
	};
	for (const auto &file : files) {
		INFO(file.first);
		const std::vector<std::string> records = Records(ReadFile(file.first));
		REQUIRE(records.size() == file.second);
		for (const auto &record : records) {
			const HmmerRead hmmer(record);
			INFO("model " << hmmer.Model().name);
			try {
				const Model model = BuildModel(RowOf(miint::hmmer::ParseProfile(record)));
				CHECK(ModelDifference(model.Hmm(), hmmer.Model()) == "");
				CheckFieldsNotCarried(model.Hmm());
				CheckHmmerValidates(model.Hmm());
			} catch (const std::exception &e) {
				FAIL_CHECK("BuildModel threw: " << e.what());
			}
		}
	}
}
#endif

#endif // MIINT_HAS_HMMER
