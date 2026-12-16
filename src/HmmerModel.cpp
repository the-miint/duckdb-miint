#include "HmmerModel.hpp"

#include <cmath>
#include <cstring>
#include <utility>

#include "HmmerInternal.hpp"

namespace miint {
namespace hmmer {

static_assert(std::size(TRANSITION_FIELDS) == p7H_NTRANSITIONS &&
                  TRANSITION_FIELDS[p7H_MM].value == &TransitionsRow::mm &&
                  TRANSITION_FIELDS[p7H_MI].value == &TransitionsRow::mi &&
                  TRANSITION_FIELDS[p7H_MD].value == &TransitionsRow::md &&
                  TRANSITION_FIELDS[p7H_IM].value == &TransitionsRow::im &&
                  TRANSITION_FIELDS[p7H_II].value == &TransitionsRow::ii &&
                  TRANSITION_FIELDS[p7H_DM].value == &TransitionsRow::dm &&
                  TRANSITION_FIELDS[p7H_DD].value == &TransitionsRow::dd,
              "TRANSITION_FIELDS is in HMMER's order");

namespace {

// The tolerance HMMER's own tests give p7_hmm_Validate().
constexpr float TOLERANCE = 0.0001f;

// Where a value is in a row: a column and, for a list of nodes, the node
// (1-based, as SQL indexes it; 0 for a column that isn't one). Spelled out only
// for a message, so that checking a value builds no string.
struct Place {
	const char *column;
	int64_t node;

	std::string Text() const {
		return node == 0 ? std::string(column) : std::string(column) + "[" + std::to_string(node) + "]";
	}
};

// An alphabet, as a message names it.
struct Alphabet {
	const char *name; // Easel's: amino, DNA, RNA, coins, dice
	int K;            // its residues
};

// The checks of one row, each failing with a message that names the row's
// model.
class Checker {
public:
	explicit Checker(const std::string &model) : model(model) {
	}

	[[noreturn]] void Fail(const std::string &message) const {
		throw ModelRowError("Model '" + model + "': " + message);
	}

	template <typename T>
	const T &Required(const std::optional<T> &value, const Place &place) const {
		if (!value) {
			Fail(place.Text() + " is NULL");
		}
		return *value;
	}

	float Finite(const std::optional<float> &value, const char *column) const {
		const float x = Required(value, {column, 0});
		if (!std::isfinite(x)) {
			Fail(std::string(column) + " is " + Number(x) + ", not a finite number");
		}
		return x;
	}

	float Lambda(const std::optional<float> &value, const char *column) const {
		const float x = Finite(value, column);
		if (!(x > 0.0f)) {
			Fail(std::string(column) + " is " + Number(x) + ", not positive");
		}
		return x;
	}

	// A cutoff pair, both or neither: HMMER holds a pair under one flag.
	// Returns whether the row has it.
	bool CutoffPair(const std::optional<float> &first, const char *first_column, const std::optional<float> &second,
	                const char *second_column, float &first_to, float &second_to) const {
		if (!first && !second) {
			return false;
		}
		if (!first || !second) {
			Fail(std::string(first ? second_column : first_column) + " is NULL and " +
			     (first ? first_column : second_column) + " is not; HMMER's cutoffs come in pairs");
		}
		first_to = Finite(first, first_column);
		second_to = Finite(second, second_column);
		return true;
	}

	// A per-node line: one character per node, written as HMMER holds it, with
	// a blank at [0] and the nodes at [1..M]. <to> holds M + 2 characters.
	void NodeLine(const std::string &line, int M, const char *column, char *to) const {
		if (line.size() != static_cast<size_t>(M)) {
			Fail(std::string(column) + " has " + std::to_string(line.size()) + " characters; hmm_length is " +
			     std::to_string(M));
		}
		to[0] = ' ';
		std::memcpy(to + 1, line.data(), line.size());
		to[M + 1] = '\0';
	}

	// One list of K probabilities that sums to 1, copied to <to>.
	void Distribution(const FloatList &list, const Place &place, const Alphabet &alphabet, float *to) const {
		if (list.size() != static_cast<size_t>(alphabet.K)) {
			Fail(place.Text() + " has " + std::to_string(list.size()) + " values; alphabet " + alphabet.name + " has " +
			     std::to_string(alphabet.K) + " residues");
		}
		for (size_t i = 0; i < list.size(); i++) {
			if (!list[i]) {
				Fail(place.Text() + "[" + std::to_string(i + 1) + "] is NULL");
			}
			const float p = *list[i];
			if (!IsProbability(p)) {
				Fail(place.Text() + "[" + std::to_string(i + 1) + "] is " + Number(p) +
				     ", not a probability in [0, 1]");
			}
			to[i] = p;
		}
		SumsToOne(to, alphabet.K, place, "");
	}

	// A list of M nodes, each a distribution, copied to HMMER's rows 1..M.
	void Nodes(const std::optional<FloatLists> &column, const char *name, int M, const Alphabet &alphabet,
	           float *const *rows) const {
		const FloatLists &nodes = Required(column, {name, 0});
		CheckNodeCount(nodes.size(), name, M);
		for (int k = 1; k <= M; k++) {
			const Place place {name, k};
			Distribution(Required(nodes[k - 1], place), place, alphabet, rows[k]);
		}
	}

	// One node's transitions, copied to HMMER's t[k][0..6]: each a probability,
	// and each of the three groups summing to 1.
	void NodeTransitions(const TransitionsRow &row, const Place &place, float *t) const {
		for (int i = 0; i < p7H_NTRANSITIONS; i++) {
			t[i] = Transition(row.*TRANSITION_FIELDS[i].value, place, TRANSITION_FIELDS[i].name);
		}
		SumsToOne(t + p7H_MM, p7H_NTMAT, place, " mm + mi + md");
		SumsToOne(t + p7H_IM, p7H_NTINS, place, " im + ii");
		SumsToOne(t + p7H_DM, p7H_NTDEL, place, " dm + dd");
	}

	// The transitions of nodes 1..M, copied to HMMER's t[1..M]. The last node
	// has no next node: md and dd are 0 and dm is 1, as p7_hmm_Validate()
	// requires.
	void Transitions(const std::optional<std::vector<std::optional<TransitionsRow>>> &column, int M,
	                 float *const *t) const {
		const auto &nodes = Required(column, {"transitions", 0});
		CheckNodeCount(nodes.size(), "transitions", M);
		for (int k = 1; k <= M; k++) {
			const Place place {"transitions", k};
			NodeTransitions(Required(nodes[k - 1], place), place, t[k]);
		}
		const Place last {"transitions", M};
		LastNodeValue(t[M][p7H_MD], 0.0f, last, TRANSITION_FIELDS[p7H_MD].name);
		LastNodeValue(t[M][p7H_DM], 1.0f, last, TRANSITION_FIELDS[p7H_DM].name);
		LastNodeValue(t[M][p7H_DD], 0.0f, last, TRANSITION_FIELDS[p7H_DD].name);
	}

private:
	static bool IsProbability(float p) {
		return p >= 0.0f && p <= 1.0f; // false for NaN
	}

	float Transition(const std::optional<float> &value, const Place &place, const char *field) const {
		if (!value) {
			Fail(place.Text() + "." + field + " is NULL");
		}
		if (!IsProbability(*value)) {
			Fail(place.Text() + "." + field + " is " + Number(*value) + ", not a probability in [0, 1]");
		}
		return *value;
	}

	// As esl_vec_FValidate() sums, which p7_hmm_Validate() calls: a float sum,
	// compared in double. These checks then accept exactly what HMMER's does.
	// <suffix> follows the place in the message ("" for a whole list).
	void SumsToOne(const float *values, int n, const Place &place, const char *suffix) const {
		float sum = 0.0f;
		for (int i = 0; i < n; i++) {
			sum += values[i];
		}
		if (std::fabs(sum - 1.0) > TOLERANCE) {
			Fail(place.Text() + suffix + " sums to " + Number(sum) + ", not 1 within 0.0001");
		}
	}

	void CheckNodeCount(size_t nodes, const char *column, int M) const {
		if (nodes != static_cast<size_t>(M)) {
			Fail(std::string(column) + " has " + std::to_string(nodes) + " nodes; hmm_length is " + std::to_string(M));
		}
	}

	void LastNodeValue(float value, float required, const Place &place, const char *field) const {
		if (value != required) {
			Fail(place.Text() + "." + field + " is " + Number(value) + "; at the last node, HMMER requires " +
			     Number(required));
		}
	}

	const std::string &model;
};

} // namespace

struct Model::Parts {
	std::unique_ptr<ESL_ALPHABET, AlphabetDestroyer> abc; // the model borrows it: declared first, destroyed last
	std::unique_ptr<P7_HMM, ModelDestroyer> hmm;
};

Model::Model(std::unique_ptr<Parts> parts) : parts(std::move(parts)) {
}
Model::Model(Model &&other) noexcept = default;
Model &Model::operator=(Model &&other) noexcept = default;
Model::~Model() = default;

const p7_hmm_s &Model::Hmm() const {
	return *parts->hmm;
}

p7_hmm_s &Model::Hmm() {
	return *parts->hmm;
}

Model BuildModel(const ModelRow &row) {
	// Anything an earlier call on this thread left must not be taken as this
	// build's.
	TakeExceptionMessage();

	// The columns are checked in read_hmm's order, and the first problem is
	// reported.
	if (!row.hmm_name) {
		throw ModelRowError("A model's hmm_name is NULL");
	}
	const Checker check(*row.hmm_name);

	const int64_t length = check.Required(row.hmm_length, {"hmm_length", 0});
	if (length < 1 || length > p7_MAXM) {
		check.Fail("hmm_length is " + std::to_string(length) + ", not in 1.." + std::to_string(p7_MAXM));
	}
	const int M = static_cast<int>(length);

	// As HMMER reads ALPH: any case. "custom" names no alphabet Easel can
	// create without its symbols, and HMMER's reader refuses it too.
	std::string alphabet_name = check.Required(row.alphabet, {"alphabet", 0}); // a copy: Easel takes a char *
	const int type = esl_abc_EncodeType(&alphabet_name[0]);
	if (type == eslUNKNOWN || type == eslNONSTANDARD) {
		check.Fail("alphabet is '" + *row.alphabet + "', not one HMMER reads (amino, DNA, RNA, coins or dice)");
	}
	if (row.max_instance_length && (*row.max_instance_length < 1 || *row.max_instance_length > p7_MAXL_LIMIT)) {
		check.Fail("max_instance_length is " + std::to_string(*row.max_instance_length) + ", not in 1.." +
		           std::to_string(p7_MAXL_LIMIT));
	}
	// Declared before the model, which borrows it, so the model is destroyed
	// first.
	std::unique_ptr<ESL_ALPHABET, AlphabetDestroyer> abc(esl_alphabet_Create(type));
	if (!abc) {
		ThrowOutOfMemory();
	}
	const Alphabet alphabet {esl_abc_DecodeType(type), abc->K};

	// As HMMER's reader builds a model: the flags of the per-node lines are set
	// before the body is allocated, which allocates their strings.
	std::unique_ptr<P7_HMM, ModelDestroyer> hmm(p7_hmm_CreateShell());
	if (!hmm) {
		ThrowOutOfMemory();
	}
	hmm->flags |= p7H_CONS;
	if (row.model_mask) {
		hmm->flags |= p7H_MMASK;
	}
	// M is in range, so the only failure is memory's.
	if (p7_hmm_CreateBody(hmm.get(), M, abc.get()) != eslOK) {
		ThrowOutOfMemory();
	}
	// Both copy the string.
	if (p7_hmm_SetName(hmm.get(), const_cast<char *>(row.hmm_name->c_str())) != eslOK) {
		ThrowOutOfMemory();
	}
	if (row.hmm_accession && p7_hmm_SetAccession(hmm.get(), const_cast<char *>(row.hmm_accession->c_str())) != eslOK) {
		ThrowOutOfMemory();
	}
	if (row.max_instance_length) {
		hmm->max_length = static_cast<int>(*row.max_instance_length);
	}

	if (check.CutoffPair(row.gathering_threshold_sequence, "gathering_threshold_sequence",
	                     row.gathering_threshold_domain, "gathering_threshold_domain", hmm->cutoff[p7_GA1],
	                     hmm->cutoff[p7_GA2])) {
		hmm->flags |= p7H_GA;
	}
	if (check.CutoffPair(row.trusted_cutoff_sequence, "trusted_cutoff_sequence", row.trusted_cutoff_domain,
	                     "trusted_cutoff_domain", hmm->cutoff[p7_TC1], hmm->cutoff[p7_TC2])) {
		hmm->flags |= p7H_TC;
	}
	if (check.CutoffPair(row.noise_cutoff_sequence, "noise_cutoff_sequence", row.noise_cutoff_domain,
	                     "noise_cutoff_domain", hmm->cutoff[p7_NC1], hmm->cutoff[p7_NC2])) {
		hmm->flags |= p7H_NC;
	}

	check.NodeLine(check.Required(row.consensus, {"consensus", 0}), M, "consensus", hmm->consensus);

	// A model without statistics never reports a hit, so a search refuses it.
	hmm->evparam[p7_MMU] = check.Finite(row.msv_mu, "msv_mu");
	hmm->evparam[p7_MLAMBDA] = check.Lambda(row.msv_lambda, "msv_lambda");
	hmm->evparam[p7_VMU] = check.Finite(row.viterbi_mu, "viterbi_mu");
	hmm->evparam[p7_VLAMBDA] = check.Lambda(row.viterbi_lambda, "viterbi_lambda");
	hmm->evparam[p7_FTAU] = check.Finite(row.forward_tau, "forward_tau");
	hmm->evparam[p7_FLAMBDA] = check.Lambda(row.forward_lambda, "forward_lambda");
	hmm->flags |= p7H_STATS;

	// mat[0] stays p7_hmm_CreateBody()'s (1, 0, ..., 0): no row or file holds it.
	check.Nodes(row.match_emissions, "match_emissions", M, alphabet, hmm->mat);
	check.Nodes(row.insert_emissions, "insert_emissions", M, alphabet, hmm->ins);
	check.Transitions(row.transitions, M, hmm->t);
	check.Distribution(check.Required(row.node0_insert_emissions, {"node0_insert_emissions", 0}),
	                   {"node0_insert_emissions", 0}, alphabet, hmm->ins[0]);
	check.NodeTransitions(check.Required(row.node0_transitions, {"node0_transitions", 0}), {"node0_transitions", 0},
	                      hmm->t[0]);

	if (row.composition) {
		check.Distribution(*row.composition, {"composition", 0}, alphabet, hmm->compo);
		hmm->flags |= p7H_COMPO;
	}
	if (row.model_mask) {
		check.NodeLine(*row.model_mask, M, "model_mask", hmm->mm);
	}

	// HMMER's own check, behind the ones above. It still catches what they
	// don't look for, such as a NUL character inside consensus or model_mask,
	// which ends HMMER's string early.
	char errbuf[eslERRBUFSIZE] = "";
	if (p7_hmm_Validate(hmm.get(), errbuf, TOLERANCE) != eslOK) {
		check.Fail(std::string("HMMER refuses the model: ") + errbuf);
	}

	auto parts = std::make_unique<Model::Parts>();
	parts->abc = std::move(abc);
	parts->hmm = std::move(hmm);
	return Model(std::move(parts));
}

} // namespace hmmer
} // namespace miint
