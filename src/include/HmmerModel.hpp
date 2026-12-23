#pragma once

#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

// HMMER's model type, declared and not defined, so that this header needs
// neither HMMER's headers nor Easel's. hmmer.h names it P7_HMM.
struct p7_hmm_s;

// HMMER profile HMMs built from rows in read_hmm's schema, for a search.
namespace miint {
namespace hmmer {

// A FLOAT[] value: the list, and each element of it, may be NULL.
using FloatList = std::vector<std::optional<float>>;
// A FLOAT[][] value: node k's list is element k (1-based, as SQL indexes it).
using FloatLists = std::vector<std::optional<FloatList>>;

// read_hmm's STRUCT(mm, mi, md, im, ii, dm, dd FLOAT): one node's transitions,
// in HMMER's order (see NodeTransitions in HmmerProfile.hpp). Any field may be
// NULL.
struct TransitionsRow {
	std::optional<float> mm, mi, md, im, ii, dm, dd;
};
// A list of those STRUCTs: node k's transitions are element k (1-based, as SQL
// indexes it), and each may be NULL.
using TransitionsList = std::vector<std::optional<TransitionsRow>>;

// TransitionsRow's fields with read_hmm's names, in HMMER's order: entry i is
// HMMER's transition i (p7H_MM to p7H_DD).
struct TransitionField {
	const char *name;
	std::optional<float> TransitionsRow::*value;
};
inline constexpr TransitionField TRANSITION_FIELDS[] = {
    {"mm", &TransitionsRow::mm}, {"mi", &TransitionsRow::mi}, {"md", &TransitionsRow::md}, {"im", &TransitionsRow::im},
    {"ii", &TransitionsRow::ii}, {"dm", &TransitionsRow::dm}, {"dd", &TransitionsRow::dd},
};

// One model as a row in read_hmm's schema holds it: the columns a search reads,
// named and typed as read_hmm's, each nullopt where the row's is NULL. Each
// holds what the ProfileHmm field of the same meaning holds, except that a
// list of nodes is a list of lists rather than one flat list.
//
// NULL is refused in hmm_name, hmm_length, alphabet, consensus, the six
// statistics and the five model columns (match_emissions to
// node0_transitions), and inside any list. NULL is allowed in hmm_accession,
// in max_instance_length, in a cutoff pair (both of the pair, or neither), in
// composition and in model_mask: the model then has no such field, as when
// HMMER reads a file without it.
//
// read_hmm's other columns are not read: hmm_description, format,
// sequence_count, effective_sequence_count, checksum, alignment_map,
// reference_annotation and consensus_structure. Their HMMER fields don't change
// a search's results: they label alignments, which a search doesn't return, or
// are for building and pressing models.
struct ModelRow {
	std::optional<std::string> hmm_name;
	std::optional<std::string> hmm_accession;
	std::optional<int64_t> hmm_length;
	std::optional<std::string> alphabet;
	std::optional<int64_t> max_instance_length;
	std::optional<float> gathering_threshold_sequence;
	std::optional<float> gathering_threshold_domain;
	std::optional<float> trusted_cutoff_sequence;
	std::optional<float> trusted_cutoff_domain;
	std::optional<float> noise_cutoff_sequence;
	std::optional<float> noise_cutoff_domain;
	std::optional<std::string> consensus;
	std::optional<float> msv_mu;
	std::optional<float> msv_lambda;
	std::optional<float> viterbi_mu;
	std::optional<float> viterbi_lambda;
	std::optional<float> forward_tau;
	std::optional<float> forward_lambda;
	std::optional<FloatLists> match_emissions;
	std::optional<FloatLists> insert_emissions;
	std::optional<TransitionsList> transitions;
	std::optional<FloatList> node0_insert_emissions;
	std::optional<TransitionsRow> node0_transitions;
	std::optional<FloatList> composition;
	std::optional<std::string> model_mask;
};

// A model row a search can't use. what() names the model and the column, and
// where in a list the problem is, as SQL indexes it.
class ModelRowError : public std::runtime_error {
public:
	explicit ModelRowError(const std::string &message) : std::runtime_error(message) {
	}
};

// HMMER's model built from a row, with the Easel alphabet it borrows.
class Model {
public:
	Model(Model &&other) noexcept;
	Model &operator=(Model &&other) noexcept;
	~Model();

	const p7_hmm_s &Hmm() const;
	// For the model's owner to change it: a long-target search sets the MAXL it
	// computes for a model without one, as nhmmer does.
	p7_hmm_s &Hmm();

private:
	struct Parts; // defined in HmmerModel.cpp
	explicit Model(std::unique_ptr<Parts> parts);
	std::unique_ptr<Parts> parts;

	friend Model BuildModel(const ModelRow &row);
};

// Builds HMMER's model from one row, after checking the row. The checks are
// HMMER's p7_hmm_Validate() at the tolerance HMMER's tests give it, 0.0001, and
// those that a file's layout makes for HMMER's reader:
// - Each column ModelRow requires is non-NULL, and no list holds a NULL.
// - hmm_length is in 1..1000000, HMMER's limit (p7_MAXM); alphabet is one HMMER reads
//   (amino, DNA, RNA, coins or dice, in any case, as HMMER reads ALPH).
// - max_instance_length, when given, is in 1..20000000, the MAXL HMMER's reader
//   takes (p7_MAXL_LIMIT).
// - Each list of nodes has hmm_length nodes, and each emission list (and
//   composition) one value per residue of the alphabet; consensus and
//   model_mask have one character per node.
// - Each probability is in [0, 1]; each node's emissions, the composition, and
//   each of a node's three groups of transitions (mm, mi, md; im, ii; dm, dd)
//   sum to 1 within 0.0001. At the last node, md and dd are 0 and dm is 1.
// - The statistics and cutoffs are finite numbers, and each lambda is positive.
//
// The model holds the row's values as HMMER's reader would: the flags for the
// accession, cutoffs, statistics, composition, model mask and consensus are set
// for the columns that are non-NULL, and a field without its column keeps the
// value p7_hmm_Create() gives it. mat[0], which no row or file holds, is
// p7_hmm_CreateBody()'s (1, 0, ..., 0).
//
// Throws ModelRowError for a row that fails a check, and std::bad_alloc when
// HMMER runs out of memory. miint::hmmer::Initialize() must have run.
Model BuildModel(const ModelRow &row);

} // namespace hmmer
} // namespace miint
