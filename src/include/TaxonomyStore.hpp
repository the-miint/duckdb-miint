#pragma once

#include "taxonomy_lineage.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace miint {

// A rank name, interned per rank: the same NameId at two ranks names two different taxa.
using NameId = uint32_t;
// A missing rank: NULL in the input row, or emptied by cleaning.
inline constexpr NameId kMissingName = std::numeric_limits<NameId>::max();

// One input row: a feature id, as text, and its values for the shared lineage schema's eight
// rank columns, in kLineageRanks order, nullopt for NULL.
struct TaxonomyRow {
	std::string feature_id;
	LineageRanks ranks;
};

// tax2tree's bad-name tokens, then "incertae sedis" and "incertae_sedis", which tax2tree
// lacks. A rank value containing one, case-insensitively, is a placeholder ("uncultured
// bacterium", "Clostridiales Family XVII. Incertae Sedis"), not a name.
const std::vector<std::string> &DefaultBadNameTokens();

// The kinds of problem a single row can have. taxonomy_violations returns them as rows;
// TaxonomyStore throws on them.
enum class TaxonomyViolationKind {
	// The feature_id is empty.
	InvalidId,
	// A rank value is not a bare name; RowViolation::reason says why.
	InvalidValue,
	// The feature_id is on more than one row; every one of those rows is reported.
	DuplicateId,
	// A rank is NULL while a deeper rank is not.
	Gap,
};

// Each kind's name in taxonomy_violations' `kind` column, the SQL output's contract.
const char *TaxonomyViolationKindName(TaxonomyViolationKind kind);
// The `kind` of a name under more than one parent (MultipleParents).
inline constexpr const char *kMultipleParentsKindName = "multiple_parents";

// One problem with one input row.
struct RowViolation {
	TaxonomyViolationKind kind;
	// The input row.
	size_t row;
	// InvalidValue: the value's rank. Gap: the first NULL rank. 0 for the id kinds.
	size_t rank;
	// InvalidValue: why the value is not a name ("is empty", ...). nullptr otherwise.
	const char *reason;
	// DuplicateId: how many rows carry the id. 0 otherwise.
	size_t count;
	// Gap: the first rank below `rank` that is set. 0 otherwise.
	size_t deeper;
};

// Every row problem, each row read as given, in input order; within a row, its id first, then
// its values by rank, then its gap.
std::vector<RowViolation> FindRowViolations(const std::vector<TaxonomyRow> &rows);

// A label, a rank and a whole name, under more than one parent. A label's parent is the value
// at the rank directly above it, and a NULL there is a parent too.
struct MultipleParents {
	// The label's rank: a kLineageRanks index of at least 1, since a domain has no parent.
	size_t rank;
	// One entry per distinct parent, in the order each was first seen: every row that puts the
	// label under that parent, in input order. The text is read from the rows: the label is
	// rows[rows_by_parent[p][0]].ranks[rank], and the parent is .ranks[rank - 1].
	std::vector<std::vector<size_t>> rows_by_parent;
};

// The labels under more than one parent, in the order in which each one's second parent first
// appears. `depths`, if given, holds one value per row: that row's ranks from depths[row] down
// are read as NULL (TaxonomyStore passes the depths of its cleaned lineages). Without it, every
// row is read as given, gaps included.
std::vector<MultipleParents> FindMultipleParents(const std::vector<TaxonomyRow> &rows,
                                                 const std::vector<size_t> *depths = nullptr);

// A lineage cut short by a bad-name token: `rank` and every deeper rank were emptied.
struct LineageTruncation {
	size_t row;
	size_t rank;
	std::string token;
};

// The rank (a kLineageRanks index) whose names are a genus part, then the rest of the name after a
// space; the one binomial correction rewrites.
inline constexpr size_t kSpeciesRank = 6;
static_assert(kLineageRanks[kSpeciesRank].letter == 's', "kSpeciesRank is the species");

// The rank (a kLineageRanks index) of strains, the last. A strain names one genome or a few, so
// decoration gives it only to a clade whose informative tips all carry it, and never moves or
// renames it: AssignNames, PromoteCommonNames, RecoverPolyphyleticNames and InjectPins each keep to
// that.
inline constexpr size_t kStrainRank = kLineageRanks.size() - 1;
static_assert(kLineageRanks[kStrainRank].letter == 't', "kStrainRank is the strain");

// The characters a polyphyletic suffix is made of, after its underscore. tax2tree uses two classes
// (t2t/nlevel.py:860-861 at b737947), and so does everything that reads suffixes here and in
// TaxonomyDecorator.hpp:
//   - kLetters, capital letters, as GTDB writes "Bacillus_A": promotion, sibling recovery,
//     binomial correction and HoldsPinnedName. Uniquing's numbers ("Foo_1") are no suffix to them.
//   - kLettersAndDigits, capital letters and digits: correction against the store's lineages,
//     which takes a number from an earlier decoration as a suffix too. So are a taxonomy's own
//     numbers: to correction, SILVA's "Prevotella_7" and "Prevotella_9" are one taxon, as they are
//     to tax2tree.
enum class SuffixClass { kLetters, kLettersAndDigits };

// A name without its polyphyletic suffix: a trailing underscore and one or more characters of
// `suffix`'s class. "Bacillus_A" and "Bacillus_AB" give "Bacillus" in both classes, and "Foo_1" and
// "Foo_A1" give "Foo" in kLettersAndDigits only. A name without one is returned whole, as is a name
// that is nothing but one ("_A"); lower-case letters are no suffix, so "Candidatus_Foo" is returned
// whole. Only the last underscore is looked at, so "A_B_C" gives "A_B". tax2tree's patterns are
// anchored only at the start: its letters pattern finds a suffix in "Foo_A1" and
// "Candidatus_Foo", and its letters-and-digits pattern takes the base up to the first character
// outside [a-zA-Z0-9-], so "Candidatus_Foo" has the base "Candidatus" there, and raises on a name
// that starts with another one, such as "[Eubacterium]".
std::string_view PolyphyleticBase(std::string_view name, SuffixClass suffix);

// A species name split at its first space: the genus part, and the rest of the name; nullopt
// when it has no space.
std::optional<std::pair<std::string_view, std::string_view>> SplitSpecies(std::string_view name);

// Whether `name` at `rank` holds the pinned name `pinned`: it is the pinned name, or the pinned
// name with a polyphyletic suffix of capital letters, as GTDB's "Foo_A" is one of the clades "Foo"
// was split into. A species compares its genus part so, and the rest of its name exactly. It runs
// one way: "Foo" does not hold "Foo_A", nor "Foo_B" "Foo_A". Digits are part of the name, so
// "Foo_2" does not hold "Foo"; a caller takes off a number decoration added first, as CheckPins
// does.
bool HoldsPinnedName(size_t rank, std::string_view name, std::string_view pinned);

// An input to a TaxonomyStore, for naming it in errors: the taxonomy, the pins, or the two together
// (a pin incompatible with the taxonomy, which is in neither alone).
enum class TaxonomyRelation { kTaxonomy, kPins, kTaxonomyAndPins };

// How errors name `relation`: "taxonomy", "pins" or "taxonomy and pins".
const char *RelationText(TaxonomyRelation relation);

// What TaxonomyStore throws for its inputs' problems (the counted passes its comment lists) and
// for nothing else, so a caller can tell them from its other errors. taxonomy_violations over one
// relation lists every problem within it: the row pass is FindRowViolations, as in
// taxonomy_violations; the name pass runs FindMultipleParents over the cleaned lineages, and since
// cleaning only cuts lineages short, each conflict it finds is also one over the rows as given,
// which taxonomy_violations checks. It does not see a conflict between the two relations
// (kTaxonomyAndPins).
class TaxonomyProblemsError : public std::invalid_argument {
public:
	// `count` problems, the first of which are `listed`. what() is "<relation>: " then Message(""),
	// the relation being "taxonomy", "pins" or "taxonomy and pins".
	TaxonomyProblemsError(TaxonomyRelation relation, size_t count, std::vector<std::string> listed);

	// "<n> problem(s)<note>:", or "<n> problems<note>; the first <k>:" when some are not listed,
	// then each listed problem on its own line. A caller that knows where the input came from says
	// so in `note`.
	std::string Message(const std::string &note) const;

	// The input the problems are in, so that a caller can name it and point at what lists them.
	TaxonomyRelation Relation() const;

private:
	size_t count_;
	std::vector<std::string> listed_;
	TaxonomyRelation relation_;
};

// A taxonomy's lineages, and optionally pins' (known lineages for listed tips), validated, cleaned
// and interned per rank, with each name's parent. The two relations form one hierarchy: every name
// has one parent, so walking Parent() from a name gives its one lineage.
//
// Construction throws TaxonomyProblemsError from three passes, each giving the number of problems,
// the first 10 in input order, and the input they are in. Each stops construction when it finds
// any, and within a pass the taxonomy is checked first:
//   1. Rows, each relation's checked in full before anything is cleaned: a feature_id is empty
//      or repeated; a rank value is empty, starts or ends with whitespace, starts with a rank
//      prefix ("p__Bacillota") or contains ';'; a rank is NULL while a deeper rank is not (a
//      gap). An id may be in both relations.
//   2. Names, over the cleaned lineages: a name is under more than one name at the rank above it
//      (its parent) within one relation.
//   3. Compatibility (kTaxonomyAndPins), pin by pin. A pinned id's taxonomy row names, at a rank
//      both name, a name that does not hold its pin's (HoldsPinnedName): one problem per pin, at
//      the first such rank. Then a name the taxonomy has is under another parent in the pin: one
//      problem per name.
// It also throws std::invalid_argument, without a count, for an empty bad-name token, and for
// more distinct names at one rank than NameId can number.
//
// Cleaning, per row and per pin: the first rank whose value contains a bad-name token, and every
// rank below it, become missing; then a lineage missing its domain or its phylum becomes missing
// entirely (the row is non-informative). The bad-name cut runs first so that a lineage cut back to
// its domain is emptied too. tax2tree differs: it empties only the bad rank, which leaves a
// gap; its min-informative rule tests the phylum alone, before the bad-name filter; and its
// tokens do not include incertae sedis.
//
// Accessors take rows, ranks (kLineageRanks indexes) and NameIds in range; kMissingName is
// not a NameId.
class TaxonomyStore {
public:
	// `pins` are known lineages for listed tips, a second relation of the same schema.
	explicit TaxonomyStore(const std::vector<TaxonomyRow> &rows,
	                       const std::vector<std::string> &bad_name_tokens = DefaultBadNameTokens(),
	                       const std::vector<TaxonomyRow> &pins = {});

	// Not copyable: row_of_id_ and pin_of_id_ view the strings in feature_ids_ and
	// pin_feature_ids_, and a copy's views would still point into the original. A move keeps the
	// vectors' buffers, so their views stay valid.
	TaxonomyStore(const TaxonomyStore &) = delete;
	TaxonomyStore &operator=(const TaxonomyStore &) = delete;
	TaxonomyStore(TaxonomyStore &&) = default;
	TaxonomyStore &operator=(TaxonomyStore &&) = default;

	size_t RowCount() const;
	const std::string &FeatureId(size_t row) const;
	// The input row with this feature_id, if any.
	std::optional<size_t> FindRow(std::string_view feature_id) const;

	// The row's cleaned name at `rank` (a kLineageRanks index), or kMissingName.
	NameId Name(size_t row, size_t rank) const;
	// Whether the row kept a lineage after cleaning.
	bool IsInformative(size_t row) const;

	// The number of distinct names at `rank`; NameIds at that rank are 0..NameCount-1.
	size_t NameCount(size_t rank) const;
	const std::string &NameText(size_t rank, NameId name) const;
	// The name's parent, one rank shallower; kMissingName at rank 0.
	NameId Parent(size_t rank, NameId name) const;

	// Lineages cut at a bad name, in input order. A cut that left no domain or no phylum
	// also puts the row in WipedRows: the cut says why the lineage was emptied.
	const std::vector<LineageTruncation> &Truncations() const;
	// Rows whose lineage the domain/phylum rule emptied, in input order. A row that was
	// all NULL from the start is non-informative but not listed: nothing was removed.
	const std::vector<size_t> &WipedRows() const;

	// The pins, in input order. CladeCountIndex and AssignNames never read them: RowCount,
	// FeatureId, FindRow and Name read the taxonomy's rows alone. A pin's names are interned with
	// the taxonomy's, so the same text at a rank is one NameId in both.
	size_t PinCount() const;
	const std::string &PinFeatureId(size_t pin) const;
	// The pin with this feature_id, if any.
	std::optional<size_t> FindPin(std::string_view feature_id) const;
	// The pin's cleaned name at `rank`, or kMissingName.
	NameId PinName(size_t pin, size_t rank) const;
	bool IsPinInformative(size_t pin) const;
	// As Truncations and WipedRows, for the pins; LineageTruncation::row is the pin.
	const std::vector<LineageTruncation> &PinTruncations() const;
	const std::vector<size_t> &WipedPins() const;

private:
	std::vector<std::string> feature_ids_;
	std::unordered_map<std::string_view, size_t> row_of_id_;
	// kLineageRanks.size() NameIds per row.
	std::vector<NameId> names_;
	// Per rank: the text of each NameId, and its parent's NameId.
	std::array<std::vector<std::string>, kLineageRanks.size()> name_text_;
	std::array<std::vector<NameId>, kLineageRanks.size()> parent_;
	std::vector<LineageTruncation> truncations_;
	std::vector<size_t> wiped_rows_;
	std::vector<std::string> pin_feature_ids_;
	std::unordered_map<std::string_view, size_t> pin_of_id_;
	// kLineageRanks.size() NameIds per pin.
	std::vector<NameId> pin_names_;
	std::vector<LineageTruncation> pin_truncations_;
	std::vector<size_t> wiped_pins_;
};

} // namespace miint
