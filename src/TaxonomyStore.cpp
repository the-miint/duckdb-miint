#include "TaxonomyStore.hpp"

#include <algorithm>
#include <array>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace miint {

namespace {

constexpr size_t kRanks = kLineageRanks.size();
constexpr size_t kMaxListedProblems = 10;
constexpr size_t kMaxListedParents = 3;

// Sets `out` to `s` with ASCII letters lowercased, reusing out's buffer. Spelled out
// because std::tolower depends on the locale.
void AsciiLower(std::string_view s, std::string &out) {
	out.assign(s);
	for (auto &c : out) {
		if (c >= 'A' && c <= 'Z') {
			c = static_cast<char>(c - 'A' + 'a');
		}
	}
}

// Why `value` cannot be a rank name, or nullptr if it can.
const char *ValueProblem(const std::string &value) {
	if (value.empty()) {
		return "is empty";
	}
	if (IsLineageSpace(value.front()) || IsLineageSpace(value.back())) {
		return "starts or ends with whitespace";
	}
	if (StartsWithRankPrefix(value)) {
		return "starts with a rank prefix such as 'p__'";
	}
	if (value.find(';') != std::string::npos) {
		return "contains ';'";
	}
	return nullptr;
}

// Counts every problem and keeps the first few, one per line in input order, so the error
// for a broken taxonomy stays a bounded number of lines. FormatIdList (absquant.cpp) and
// join_names (NewickTree.cpp) list sorted, deduplicated ids; each entry here is a whole
// problem with its reason, kept in input order so the caller can find the row.
class Problems {
public:
	void Add(std::string problem) {
		if (listed_.size() < kMaxListedProblems) {
			listed_.push_back(std::move(problem));
		}
		count_++;
	}

	// Throws the problems as `relation`'s, if there are any.
	void ThrowIfAny(TaxonomyRelation relation) const {
		if (count_ == 0) {
			return;
		}
		throw TaxonomyProblemsError(relation, count_, listed_);
	}

private:
	std::vector<std::string> listed_;
	size_t count_ = 0;
};

// How a problem names its row: by feature_id, or by position when the id is empty.
std::string RowText(const std::string &feature_id, size_t row) {
	if (feature_id.empty()) {
		return "row " + std::to_string(row + 1) + " (empty feature_id)";
	}
	return "feature_id '" + feature_id + "'";
}

// The text of TaxonomyProblemsError::Message, as its declaration describes it.
std::string FormatProblems(size_t count, const std::vector<std::string> &listed, const std::string &note) {
	std::string message = std::to_string(count) + (count == 1 ? " problem" : " problems") + note;
	message += count > listed.size() ? "; the first " + std::to_string(listed.size()) + ":" : ":";
	for (const auto &problem : listed) {
		message += "\n  " + problem;
	}
	return message;
}

// How what() names the input a TaxonomyProblemsError's problems are in.
const char *RelationText(TaxonomyRelation relation) {
	switch (relation) {
	case TaxonomyRelation::kTaxonomy:
		return "taxonomy";
	case TaxonomyRelation::kPins:
		return "pins";
	case TaxonomyRelation::kTaxonomyAndPins:
		return "taxonomy and pins";
	}
	throw std::invalid_argument("RelationText: unknown relation");
}

// Adds the problems FindRowViolations finds in `rows`, in its order. A repeated id is one problem,
// at its first row, however often it repeats.
void AddRowProblems(const std::vector<TaxonomyRow> &rows, Problems &problems) {
	std::unordered_set<std::string_view> repeated;
	for (const auto &v : FindRowViolations(rows)) {
		const auto &id = rows[v.row].feature_id;
		const auto &ranks = rows[v.row].ranks;
		switch (v.kind) {
		case TaxonomyViolationKind::InvalidId:
			problems.Add("row " + std::to_string(v.row + 1) + " has an empty feature_id");
			break;
		case TaxonomyViolationKind::DuplicateId:
			if (repeated.insert(id).second) {
				problems.Add(RowText(id, v.row) + " appears " + std::to_string(v.count) + " times");
			}
			break;
		case TaxonomyViolationKind::InvalidValue:
			problems.Add(RowText(id, v.row) + ", column '" + kLineageRanks[v.rank].column + "': value '" +
			             *ranks[v.rank] + "' " + v.reason);
			break;
		case TaxonomyViolationKind::Gap:
			problems.Add(RowText(id, v.row) + ": '" + kLineageRanks[v.rank].column + "' is NULL but deeper rank '" +
			             kLineageRanks[v.deeper].column + "' is not");
			break;
		}
	}
}

// The names above `rank`, "[d__A; p__B]": joined with "; " as tax2tree writes labels, for reading.
// (FormatLineage writes lineages for parsing.)
std::string BracketedLineage(const std::array<std::string_view, kRanks> &names, size_t rank) {
	std::string lineage = "[";
	for (size_t r = 0; r < rank; r++) {
		lineage += (r == 0 ? "" : "; ") + std::string(1, kLineageRanks[r].letter) + "__" + std::string(names[r]);
	}
	return lineage + "]";
}

// Adds a problem for each name FindMultipleParents finds under more than one parent in `rows`,
// read to `depths`, showing the lineage above the name in the first row under each parent.
void AddMultipleParentProblems(const std::vector<TaxonomyRow> &rows, const std::vector<size_t> &depths,
                               Problems &problems) {
	for (const auto &label : FindMultipleParents(rows, &depths)) {
		const auto &by_parent = label.rows_by_parent;
		const size_t listed = std::min(by_parent.size(), kMaxListedParents);
		std::string problem = "'" + *rows[by_parent[0][0]].ranks[label.rank] + "' (" +
		                      kLineageRanks[label.rank].column + ") is under " + std::to_string(by_parent.size()) +
		                      " different " + kLineageRanks[label.rank - 1].column + " names:";
		for (size_t p = 0; p < listed; p++) {
			const auto &ranks = rows[by_parent[p][0]].ranks;
			std::array<std::string_view, kRanks> above;
			for (size_t r = 0; r < label.rank; r++) {
				above[r] = *ranks[r];
			}
			problem += (p == 0 ? " " : ", ") + BracketedLineage(above, label.rank);
		}
		if (by_parent.size() > listed) {
			problem += ", and " + std::to_string(by_parent.size() - listed) + " more";
		}
		problems.Add(std::move(problem));
	}
}

// Whether `name` at `rank` holds the pinned name `pinned` (G2): it is the pinned name, or the
// pinned name with a polyphyletic suffix of capital letters, as GTDB's "Foo_A" is one of the clades
// "Foo" was split into. A species compares its genus part so, and the rest of its name exactly. It
// runs one way: "Foo" does not hold "Foo_A", nor "Foo_B" "Foo_A". In an input, digits are part of
// the name, so "Foo_2" does not hold "Foo".
bool HoldsPinnedName(size_t rank, std::string_view name, std::string_view pinned) {
	const auto holds = [](std::string_view n, std::string_view p) {
		return n == p || PolyphyleticBase(n, SuffixClass::kLetters) == p;
	};
	if (rank != kSpeciesRank) {
		return holds(name, pinned);
	}
	// A name with no space is all genus part, with an empty rest.
	const auto [genus, rest] = SplitSpecies(name).value_or(std::pair {name, std::string_view {}});
	const auto [pinned_genus, pinned_rest] = SplitSpecies(pinned).value_or(std::pair {pinned, std::string_view {}});
	return holds(genus, pinned_genus) && rest == pinned_rest;
}

} // namespace

TaxonomyProblemsError::TaxonomyProblemsError(TaxonomyRelation relation, size_t count, std::vector<std::string> listed)
    : std::invalid_argument(std::string(RelationText(relation)) + ": " + FormatProblems(count, listed, "")),
      count_(count), listed_(std::move(listed)), relation_(relation) {
}

std::string TaxonomyProblemsError::Message(const std::string &note) const {
	return FormatProblems(count_, listed_, note);
}

TaxonomyRelation TaxonomyProblemsError::Relation() const {
	return relation_;
}

const std::vector<std::string> &DefaultBadNameTokens() {
	// BAD_NAMES in biocore/tax2tree's t2t/nlevel.py, in its order. The first token that
	// matches is the one recorded, so "environmental samples" is recorded as
	// "environmental sample". Then incertae sedis, spelled with a space and with an
	// underscore, which tax2tree reads as a name: it marks members of uncertain placement,
	// not a clade.
	static const std::vector<std::string> tokens = {
	    "environmental sample", "uncultured",    "UNNAMEABLE", "unclassified",
	    "unidentified",         "cluster",       "isolate",    "environmental samples",
	    "incertae sedis",       "incertae_sedis"};
	return tokens;
}

std::optional<std::pair<std::string_view, std::string_view>> SplitSpecies(std::string_view name) {
	const size_t space = name.find(' ');
	if (space == std::string_view::npos) {
		return std::nullopt;
	}
	return std::pair {name.substr(0, space), name.substr(space + 1)};
}

std::string_view PolyphyleticBase(std::string_view name, SuffixClass suffix) {
	const size_t underscore = name.rfind('_');
	if (underscore == std::string_view::npos || underscore == 0 || underscore + 1 == name.size()) {
		return name;
	}
	const std::string_view tail = name.substr(underscore + 1);
	const bool digits = suffix == SuffixClass::kLettersAndDigits;
	// ASCII ranges rather than std::isupper and std::isdigit, whose answers depend on the locale.
	const bool in_class = std::all_of(tail.begin(), tail.end(), [digits](char c) {
		return (c >= 'A' && c <= 'Z') || (digits && c >= '0' && c <= '9');
	});
	return in_class ? name.substr(0, underscore) : name;
}

const char *TaxonomyViolationKindName(TaxonomyViolationKind kind) {
	switch (kind) {
	case TaxonomyViolationKind::InvalidId:
		return "invalid_id";
	case TaxonomyViolationKind::InvalidValue:
		return "invalid_value";
	case TaxonomyViolationKind::DuplicateId:
		return "duplicate_id";
	case TaxonomyViolationKind::Gap:
		return "gap";
	}
	throw std::invalid_argument("TaxonomyViolationKindName: unknown kind");
}

std::vector<RowViolation> FindRowViolations(const std::vector<TaxonomyRow> &rows) {
	// How many rows carry each id. An empty id names no feature, so it is never a repeat.
	std::unordered_map<std::string_view, size_t> id_count;
	for (const auto &row : rows) {
		if (!row.feature_id.empty()) {
			id_count[row.feature_id]++;
		}
	}

	std::vector<RowViolation> violations;
	for (size_t i = 0; i < rows.size(); i++) {
		const auto &row = rows[i];
		if (row.feature_id.empty()) {
			violations.push_back({TaxonomyViolationKind::InvalidId, i, 0, nullptr, 0, 0});
		} else if (const size_t count = id_count.at(row.feature_id); count > 1) {
			violations.push_back({TaxonomyViolationKind::DuplicateId, i, 0, nullptr, count, 0});
		}
		for (size_t r = 0; r < kRanks; r++) {
			if (!row.ranks[r]) {
				continue;
			}
			if (const char *why = ValueProblem(*row.ranks[r])) {
				violations.push_back({TaxonomyViolationKind::InvalidValue, i, r, why, 0, 0});
			}
		}
		// The first NULL rank is a gap when any deeper rank is set.
		size_t first_null = 0;
		while (first_null < kRanks && row.ranks[first_null]) {
			first_null++;
		}
		for (size_t deeper = first_null + 1; deeper < kRanks; deeper++) {
			if (row.ranks[deeper]) {
				violations.push_back({TaxonomyViolationKind::Gap, i, first_null, nullptr, 0, deeper});
				break;
			}
		}
	}
	return violations;
}

std::vector<MultipleParents> FindMultipleParents(const std::vector<TaxonomyRow> &rows,
                                                 const std::vector<size_t> *depths) {
	if (depths && depths->size() != rows.size()) {
		throw std::invalid_argument("FindMultipleParents: " + std::to_string(depths->size()) + " depths for " +
		                            std::to_string(rows.size()) + " rows");
	}
	// The row's value at `rank`, or nullptr when it is NULL or at or below the row's depth.
	auto value = [&](size_t row, size_t rank) -> const std::string * {
		if (depths && rank >= (*depths)[row]) {
			return nullptr;
		}
		const auto &v = rows[row].ranks[rank];
		return v ? &*v : nullptr;
	};
	// Parents compare by text, and a NULL parent equals only another NULL.
	auto same_parent = [](const std::string *a, const std::string *b) {
		return a == b || (a && b && *a == *b);
	};

	constexpr size_t kNone = std::numeric_limits<size_t>::max();
	struct Label {
		const std::string *first_parent;
		// The label's index in `found` once a second parent is seen, else kNone.
		size_t conflict;
	};
	// First pass: each label's first parent, and the labels seen under a second one, in the
	// order that happens. A label is a rank and a name, so each rank has its own map.
	std::array<std::unordered_map<std::string_view, Label>, kRanks> labels;
	std::vector<MultipleParents> found;
	for (size_t i = 0; i < rows.size(); i++) {
		for (size_t r = 1; r < kRanks; r++) {
			const std::string *name = value(i, r);
			if (!name) {
				continue;
			}
			const std::string *parent = value(i, r - 1);
			auto [it, inserted] = labels[r].try_emplace(*name, Label {parent, kNone});
			if (!inserted && it->second.conflict == kNone && !same_parent(it->second.first_parent, parent)) {
				it->second.conflict = found.size();
				found.push_back({r, {}});
			}
		}
	}
	if (found.empty()) {
		return found;
	}

	// Second pass: every row under each parent of those labels, the parents in the order each
	// was first seen, which input order gives.
	struct ParentSlots {
		std::unordered_map<std::string_view, size_t> named;
		size_t null_parent = kNone;
	};
	std::vector<ParentSlots> slots(found.size());
	for (size_t i = 0; i < rows.size(); i++) {
		for (size_t r = 1; r < kRanks; r++) {
			const std::string *name = value(i, r);
			if (!name) {
				continue;
			}
			const size_t conflict = labels[r].at(*name).conflict;
			if (conflict == kNone) {
				continue;
			}
			auto &by_parent = found[conflict].rows_by_parent;
			auto &slot = slots[conflict];
			const std::string *parent = value(i, r - 1);
			size_t &index = parent ? slot.named.try_emplace(*parent, kNone).first->second : slot.null_parent;
			if (index == kNone) {
				index = by_parent.size();
				by_parent.emplace_back();
			}
			by_parent[index].push_back(i);
		}
	}
	return found;
}

TaxonomyStore::TaxonomyStore(const std::vector<TaxonomyRow> &rows, const std::vector<std::string> &bad_name_tokens,
                             const std::vector<TaxonomyRow> &pins) {
	std::vector<std::string> lower_tokens;
	for (const auto &token : bad_name_tokens) {
		if (token.empty()) {
			throw std::invalid_argument("taxonomy: a bad-name token is empty, which would match every name");
		}
		lower_tokens.emplace_back();
		AsciiLower(token, lower_tokens.back());
	}

	// Row checks: ids, values, gaps. Each relation's rows are checked in full before any is
	// cleaned.
	Problems row_problems;
	AddRowProblems(rows, row_problems);
	row_problems.ThrowIfAny(TaxonomyRelation::kTaxonomy);
	AddRowProblems(pins, row_problems);
	row_problems.ThrowIfAny(TaxonomyRelation::kPins);

	feature_ids_.reserve(rows.size());
	for (const auto &row : rows) {
		feature_ids_.push_back(row.feature_id);
	}
	// Each id's row: ids are unique and not empty now.
	for (size_t i = 0; i < feature_ids_.size(); i++) {
		row_of_id_.emplace(feature_ids_[i], i);
	}
	pin_feature_ids_.reserve(pins.size());
	for (const auto &pin : pins) {
		pin_feature_ids_.push_back(pin.feature_id);
	}

	// Cleans each lineage of `in` and interns its names into `names`, kRanks per lineage, linking
	// each name to its parent. A name keeps the first parent it is seen with; the checks below find
	// any second one. Returns each lineage's cleaned depth: its ranks from there down are missing.
	std::array<std::unordered_map<std::string, NameId>, kRanks> name_ids;
	std::string lower;
	auto clean = [&](const std::vector<TaxonomyRow> &in, std::vector<NameId> &names,
	                 std::vector<LineageTruncation> &truncations, std::vector<size_t> &wiped) {
		names.assign(in.size() * kRanks, kMissingName);
		std::vector<size_t> depths(in.size());
		for (size_t i = 0; i < in.size(); i++) {
			const auto &ranks = in[i].ranks;
			// With no gaps, the present ranks are a prefix of the lineage.
			size_t depth = 0;
			while (depth < kRanks && ranks[depth]) {
				depth++;
			}
			const size_t given_depth = depth;

			for (size_t r = 0; r < depth && !lower_tokens.empty(); r++) {
				AsciiLower(*ranks[r], lower);
				for (size_t t = 0; t < lower_tokens.size(); t++) {
					if (lower.find(lower_tokens[t]) != std::string::npos) {
						truncations.push_back({i, r, bad_name_tokens[t]});
						depth = r;
						break;
					}
				}
			}
			if (depth < 2) {
				if (given_depth > 0) {
					wiped.push_back(i);
				}
				depth = 0;
			}
			depths[i] = depth;

			for (size_t r = 0; r < depth; r++) {
				const NameId parent = r == 0 ? kMissingName : names[i * kRanks + r - 1];
				auto [it, inserted] = name_ids[r].try_emplace(*ranks[r], static_cast<NameId>(name_text_[r].size()));
				const NameId name = it->second;
				if (inserted) {
					if (name == kMissingName) {
						throw std::invalid_argument("taxonomy: more than " + std::to_string(kMissingName) +
						                            " distinct names at rank '" + kLineageRanks[r].column + "'");
					}
					name_text_[r].push_back(*ranks[r]);
					parent_[r].push_back(parent);
				}
				names[i * kRanks + r] = name;
			}
		}
		return depths;
	};

	// Parents are checked over the cleaned lineages, so a placeholder that cleaning removed cannot
	// conflict. The taxonomy is interned first, so its NameIds are the ones it has without pins,
	// and the names it has are those below taxonomy_names at each rank, each with its taxonomy
	// parent.
	Problems name_problems;
	const auto depths = clean(rows, names_, truncations_, wiped_rows_);
	AddMultipleParentProblems(rows, depths, name_problems);
	name_problems.ThrowIfAny(TaxonomyRelation::kTaxonomy);
	std::array<size_t, kRanks> taxonomy_names;
	for (size_t r = 0; r < kRanks; r++) {
		taxonomy_names[r] = name_text_[r].size();
	}
	const auto pin_depths = clean(pins, pin_names_, pin_truncations_, wiped_pins_);
	AddMultipleParentProblems(pins, pin_depths, name_problems);
	name_problems.ThrowIfAny(TaxonomyRelation::kPins);

	// Compatibility, pin by pin: the pinned id's taxonomy row against the pin (G1, rule 3), then
	// each name the taxonomy has against its parent there (rule 1). Within the pins each name now
	// has one parent, so rule 2 holds.
	Problems conflicts;
	// Rule 1's conflicts already listed, so that one is one problem however many pins repeat it.
	std::array<std::vector<bool>, kRanks> reported;
	for (size_t r = 0; r < kRanks; r++) {
		reported[r].assign(taxonomy_names[r], false);
	}
	for (size_t p = 0; p < pins.size(); p++) {
		if (const auto row = FindRow(pin_feature_ids_[p])) {
			for (size_t r = 0; r < kRanks; r++) {
				const NameId have = Name(*row, r);
				const NameId pinned = PinName(p, r);
				if (have == kMissingName || pinned == kMissingName) {
					break;
				}
				if (!HoldsPinnedName(r, name_text_[r][have], name_text_[r][pinned])) {
					conflicts.Add(RowText(pin_feature_ids_[p], p) + " is pinned to '" + name_text_[r][pinned] + "' (" +
					              kLineageRanks[r].column + "), but its taxonomy row names '" + name_text_[r][have] +
					              "'");
					break;
				}
			}
		}
		for (size_t r = 1; r < kRanks; r++) {
			const NameId name = PinName(p, r);
			if (name == kMissingName) {
				break;
			}
			if (name >= taxonomy_names[r] || reported[r][name] || parent_[r][name] == PinName(p, r - 1)) {
				continue;
			}
			reported[r][name] = true;
			std::array<std::string_view, kRanks> in_taxonomy;
			std::array<std::string_view, kRanks> in_pins;
			NameId above = name;
			for (size_t a = r; a-- > 0;) {
				above = parent_[a + 1][above];
				in_taxonomy[a] = name_text_[a][above];
				in_pins[a] = name_text_[a][PinName(p, a)];
			}
			conflicts.Add("'" + name_text_[r][name] + "' (" + kLineageRanks[r].column + ") is under different " +
			              kLineageRanks[r - 1].column + " names in the taxonomy " + BracketedLineage(in_taxonomy, r) +
			              " and in the pins " + BracketedLineage(in_pins, r));
		}
	}
	conflicts.ThrowIfAny(TaxonomyRelation::kTaxonomyAndPins);
}

size_t TaxonomyStore::RowCount() const {
	return feature_ids_.size();
}

const std::string &TaxonomyStore::FeatureId(size_t row) const {
	return feature_ids_[row];
}

std::optional<size_t> TaxonomyStore::FindRow(std::string_view feature_id) const {
	auto it = row_of_id_.find(feature_id);
	if (it == row_of_id_.end()) {
		return std::nullopt;
	}
	return it->second;
}

NameId TaxonomyStore::Name(size_t row, size_t rank) const {
	return names_[row * kRanks + rank];
}

bool TaxonomyStore::IsInformative(size_t row) const {
	return Name(row, 0) != kMissingName;
}

size_t TaxonomyStore::NameCount(size_t rank) const {
	return name_text_[rank].size();
}

const std::string &TaxonomyStore::NameText(size_t rank, NameId name) const {
	return name_text_[rank][name];
}

NameId TaxonomyStore::Parent(size_t rank, NameId name) const {
	return parent_[rank][name];
}

const std::vector<LineageTruncation> &TaxonomyStore::Truncations() const {
	return truncations_;
}

const std::vector<size_t> &TaxonomyStore::WipedRows() const {
	return wiped_rows_;
}

size_t TaxonomyStore::PinCount() const {
	return pin_feature_ids_.size();
}

const std::string &TaxonomyStore::PinFeatureId(size_t pin) const {
	return pin_feature_ids_[pin];
}

NameId TaxonomyStore::PinName(size_t pin, size_t rank) const {
	return pin_names_[pin * kRanks + rank];
}

bool TaxonomyStore::IsPinInformative(size_t pin) const {
	return PinName(pin, 0) != kMissingName;
}

const std::vector<LineageTruncation> &TaxonomyStore::PinTruncations() const {
	return pin_truncations_;
}

const std::vector<size_t> &TaxonomyStore::WipedPins() const {
	return wiped_pins_;
}

} // namespace miint
