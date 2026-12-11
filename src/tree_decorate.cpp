#include "tree_decorate.hpp"

#include "TaxonomyDecorator.hpp"
#include "TaxonomyStore.hpp"
#include "TreeIndex.hpp"
#include "catalog_utils.hpp"
#include "id_column_utils.hpp"
#include "function_reference.hpp"
#include "miint_named_parameter.hpp"
#include "table_function_common.hpp"
#include "taxonomy_relation.hpp"
#include "tree_function_utils.hpp"
#include "tree_table_reader.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/common/exception/binder_exception.hpp"
#include "duckdb/common/sql_identifier.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/common/vector/flat_vector.hpp"

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace duckdb {

namespace {

constexpr size_t kRanks = miint::kLineageRanks.size();

constexpr char kDecorate[] = "tree_decorate";
constexpr char kDiagnostics[] = "tree_decorate_diagnostics";
constexpr char kScores[] = "tree_decorate_scores";
constexpr char kLineages[] = "tree_lineages";

// The tips below `node`, by ascending node. `node_at` is the index's nodes by preorder position.
std::vector<uint32_t> TipsBelow(const miint::TreeIndex &tree, const std::vector<uint32_t> &node_at, uint32_t node) {
	std::vector<uint32_t> tips;
	for (uint32_t p = tree.pre(node); p <= tree.last(node); p++) {
		if (tree.is_tip(node_at[p])) {
			tips.push_back(node_at[p]);
		}
	}
	std::sort(tips.begin(), tips.end());
	return tips;
}

template <class T>
void SetValue(Vector &out, idx_t row, const std::optional<T> &value) {
	if (value) {
		FlatVector::GetDataMutable<T>(out)[row] = *value;
		FlatVector::ValidityMutable(out).SetValid(row);
	} else {
		FlatVector::ValidityMutable(out).SetInvalid(row);
	}
}

// An id cell in the tree's name type, or NULL.
void SetId(Vector &out, idx_t row, const std::optional<std::string> &id, const LogicalType &type) {
	if (id) {
		EmitIdCell(out, row, *id, type);
	} else {
		FlatVector::ValidityMutable(out).SetInvalid(row);
	}
}

// =============================================================================
// tree_decorate, tree_decorate_diagnostics and tree_decorate_scores: one Bind and one InitGlobal,
// which reads the inputs and runs the stages; each function does so on its own, so the three agree
// when given the same relations, as they are, and the same parameters.
// =============================================================================

enum class DecorateOutput { kTree, kDiagnostics, kScores };

constexpr uint32_t kDefaultMinCount = 2;

struct DecorateBindData : public TableFunctionData {
	std::string tree;
	std::string taxonomy;
	// The pins relation, when given: known lineages for listed tips, in the taxonomy's schema.
	std::optional<std::string> pins;
	TreeColumns tree_columns;
	TaxonomyColumns taxonomy_columns;
	TaxonomyColumns pins_columns;
	uint32_t min_count = kDefaultMinCount;
	std::vector<std::string> bad_name_tokens;
	miint::CorrectionOptions correction;
};

struct DiagnosticRow {
	std::string_view kind;
	std::optional<std::string_view> rank;
	std::optional<std::string> name;
	std::optional<int64_t> node_index;
	std::optional<std::string> feature_id;
	std::optional<std::string> detail;
};

struct ScoreRow {
	const char *rank;
	std::string name;
	int64_t node_index;
	double f1;
	int64_t clade_count;
	int64_t informative_tip_count;
	int64_t total;
};

struct DecorateState : public GlobalTableFunctionState {
	// tree_decorate: the tree's rows, and per node its parent, whether it is a tip, and its label
	// ("" for none).
	TreeRows tree;
	std::vector<uint32_t> parent;
	std::vector<bool> is_tip;
	std::vector<std::string> labels;
	std::vector<DiagnosticRow> diagnostics;
	std::vector<ScoreRow> scores;
	idx_t next = 0;

	idx_t MaxThreads() const override {
		return 1;
	}
};

const char *NotPlacedDetail(miint::NotPlacedReason reason) {
	switch (reason) {
	case miint::NotPlacedReason::kNeverEligible:
		return "never eligible";
	case miint::NotPlacedReason::kNeverRankSafe:
		return "never rank-safe";
	case miint::NotPlacedReason::kBlockedByContiguity:
		return "blocked by contiguity";
	}
	throw InternalException("unknown NotPlacedReason");
}

template <const char *kFn, DecorateOutput kOutput>
unique_ptr<FunctionData> DecorateBind(ClientContext &context, TableFunctionBindInput &input,
                                      vector<LogicalType> &return_types, vector<Identifier> &names) {
	auto data = make_uniq<DecorateBindData>();
	data->tree = RelationNameArgument(input, 0, kFn, "tree");
	data->taxonomy = RelationNameArgument(input, 1, kFn, "taxonomy");

	// Schemas only: no rows are read until InitGlobal (docs/internals/architecture.md).
	data->tree_columns = BindTree(context, kFn, data->tree);
	RejectTreeAs(kFn, data->tree, data->taxonomy, "pass the taxonomy as a relation of its own");
	data->taxonomy_columns = BindTaxonomyColumns(
	    kFn, data->taxonomy, GetTableOrViewColumns(context, data->taxonomy, std::string(kFn) + ": taxonomy table"));
	// A VARCHAR tree matches ids of any type by their text. A typed tree takes only its own type: a
	// taxonomy id or a pin's is reported in the tree's type (feature_id in the diagnostics), which
	// another type's id cannot always be written in, and matching by text would miss ids that are
	// equal as values ('007' and 7).
	const auto &name_type = data->tree_columns.name_type;
	const auto require_tree_type = [&](const char *whose, const LogicalType &id_type) {
		if (name_type.id() != LogicalTypeId::VARCHAR && id_type != name_type) {
			throw BinderException("%s: %s feature_id is %s, but the tree's names are %s; cast feature_id to %s", kFn,
			                      whose, id_type.ToString(), name_type.ToString(), name_type.ToString());
		}
	};
	require_tree_type("the taxonomy's", data->taxonomy_columns.id_type);
	auto pins = input.named_parameters.find(Identifier("pins"));
	if (pins != input.named_parameters.end() && !pins->second.IsNull()) {
		const auto &name = data->pins.emplace(StringValue::Get(pins->second));
		RejectCTERelationName(input, name);
		RejectTreeAs(kFn, data->tree, name, "pass the pins as a relation of their own");
		data->pins_columns = BindTaxonomyColumns(
		    kFn, name, GetTableOrViewColumns(context, name, std::string(kFn) + ": pins table"), "pins");
		require_tree_type("the pins'", data->pins_columns.id_type);
	}

	auto min_count = input.named_parameters.find(Identifier("min_count"));
	if (min_count != input.named_parameters.end() && !min_count->second.IsNull()) {
		const int value = min_count->second.GetValue<int>();
		if (value < 1) {
			throw BinderException("%s: min_count must be at least 1, not %d", kFn, value);
		}
		data->min_count = static_cast<uint32_t>(value);
	}
	auto tokens = input.named_parameters.find(Identifier("bad_name_tokens"));
	if (tokens == input.named_parameters.end() || tokens->second.IsNull()) {
		data->bad_name_tokens = miint::DefaultBadNameTokens();
	} else {
		for (const auto &token : ListValue::GetChildren(tokens->second)) {
			if (token.IsNull()) {
				throw BinderException("%s: a bad-name token is NULL", kFn);
			}
			auto text = StringValue::Get(token);
			if (text.empty()) {
				throw BinderException("%s: a bad-name token is empty, which would match every name", kFn);
			}
			data->bad_name_tokens.push_back(std::move(text));
		}
	}
	auto &correction = data->correction;
	correction.recover_polyphyletic = GetBoolParam(input, "recover_polyphyletic", correction.recover_polyphyletic);
	correction.correct_binomials = GetBoolParam(input, "correct_binomials", correction.correct_binomials);
	correction.unique_names = GetBoolParam(input, "unique_names", correction.unique_names);

	auto add = [&](const char *name, const LogicalType &type) {
		names.emplace_back(name);
		return_types.push_back(type);
	};
	switch (kOutput) {
	case DecorateOutput::kTree:
		AddTreeOutputSchema(name_type, true, return_types, names);
		break;
	case DecorateOutput::kDiagnostics:
		add("kind", LogicalType::VARCHAR);
		add("rank", LogicalType::VARCHAR);
		add("name", LogicalType::VARCHAR);
		add("node_index", LogicalType::BIGINT);
		add("feature_id", name_type);
		add("detail", LogicalType::VARCHAR);
		break;
	case DecorateOutput::kScores:
		add("rank", LogicalType::VARCHAR);
		add("name", LogicalType::VARCHAR);
		add("node_index", LogicalType::BIGINT);
		add("f1", LogicalType::DOUBLE);
		add("clade_count", LogicalType::BIGINT);
		add("informative_tip_count", LogicalType::BIGINT);
		add("total", LogicalType::BIGINT);
		break;
	}
	return std::move(data);
}

// How a removed label's path disagreed with the taxonomy at the removal's rank, bare names and
// nodes by node_index: "P2 expected, P1 at node 6", "P2 expected, none on the path" or "already
// held, C1 at node 6".
std::string RemovalConflict(const miint::LabelRemoval &removal, const miint::TaxonomyStore &store,
                            const TreeRows &rows) {
	const size_t rank = removal.rank;
	const auto held = [&] {
		return store.NameText(rank, removal.held) + " at node " + std::to_string(rows.node_ids[removal.holder]);
	};
	switch (removal.conflict) {
	case miint::LabelConflict::kDifferentName:
		return store.NameText(rank, removal.expected) + " expected, " + held();
	case miint::LabelConflict::kNoName:
		return store.NameText(rank, removal.expected) + " expected, none on the path";
	case miint::LabelConflict::kRankTwice:
		return "already held, " + held();
	}
	throw InternalException("unknown LabelConflict");
}

// label_removed's detail: the removed label, then how its path disagreed.
std::string RemovalDetail(const miint::LabelRemoval &removal, const miint::TaxonomyStore &store, const TreeRows &rows) {
	return miint::FormatLabel(removal.label, store) + ": " + RemovalConflict(removal, store, rows);
}

// Recovery's error, a length missing on a path it measured (TaxonomyDecorator.hpp), as the SQL
// functions word it: with the way around it, and, when the tree has no branch_length column, so
// that every length reads as NULL, saying so. It is the one error an input can cause there, so it
// is told by its text, which names every node already; the SQL tests pin each wording.
std::string RecoveryErrorReason(const char *message, bool has_branch_length) {
	std::string reason = miint::ErrorReason(message, "RecoverPolyphyleticNames");
	if (!StringUtil::StartsWith(reason, "choosing a name for ")) {
		// The other errors are labels or lengths not one per node, which these functions never pass.
		throw InternalException("%s", message);
	}
	const std::string null_length = ", which is NULL";
	std::string fix = "; give it a length";
	if (!has_branch_length && StringUtil::EndsWith(reason, null_length)) {
		reason.resize(reason.size() - null_length.size());
		fix = ", but the tree has no branch_length column; give it one";
	}
	return reason + fix + ", or set recover_polyphyletic := false";
}

// The taxonomy and the pins, read and checked (TaxonomyStore's errors, prefixed with `fn`).
// Problems within one relation name it and point at taxonomy_violations over it, since the message
// lists only the first few; a conflict between the two is in neither alone, so it names both.
miint::TaxonomyStore ReadStore(ClientContext &context, const char *fn, const DecorateBindData &bind) {
	const auto read = [&](const std::string &relation, const TaxonomyColumns &columns, const char *kind) {
		std::vector<miint::TaxonomyRow> rows;
		std::vector<bool> id_null;
		ReadTaxonomy(context, fn, relation, columns, rows, id_null, kind);
		// TaxonomyStore sees a NULL id as the empty text it was read as, so it is named here.
		const auto null_id = std::find(id_null.begin(), id_null.end(), true);
		if (null_id != id_null.end()) {
			throw InvalidInputException("%s: %s '%s': row %d has a NULL feature_id", fn, kind, relation,
			                            static_cast<int64_t>(null_id - id_null.begin() + 1));
		}
		return rows;
	};
	const auto rows = read(bind.taxonomy, bind.taxonomy_columns, "taxonomy");
	std::vector<miint::TaxonomyRow> pins;
	if (bind.pins) {
		pins = read(*bind.pins, bind.pins_columns, "pins");
		// A pin naming nothing holds its tip to nothing, which no one means to give; a pin cleaning
		// empties is reported instead (pin_wiped), as a taxonomy row is.
		for (const auto &pin : pins) {
			if (std::none_of(pin.ranks.begin(), pin.ranks.end(), [](const auto &name) { return name.has_value(); })) {
				throw InvalidInputException("%s: pins '%s': feature_id '%s' has every rank NULL, so it pins nothing",
				                            fn, *bind.pins, pin.feature_id);
			}
		}
	}
	try {
		return miint::TaxonomyStore(rows, bind.bad_name_tokens, pins);
	} catch (const miint::TaxonomyProblemsError &e) {
		// The pointer is a call the user can copy and run, so the name in it is a SQL string literal,
		// with each ' doubled; the name shown before it is as given, as other errors show it.
		const auto pointer = [](const std::string &relation) {
			return " (taxonomy_violations(" + SQLString::ToString(relation) + ") lists every one)";
		};
		switch (e.Relation()) {
		case miint::TaxonomyRelation::kTaxonomy:
			throw InvalidInputException("%s: taxonomy '%s': %s", fn, bind.taxonomy, e.Message(pointer(bind.taxonomy)));
		case miint::TaxonomyRelation::kPins:
			throw InvalidInputException("%s: pins '%s': %s", fn, *bind.pins, e.Message(pointer(*bind.pins)));
		case miint::TaxonomyRelation::kTaxonomyAndPins:
			throw InvalidInputException("%s: taxonomy '%s' and pins '%s': %s", fn, bind.taxonomy, *bind.pins,
			                            e.Message(""));
		}
		throw InternalException("unknown TaxonomyRelation");
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: %s", fn, e.what());
	}
}

// What the inputs held that decoration passes over: lineages cleaning cut or emptied, ids on one
// side only, and the tree's own internal labels, which decoration replaces.
void AddInputDiagnostics(const miint::TaxonomyStore &store, const IndexedTreeRows &indexed,
                         const std::vector<uint32_t> &tips, const std::vector<std::optional<size_t>> &row_of_node,
                         std::vector<DiagnosticRow> &out) {
	const auto &tree = indexed.rows;
	for (const auto &cut : store.Truncations()) {
		out.push_back({"lineage_truncated", miint::kLineageRanks[cut.rank].column, std::nullopt, std::nullopt,
		               store.FeatureId(cut.row), cut.token});
	}
	for (const size_t row : store.WipedRows()) {
		out.push_back({"lineage_wiped", std::nullopt, std::nullopt, std::nullopt, store.FeatureId(row), std::nullopt});
	}
	std::vector<bool> row_on_tip(store.RowCount(), false);
	for (const uint32_t v : tips) {
		if (row_of_node[v]) {
			row_on_tip[*row_of_node[v]] = true;
		}
	}
	for (size_t row = 0; row < store.RowCount(); row++) {
		if (!row_on_tip[row]) {
			out.push_back(
			    {"taxonomy_without_tip", std::nullopt, std::nullopt, std::nullopt, store.FeatureId(row), std::nullopt});
		}
	}
	for (const uint32_t v : tips) {
		if (!row_of_node[v]) {
			out.push_back(
			    {"tip_without_taxonomy", std::nullopt, std::nullopt, std::nullopt, tree.names[v], std::nullopt});
		}
	}
	for (uint32_t v = 0; v < tree.names.size(); v++) {
		if (indexed.index.is_tip(v)) {
			continue;
		}
		for (const auto *text : {&tree.names[v], tree.labels.empty() ? nullptr : &tree.labels[v]}) {
			if (text && *text && !(*text)->empty()) {
				out.push_back(
				    {"internal_label_discarded", std::nullopt, std::nullopt, tree.node_ids[v], std::nullopt, **text});
			}
		}
	}
}

// What the stages passed over or changed, in stage order: names placed nowhere, inversions, then
// the names recovery replaced, the labels correction removed, the species binomial correction
// rewrote and the names uniquing numbered.
void AddStageDiagnostics(const miint::NameAssignment &assignment, const std::vector<miint::InvertedBackfill> &inverted,
                         const miint::CorrectedDecoration &corrected, const miint::TaxonomyStore &store,
                         const TreeRows &rows, std::vector<DiagnosticRow> &out) {
	for (const auto &name : assignment.NotPlaced()) {
		out.push_back({"name_not_placed", miint::kLineageRanks[name.rank].column, store.NameText(name.rank, name.name),
		               std::nullopt, std::nullopt, NotPlacedDetail(name.reason)});
	}
	for (const auto &inv : inverted) {
		out.push_back({"inverted_rank_backfill", miint::kLineageRanks[inv.rank].column,
		               store.NameText(inv.rank, inv.name), rows.node_ids[inv.node], std::nullopt,
		               "its nearest named ancestor, node " + std::to_string(rows.node_ids[inv.ancestor]) +
		                   ", is named at " + miint::kLineageRanks[inv.ancestor_rank].column});
	}
	for (const auto &r : corrected.recovered) {
		out.push_back({"name_recovered", miint::kLineageRanks[r.rank].column, store.NameText(r.rank, r.to),
		               rows.node_ids[r.node], std::nullopt, store.NameText(r.rank, r.from)});
	}
	for (const auto &removal : corrected.removals) {
		const auto &deepest = removal.label.back();
		out.push_back({"label_removed", miint::kLineageRanks[removal.rank].column,
		               store.NameText(deepest.rank, deepest.name), rows.node_ids[removal.node], std::nullopt,
		               RemovalDetail(removal, store, rows)});
	}
	for (const auto &b : corrected.binomials) {
		out.push_back({"binomial_corrected", miint::kLineageRanks[miint::kSpeciesRank].column, b.to,
		               rows.node_ids[b.node], std::nullopt, b.from});
	}
	for (const auto &numbered : corrected.numbered) {
		out.push_back({"name_made_unique", miint::kLineageRanks[numbered.rank].column,
		               miint::PartAt(corrected.labels[numbered.node], numbered.rank)->name,
		               rows.node_ids[numbered.node], std::nullopt, numbered.name});
	}
}

// A name as a label writes it: "g__Bacillus".
std::string RankedText(size_t rank, std::string name) {
	return miint::FormatLabel(std::vector<miint::LabelPart> {{rank, std::move(name)}});
}

// Why a pin is not held, as pin_not_held's detail starts, and the node the reason names, if any.
// `pinned` is the pin's name at check.rank, and `emitted` the output's there. Two reasons no SQL
// test reaches: a path with no name at a rank at or above its anchor (backfill fills every rank
// from a named node up to its nearest named ancestor), and an output with no name where no stage's
// record explains it (no stage takes a name off a path without one); the unit tests reach both
// outcomes.
std::pair<std::string, std::optional<int64_t>>
PinLossReason(const miint::PinCheck &check, const miint::PinInjection &injection,
              const miint::CorrectedDecoration &corrected, const miint::TaxonomyStore &store, const TreeRows &rows,
              const std::string &pinned, const std::optional<std::string> &emitted) {
	const auto id = [&](uint32_t v) {
		return std::to_string(rows.node_ids[v]);
	};
	// A node an injection or a check names, NULL for none.
	static_assert(miint::PinCheck::kNone == miint::PinInjection::kNone, "one no-node value for both records");
	const auto node = [&](uint32_t v) -> std::optional<int64_t> {
		return v == miint::PinInjection::kNone ? std::nullopt : std::optional<int64_t>(rows.node_ids[v]);
	};
	const char *column = miint::kLineageRanks[check.rank].column;
	switch (check.loss) {
	case miint::PinLoss::kNotInjected: {
		const char *injected_column = miint::kLineageRanks[injection.rank].column;
		switch (injection.outcome) {
		case miint::PinInjectionOutcome::kDisagrees:
			if (injection.node == miint::PinInjection::kNone) {
				return {std::string("not injected: the path names no ") + injected_column, std::nullopt};
			}
			return {"not injected: the path names " +
			            RankedText(injection.rank, store.NameText(injection.rank, injection.name)) + " at node " +
			            id(injection.node),
			        node(injection.node)};
		case miint::PinInjectionOutcome::kParentHoldsOtherNames:
			return {"not injected: the parent holds tips of other names, first " + *rows.names[injection.other_tip] +
			            " at " + injected_column + "; insert name-holders",
			        node(injection.node)};
		case miint::PinInjectionOutcome::kBelowHoldsOtherNames:
			return {"not injected: node " + id(injection.node) + " below the parent would lose " +
			            RankedText(injection.rank, store.NameText(injection.rank, injection.name)),
			        node(injection.node)};
		case miint::PinInjectionOutcome::kNoParent:
			return {"not injected: the tip is the root", std::nullopt};
		default:
			// CheckPins blames injection only for a pin on a tip that it neither injected nor
			// found held.
			throw InternalException("pin not held for want of injection, with injection outcome %d",
			                        static_cast<int>(injection.outcome));
		}
	}
	case miint::PinLoss::kLabelRemoved: {
		const auto &removal = corrected.removals[check.record];
		return {"correction removed node " + id(removal.node) + "'s label, " + RemovalDetail(removal, store, rows),
		        node(removal.node)};
	}
	case miint::PinLoss::kNameRecovered: {
		const auto &recovery = corrected.recovered[check.record];
		return {"recovery renamed " + RankedText(recovery.rank, store.NameText(recovery.rank, recovery.from)) + " to " +
		            RankedText(recovery.rank, store.NameText(recovery.rank, recovery.to)) + " at node " +
		            id(recovery.node),
		        node(recovery.node)};
	}
	case miint::PinLoss::kDiffers:
		return {(emitted ? "the output names " + RankedText(check.rank, *emitted)
		                 : std::string("the output names no ") + column) +
		            " where the pin names " + RankedText(check.rank, pinned),
		        node(check.node)};
	}
	throw InternalException("unknown PinLoss");
}

// The pins, after every other kind: those cleaning cut short or emptied (as lineage_truncated and
// lineage_wiped), those on no tip, then the final check's pins not held and held as a form; each
// kind by pin. `checks` is CheckPins' over `injections`, `corrected` and `emitted`.
void AddPinDiagnostics(const miint::TaxonomyStore &store, const std::vector<miint::PinInjection> &injections,
                       const std::vector<miint::PinCheck> &checks, const miint::CorrectedDecoration &corrected,
                       const miint::EmittedLineages &emitted, const TreeRows &rows, std::vector<DiagnosticRow> &out) {
	for (const auto &cut : store.PinTruncations()) {
		out.push_back({"pin_truncated", miint::kLineageRanks[cut.rank].column, std::nullopt, std::nullopt,
		               store.PinFeatureId(cut.row), cut.token});
	}
	for (const size_t pin : store.WipedPins()) {
		out.push_back({"pin_wiped", std::nullopt, std::nullopt, std::nullopt, store.PinFeatureId(pin), std::nullopt});
	}
	for (size_t pin = 0; pin < checks.size(); pin++) {
		if (checks[pin].outcome == miint::PinCheckOutcome::kNoTip) {
			out.push_back(
			    {"pin_without_tip", std::nullopt, std::nullopt, std::nullopt, store.PinFeatureId(pin), std::nullopt});
		}
	}
	// The name each part uniquing numbered had before it, by node and rank, which a pin is held to.
	std::unordered_map<uint64_t, const std::string *> unnumbered;
	for (const auto &numbering : corrected.numbered) {
		unnumbered.emplace(uint64_t(numbering.node) * kRanks + numbering.rank, &numbering.name);
	}
	// A pinned tip's emitted names, as output, by rank (nullopt for none); and the name a pin is
	// checked against, with uniquing's number taken off.
	const auto emitted_names = [&](uint32_t tip) {
		const auto found = std::lower_bound(emitted.tips.begin(), emitted.tips.end(), tip);
		const auto &holders = emitted.holders[found - emitted.tips.begin()];
		std::array<std::optional<std::string>, kRanks> names;
		std::array<std::optional<std::string>, kRanks> checked;
		for (size_t r = 0; r < kRanks; r++) {
			if (holders[r] != miint::EmittedLineages::kNone) {
				names[r] = miint::PartAt(corrected.labels[holders[r]], r)->name;
				const auto before = unnumbered.find(uint64_t(holders[r]) * kRanks + r);
				checked[r] = before == unnumbered.end() ? *names[r] : *before->second;
			}
		}
		return std::pair {names, checked};
	};
	const auto lineage_text = [](const std::array<std::optional<std::string>, kRanks> &names) {
		std::vector<miint::LabelPart> parts;
		for (size_t r = 0; r < kRanks; r++) {
			if (names[r]) {
				parts.push_back({r, *names[r]});
			}
		}
		return parts.empty() ? std::string("none") : miint::FormatLabel(parts);
	};
	const auto pin_names = [&](size_t pin) {
		std::array<std::optional<std::string>, kRanks> names;
		for (size_t r = 0; r < kRanks && store.PinName(pin, r) != miint::kMissingName; r++) {
			names[r] = store.NameText(r, store.PinName(pin, r));
		}
		return names;
	};
	for (const auto outcome : {miint::PinCheckOutcome::kNotHeld, miint::PinCheckOutcome::kHeldAsForm}) {
		for (size_t pin = 0; pin < checks.size(); pin++) {
			const auto &check = checks[pin];
			if (check.outcome != outcome) {
				continue;
			}
			const auto pinned = pin_names(pin);
			const auto [names, checked] = emitted_names(injections[pin].tip);
			const char *column = miint::kLineageRanks[check.rank].column;
			if (outcome == miint::PinCheckOutcome::kNotHeld) {
				const auto [reason, node] = PinLossReason(check, injections[pin], corrected, store, rows,
				                                          *pinned[check.rank], names[check.rank]);
				out.push_back({"pin_not_held", column, *pinned[check.rank], node, store.PinFeatureId(pin),
				               reason + "; pin: " + lineage_text(pinned) + "; emitted: " + lineage_text(names)});
				continue;
			}
			// The forms: the ranks whose name holds the pin's without being it.
			std::array<std::optional<std::string>, kRanks> forms;
			for (size_t r = check.rank; r < kRanks && pinned[r]; r++) {
				if (*checked[r] != *pinned[r]) {
					forms[r] = names[r];
				}
			}
			out.push_back({"pin_held_as_form", column, *pinned[check.rank], rows.node_ids[check.node],
			               store.PinFeatureId(pin), lineage_text(forms)});
		}
	}
}

// The tree_decorate_diagnostics call that reruns this decoration, for the user to paste: the
// relations as SQL string literals, then each parameter not at its default.
std::string DiagnosticsCall(const DecorateBindData &bind) {
	const auto boolean = [](bool value) {
		return value ? "true" : "false";
	};
	std::string call = std::string(kDiagnostics) + "(" + SQLString::ToString(bind.tree) + ", " +
	                   SQLString::ToString(bind.taxonomy) + ", pins := " + SQLString::ToString(*bind.pins);
	if (bind.min_count != kDefaultMinCount) {
		call += ", min_count := " + std::to_string(bind.min_count);
	}
	if (bind.bad_name_tokens != miint::DefaultBadNameTokens()) {
		call += ", bad_name_tokens := [";
		for (size_t i = 0; i < bind.bad_name_tokens.size(); i++) {
			call += (i ? ", " : "") + SQLString::ToString(bind.bad_name_tokens[i]);
		}
		call += "]";
	}
	const miint::CorrectionOptions defaults;
	if (bind.correction.recover_polyphyletic != defaults.recover_polyphyletic) {
		call += std::string(", recover_polyphyletic := ") + boolean(bind.correction.recover_polyphyletic);
	}
	if (bind.correction.correct_binomials != defaults.correct_binomials) {
		call += std::string(", correct_binomials := ") + boolean(bind.correction.correct_binomials);
	}
	if (bind.correction.unique_names != defaults.unique_names) {
		call += std::string(", unique_names := ") + boolean(bind.correction.unique_names);
	}
	return call + ")";
}

template <const char *kFn, DecorateOutput kOutput>
unique_ptr<GlobalTableFunctionState> DecorateInit(ClientContext &context, TableFunctionInitInput &input) {
	auto &bind = input.bind_data->Cast<DecorateBindData>();
	auto state = make_uniq<DecorateState>();

	const auto store = ReadStore(context, kFn, bind);
	// tree_decorate returns the branch lengths, and recovery measures paths with them.
	auto read = ReadTree(context, kFn, bind.tree, bind.tree_columns,
	                     kOutput == DecorateOutput::kTree || bind.correction.recover_polyphyletic, "decorated");
	const auto tips = CheckTipNames(kFn, bind.tree, read);
	auto &rows = read.rows;
	const size_t n = rows.names.size();
	std::vector<std::optional<size_t>> row_of_node(n);
	for (const uint32_t v : tips) {
		row_of_node[v] = store.FindRow(*rows.names[v]);
	}
	// Each tip's pin, found by its name's text as its row is; read only when there are pins.
	std::vector<std::optional<size_t>> pin_of_node;
	if (store.PinCount() > 0) {
		std::unordered_map<std::string_view, size_t> pin_of_id;
		for (size_t pin = 0; pin < store.PinCount(); pin++) {
			pin_of_id.emplace(store.PinFeatureId(pin), pin);
		}
		pin_of_node.resize(n);
		for (const uint32_t v : tips) {
			const auto found = pin_of_id.find(*rows.names[v]);
			if (found != pin_of_id.end()) {
				pin_of_node[v] = found->second;
			}
		}
	}
	if (kOutput == DecorateOutput::kDiagnostics) {
		AddInputDiagnostics(store, read, tips, row_of_node, state->diagnostics);
	}

	// Decoration takes the index over; from here on the tree is read through index->Tree().
	std::optional<miint::CladeCountIndex> index;
	std::optional<miint::DecorateResult> result;
	try {
		index.emplace(std::move(read.index), store, row_of_node);
		result.emplace(miint::Decorate(*index, store, bind.min_count, row_of_node, pin_of_node));
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: the tree '%s' cannot be decorated: %s", kFn, bind.tree, e.what());
	}
	const auto &indexed = index->Tree();
	// Each function runs the correction stages, so the three agree, the stages' errors included.
	miint::CorrectedDecoration corrected;
	try {
		corrected = miint::CorrectDecoration(std::move(result->labels), store, indexed, bind.correction,
		                                     rows.branch_lengths, &rows.node_ids);
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: %s", kFn, RecoveryErrorReason(e.what(), bind.tree_columns.has_branch_length));
	}
	// The final check, after every stage. A pin not held stops tree_decorate and
	// tree_decorate_scores, whose output would not hold it, and is a row of the diagnostics, which
	// list every one.
	miint::EmittedLineages emitted;
	std::vector<miint::PinCheck> checks;
	if (store.PinCount() > 0) {
		emitted = miint::EmitLineages(indexed, corrected.labels);
		checks = miint::CheckPins(result->pins, corrected, emitted, store, indexed);
	}
	const auto not_held = std::count_if(checks.begin(), checks.end(), [](const miint::PinCheck &check) {
		return check.outcome == miint::PinCheckOutcome::kNotHeld;
	});
	if (kOutput != DecorateOutput::kDiagnostics && not_held > 0) {
		throw InvalidInputException("%s: %d of %d %s not held (%s lists each, kind 'pin_not_held')", kFn,
		                            static_cast<int64_t>(not_held), static_cast<int64_t>(store.PinCount()),
		                            store.PinCount() == 1 ? "pin" : "pins", DiagnosticsCall(bind));
	}

	switch (kOutput) {
	case DecorateOutput::kTree:
		state->parent.resize(n);
		state->is_tip.resize(n);
		state->labels.resize(n);
		for (uint32_t v = 0; v < n; v++) {
			state->parent[v] = indexed.parent(v);
			state->is_tip[v] = indexed.is_tip(v);
			if (!indexed.is_tip(v)) {
				state->labels[v] = miint::FormatLabel(corrected.labels[v]);
			}
		}
		state->tree = std::move(rows);
		break;
	case DecorateOutput::kDiagnostics:
		AddStageDiagnostics(result->assignment, result->inverted, corrected, store, rows, state->diagnostics);
		AddPinDiagnostics(store, result->pins, checks, corrected, emitted, rows, state->diagnostics);
		break;
	case DecorateOutput::kScores:
		for (const auto &s : result->assignment.Scores()) {
			state->scores.push_back({miint::kLineageRanks[s.rank].column, store.NameText(s.rank, s.name),
			                         rows.node_ids[s.node], miint::F1Score::ScoreForReport(s.c, s.m, s.total), s.c, s.m,
			                         s.total});
		}
		break;
	}
	return std::move(state);
}

// How many rows the next output chunk holds, `next` rows of `rows` having been emitted.
idx_t NextBlock(idx_t next, size_t rows) {
	return std::min<idx_t>(STANDARD_VECTOR_SIZE, rows - next);
}

void DecorateTreeExecute(ClientContext &, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind = data_p.bind_data->Cast<DecorateBindData>();
	auto &state = data_p.global_state->Cast<DecorateState>();
	const auto &tree = state.tree;
	const auto &name_type = bind.tree_columns.name_type;
	const idx_t count = NextBlock(state.next, tree.node_ids.size());
	auto node_index = FlatVector::GetDataMutable<int64_t>(output.data[0]);
	auto is_tip = FlatVector::GetDataMutable<bool>(output.data[5]);
	for (idx_t i = 0; i < count; i++) {
		const auto v = static_cast<uint32_t>(state.next + i);
		node_index[i] = tree.node_ids[v];
		if (state.is_tip[v]) {
			SetId(output.data[1], i, tree.names[v], name_type);
		} else if (name_type.id() == LogicalTypeId::VARCHAR) {
			// Internal nodes are unnamed: '' in a VARCHAR tree, as read_newick writes them.
			EmitIdCell(output.data[1], i, "", name_type);
		} else {
			FlatVector::ValidityMutable(output.data[1]).SetInvalid(i);
		}
		SetValue(output.data[2], i, tree.branch_lengths[v]);
		SetValue(output.data[3], i, tree.edge_ids[v]);
		const uint32_t parent = state.parent[v];
		SetValue(output.data[4], i,
		         parent == miint::TreeIndex::NO_PARENT ? std::nullopt : std::optional<int64_t>(tree.node_ids[parent]));
		is_tip[i] = state.is_tip[v];
		SetResultTextCell(output.data[6], i,
		                  state.labels[v].empty() ? std::nullopt : std::optional<std::string_view>(state.labels[v]));
	}
	state.next += count;
	output.SetChildCardinality(count);
}

void DecorateDiagnosticsExecute(ClientContext &, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind = data_p.bind_data->Cast<DecorateBindData>();
	auto &state = data_p.global_state->Cast<DecorateState>();
	const idx_t count = NextBlock(state.next, state.diagnostics.size());
	for (idx_t i = 0; i < count; i++) {
		const auto &row = state.diagnostics[state.next + i];
		SetResultTextCell(output.data[0], i, row.kind);
		SetResultTextCell(output.data[1], i, row.rank);
		SetResultTextCell(output.data[2], i, row.name);
		SetValue(output.data[3], i, row.node_index);
		SetId(output.data[4], i, row.feature_id, bind.tree_columns.name_type);
		SetResultTextCell(output.data[5], i, row.detail);
	}
	state.next += count;
	output.SetChildCardinality(count);
}

void DecorateScoresExecute(ClientContext &, TableFunctionInput &data_p, DataChunk &output) {
	auto &state = data_p.global_state->Cast<DecorateState>();
	const idx_t count = NextBlock(state.next, state.scores.size());
	for (idx_t i = 0; i < count; i++) {
		const auto &row = state.scores[state.next + i];
		SetResultTextCell(output.data[0], i, row.rank);
		SetResultTextCell(output.data[1], i, row.name);
		FlatVector::GetDataMutable<int64_t>(output.data[2])[i] = row.node_index;
		FlatVector::GetDataMutable<double>(output.data[3])[i] = row.f1;
		FlatVector::GetDataMutable<int64_t>(output.data[4])[i] = row.clade_count;
		FlatVector::GetDataMutable<int64_t>(output.data[5])[i] = row.informative_tip_count;
		FlatVector::GetDataMutable<int64_t>(output.data[6])[i] = row.total;
	}
	state.next += count;
	output.SetChildCardinality(count);
}

template <const char *kFn, DecorateOutput kOutput>
TableFunction DecorateFunction(table_function_t execute) {
	TableFunction tf(kFn, {LogicalType::VARCHAR, LogicalType::VARCHAR}, execute, DecorateBind<kFn, kOutput>,
	                 DecorateInit<kFn, kOutput>);
	AddNamedParameter(tf, "min_count", LogicalType::INTEGER);
	AddNamedParameter(tf, "bad_name_tokens", LogicalType::LIST(LogicalType::VARCHAR));
	AddNamedParameter(tf, "recover_polyphyletic", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "correct_binomials", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "unique_names", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "pins", LogicalType::VARCHAR);
	return tf;
}

// =============================================================================
// tree_lineages
// =============================================================================

struct LineagesBindData : public TableFunctionData {
	std::string tree;
	TreeColumns columns;
	bool allow_repeated_ranks = false;
};

struct LineagesState : public GlobalTableFunctionState {
	std::vector<std::optional<std::string>> names;
	// Each node's label, read; empty for a tip.
	std::vector<std::vector<miint::LabelPart>> labels;
	miint::EmittedLineages lineages;
	idx_t next = 0;

	idx_t MaxThreads() const override {
		return 1;
	}
};

unique_ptr<FunctionData> LineagesBind(ClientContext &context, TableFunctionBindInput &input,
                                      vector<LogicalType> &return_types, vector<Identifier> &names) {
	auto data = make_uniq<LineagesBindData>();
	data->tree = RelationNameArgument(input, 0, kLineages, "tree");
	// Schemas only: no rows are read until InitGlobal (docs/internals/architecture.md).
	data->columns = BindTree(context, kLineages, data->tree);
	data->allow_repeated_ranks = GetBoolParam(input, "allow_repeated_ranks", false);

	names.emplace_back("feature_id");
	return_types.push_back(data->columns.name_type);
	for (const auto &rank : miint::kLineageRanks) {
		names.emplace_back(rank.column);
		return_types.push_back(LogicalType::VARCHAR);
	}
	return std::move(data);
}

unique_ptr<GlobalTableFunctionState> LineagesInit(ClientContext &context, TableFunctionInitInput &input) {
	auto &bind = input.bind_data->Cast<LineagesBindData>();
	auto state = make_uniq<LineagesState>();
	auto tree = ReadTree(context, kLineages, bind.tree, bind.columns, false, "read");
	CheckTipNames(kLineages, bind.tree, tree);

	const auto *texts = LabelTexts(bind.columns, tree.rows);
	const size_t n = tree.rows.names.size();
	state->labels.resize(n);
	for (uint32_t v = 0; texts && v < n; v++) {
		const auto &text = (*texts)[v];
		if (tree.index.is_tip(v) || !text || text->empty()) {
			continue;
		}
		try {
			state->labels[v] = miint::ParseNodeLabel(*text);
		} catch (const std::invalid_argument &e) {
			throw InvalidInputException("%s: the label of node %d in tree '%s' cannot be read: %s", kLineages,
			                            tree.rows.node_ids[v], bind.tree,
			                            miint::ErrorReason(e.what(), "ParseNodeLabel"));
		}
	}
	state->lineages = miint::EmitLineages(tree.index, state->labels);

	const auto &repeats = state->lineages.repeats;
	if (!repeats.empty() && !bind.allow_repeated_ranks) {
		const auto &repeat = repeats.front();
		const uint32_t tip = TipsBelow(tree.index, miint::PreorderNodes(tree.index), repeat.node).front();
		throw InvalidInputException(
		    "%s: tip '%s' has two names at %s on its path: '%s' at node %d and '%s' at node %d; pass "
		    "allow_repeated_ranks := true to take the shallower",
		    kLineages, *tree.rows.names[tip], miint::kLineageRanks[repeat.rank].column,
		    miint::PartAt(state->labels[repeat.ancestor], repeat.rank)->name, tree.rows.node_ids[repeat.ancestor],
		    miint::PartAt(state->labels[repeat.node], repeat.rank)->name, tree.rows.node_ids[repeat.node]);
	}
	state->names = std::move(tree.rows.names);
	return std::move(state);
}

void LineagesExecute(ClientContext &, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind = data_p.bind_data->Cast<LineagesBindData>();
	auto &state = data_p.global_state->Cast<LineagesState>();
	const auto &lineages = state.lineages;
	const idx_t count = NextBlock(state.next, lineages.tips.size());
	for (idx_t i = 0; i < count; i++) {
		const size_t t = state.next + i;
		SetId(output.data[0], i, state.names[lineages.tips[t]], bind.columns.name_type);
		for (size_t r = 0; r < kRanks; r++) {
			const uint32_t holder = lineages.holders[t][r];
			SetResultTextCell(output.data[r + 1], i,
			                  holder == miint::EmittedLineages::kNone
			                      ? std::nullopt
			                      : std::optional<std::string_view>(miint::PartAt(state.labels[holder], r)->name));
		}
	}
	state.next += count;
	output.SetChildCardinality(count);
}

} // namespace

void TreeDecorateFunctions::Register(ExtensionLoader &loader) {
	::miint::reference::Register(loader, DecorateFunction<kDecorate, DecorateOutput::kTree>(DecorateTreeExecute));
	::miint::reference::Register(
	    loader, DecorateFunction<kDiagnostics, DecorateOutput::kDiagnostics>(DecorateDiagnosticsExecute));
	::miint::reference::Register(loader, DecorateFunction<kScores, DecorateOutput::kScores>(DecorateScoresExecute));
	TableFunction lineages(kLineages, {LogicalType::VARCHAR}, LineagesExecute, LineagesBind, LineagesInit);
	AddNamedParameter(lineages, "allow_repeated_ranks", LogicalType::BOOLEAN);
	::miint::reference::Register(loader, std::move(lineages));
}

} // namespace duckdb
