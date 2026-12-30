#pragma once

#include "TreeIndex.hpp"
#include "catalog_utils.hpp"
#include "miint_streaming_query.hpp"
#include "quote_names.hpp"

#include "duckdb/common/types/data_chunk.hpp"
#include "duckdb/common/types/validity_mask.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/main/connection.hpp"

#include <cstdint>
#include <functional>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Shared by the table functions that take a tree, and the relations that go with it, by name.

namespace duckdb {

// The type of `column` among a relation's columns, matched case-insensitively as DuckDB
// matches column names.
bool FindColumnType(const TableOrViewColumns &columns, const std::string &column, LogicalType &type);

// The type of the tree's `name` column, the type tip names are matched in. Throws
// BinderException, naming `fn`, when there is no such column or it is not an id type
// (VARCHAR, BIGINT or UUID).
LogicalType TipNameType(const char *fn, const std::string &tree_table, const TableOrViewColumns &tree_columns);

// Each relation argument is read in a projection of its own, so passing one relation in two roles
// would read it twice, and a volatile view could give the two reads different rows. Throws
// BinderException "<fn>: '<relation>' is the <role> table; <remedy>" when `relation` names
// `role_relation` (identifiers are case-insensitive).
void RejectRelationAs(const char *fn, const char *role, const std::string &role_relation, const std::string &relation,
                      const char *remedy);

// RejectRelationAs for the tree: "<fn>: '<relation>' is the tree table; <remedy>".
void RejectTreeAs(const char *fn, const std::string &tree_table, const std::string &relation, const char *remedy);

// One read of `columns` (each an expression and the type it was bound with) from a relation, at
// execution, streamed over a helper connection (docs/internals/reading-tables-views.md), for a
// caller that takes the chunks as it needs them. `fn` names the function in errors. The
// expressions are spliced into the SQL as they are, and an error names a column by its
// expression, so pass constants of your own (a column name, or a cast of one), never
// anything a user supplied; the relation's name is quoted.
//
// Bind fixed the output types, so a column read with another type is refused rather than
// emitted under the old one (CheckBoundType, which says why). That error names the relation
// "<kind> '<relation>'" ("tree table 'tree'"), or "'<relation>'" without a kind.
class RelationStream {
public:
	RelationStream(ClientContext &context, const char *fn, const std::string &relation,
	               const std::vector<std::pair<std::string, LogicalType>> &columns, const char *kind = nullptr);

	// The next non-empty chunk, or null once the rows have run out, on every later call too. Checks for an
	// interrupt.
	unique_ptr<DataChunk> Next();

private:
	void CheckRead();

	ClientContext &context;
	const char *fn;
	const std::string relation;
	Connection conn;
	unique_ptr<StreamingQuery> stream; // null once the rows have run out
};

// Reads a relation as RelationStream does, whose arguments these are, and hands each chunk to `consume`.
void ReadRelation(ClientContext &context, const char *fn, const std::string &relation,
                  const std::vector<std::pair<std::string, LogicalType>> &columns,
                  const std::function<void(DataChunk &)> &consume, const char *kind = nullptr);

// At bind, the type of an id column of a relation whose values name tips by their text: the relation
// must exist and have `column`, of an id type. `kind` names the relation in errors ("tips table"), and
// `values` the column's values in the type error ("tip names").
LogicalType BindIdColumn(ClientContext &context, const char *fn, const std::string &relation, const char *kind,
                         const char *column, const std::string &values);

// The distinct non-NULL values of an id column (`column`, bound as `type`, an id type) of a
// relation, as text (ExtractIdColumnAsStrings), read once through ReadRelation, whose `kind` this is.
// `column` goes into the SQL as it is, so it must be the caller's own literal, as ReadRelation says.
std::set<std::string> ReadIdTexts(ClientContext &context, const char *fn, const std::string &relation,
                                  const std::string &column, const LogicalType &type, const char *kind);

// "'a', 'b', ... (n more)": the first ten names, quoted; shared with the DuckDB-free tree code.
using miint::QuoteSome;

// The tip a name names, and how many tips carry it (0: none; more than 1: ambiguous).
struct TipMatch {
	uint32_t node = 0;
	uint32_t count = 0;
};
// Node-based: a reference to an entry stays valid while the map grows, which callers that
// keep pointers to entries rely on.
using TipMatches = std::unordered_map<std::string, TipMatch>;

struct IndexedTree {
	miint::TreeIndex index;
	// The caller's node_index of each node of the index: ascending and distinct, so
	// miint::DenseTree::Find maps an id back to its node.
	std::vector<int64_t> node_ids;
};

// Read the tree once (ReadTreeArrays), keeping only the names that are keys of `tips`, and
// index it under `policy`; then fill in each name's TipMatch. Internal nodes are never
// matched. `name_type` is the type Bind saw for the tree's name column, which the read
// checks. A tree that cannot be numbered or indexed, or whose name column has changed
// type, is an InvalidInputException, "<fn>: the tree '<tree_table>' cannot be <use>: <why>".
IndexedTree ReadIndexedTree(ClientContext &context, const char *fn, const std::string &tree_table, TipMatches &tips,
                            const LogicalType &name_type, miint::LengthPolicy policy, const char *use);

// Throws InvalidInputException when a name names more than one tip, ending the message
// "<who> must name exactly one tip".
void RequireUnambiguousTips(const char *fn, const std::string &tree_table, const TipMatches &tips, const char *who);

// How many threads to run when `items` are claimed `per_claim` at a time: one per claim,
// at most the scheduler's thread count, and at least one.
idx_t ThreadsForClaims(ClientContext &context, idx_t items, idx_t per_claim);

// Write a distance into row `row` of a DOUBLE output vector's data and validity: NULL when
// it is unknown.
inline void SetDistance(double *data, ValidityMask &validity, idx_t row, const std::optional<double> &distance) {
	if (distance) {
		data[row] = *distance;
		validity.SetValid(row);
	} else {
		validity.SetInvalid(row);
	}
}

// =============================================================================
// A tree read whole, every row kept as it was read, for a function that returns the rows or
// reads their labels.
// =============================================================================

// A tree table's columns, as bound.
struct TreeColumns {
	// VARCHAR, BIGINT or UUID: the type tip names are matched and emitted in.
	LogicalType name_type;
	bool has_label = false;
	bool has_branch_length = false;
	bool has_edge_id = false;
};

// BindTreeOutput's checks, but `name` is required (a tip's name is its id), and branch_length and
// edge_id are noted, for a function that returns every row with its node_index and those columns
// as they were, where the functions BindTreeOutput serves build a NewickTree and number its nodes
// anew.
TreeColumns BindTree(ClientContext &context, const char *fn, const std::string &tree);

// A tree's rows, by dense index (ascending node_index).
struct TreeRows {
	std::vector<int64_t> node_ids;
	// Each node's name as text (as ExtractIdColumnAsStrings writes it); nullopt for NULL.
	std::vector<std::optional<std::string>> names;
	// Each node's label; empty when the tree has no label column.
	std::vector<std::optional<std::string>> labels;
	// branch_length and edge_id as read, for a function that returns the rows; empty otherwise.
	std::vector<std::optional<double>> branch_lengths;
	std::vector<std::optional<int64_t>> edge_ids;
};

// A tree's index and its rows, apart, since decoration takes the index over (CladeCountIndex).
struct IndexedTreeRows {
	miint::TreeIndex index;
	TreeRows rows;
};

// Read a tree once, each column checked against its bound type (ReadRelation), number its rows
// by node_index (DenseTree) and index it; with `row_values`, keep branch_length and edge_id too.
// A tree that cannot be numbered or indexed is "<fn>: the tree '<tree>' cannot be <use>: <why>".
// The index is built without lengths (each is 0), so its distances mean nothing: a length is read
// from `rows.branch_lengths`.
IndexedTreeRows ReadTree(ClientContext &context, const char *fn, const std::string &tree, const TreeColumns &columns,
                         bool row_values, const char *use);

// A tip's name is its id, so it is never NULL or empty and is on one tip only. Returns the tips by
// ascending node.
std::vector<uint32_t> CheckTipNames(const char *fn, const std::string &tree_name, const IndexedTreeRows &tree);

// The texts an internal node's label is read from: the label column when the tree has one, and
// otherwise a VARCHAR tree's names; nullptr for a typed tree with no label column, whose names are
// ids, never labels.
std::vector<std::optional<std::string>> *LabelTexts(const TreeColumns &columns, TreeRows &rows);

} // namespace duckdb
