// A second, independent check of CladeCountIndex and AssignNames: the same counts computed by
// a recursive CTE that walks parent links over (node, parent) and (tip, rank, name) tables in
// an in-process DuckDB, then groups, and from them rank safety, the contiguity rule and the
// fold as joins and window functions. The C++ finds a subtree by preorder ranges and binary
// searches, and a name's nodes by walking up from its lowest ones, so an indexing off-by-one
// or a missed candidate cannot hide in both.
//
// "tree_decorate, tree_decorate_scores and tree_lineages agree with the stages" holds the SQL
// functions to the C++ stages on the same kind of cases: what they return must be what
// AssignNames, Decorate, CorrectDecoration and EmitLineages give, under the tree's own node_index
// values.

#include <catch2/catch_test_macros.hpp>

#include "TaxonomyDecorator.hpp"
#include "TaxonomyStore.hpp"
#include "taxonomy_decorator_fixtures.hpp"

#include "duckdb/common/sql_identifier.hpp"
#include "duckdb/common/types/value.hpp"
#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"

#include <algorithm>
#include <cstdint>
#include <map>
#include <optional>
#include <random>
#include <string>
#include <tuple>
#include <vector>

using namespace miint;
using namespace miint::test;

namespace {

void Exec(duckdb::Connection &con, const std::string &sql) {
	auto result = con.Query(sql);
	INFO(sql << ": " << result->GetError());
	REQUIRE_FALSE(result->HasError());
}

// Each row of a query's result, as its columns read as uint32.
template <class F>
void ForEachRow(duckdb::Connection &con, const std::string &sql, F f) {
	auto result = con.Query(sql);
	INFO(sql << ": " << result->GetError());
	REQUIRE_FALSE(result->HasError());
	while (auto chunk = result->Fetch()) {
		for (duckdb::idx_t row = 0; row < chunk->size(); row++) {
			f([&](duckdb::idx_t col) { return chunk->GetValue(col, row).GetValue<uint32_t>(); });
		}
	}
}

// Replaces the tables' contents with one case: every node and its parent, and one row per
// named rank of every informative tip.
void Load(duckdb::Connection &con, const TaxonomyCase &c, const TaxonomyStore &store) {
	Exec(con, "DELETE FROM tree");
	Exec(con, "DELETE FROM tip_name");
	std::string nodes = "INSERT INTO tree VALUES ";
	std::string names;
	for (uint32_t v = 0; v < c.tree.parent.size(); v++) {
		const uint32_t parent = c.tree.parent[v];
		nodes += (v ? ", (" : "(") + std::to_string(v) + ", " +
		         (parent == kNoParent ? std::string("NULL") : std::to_string(parent)) + ")";
		const auto &row = c.row_of_node[v];
		if (!row || !store.IsInformative(*row)) {
			continue;
		}
		for (size_t r = 0; r < kRanks; r++) {
			const NameId name = store.Name(*row, r);
			if (name != kMissingName) {
				names += (names.empty() ? "(" : ", (") + std::to_string(v) + ", " + std::to_string(r) + ", " +
				         std::to_string(name) + ")";
			}
		}
	}
	Exec(con, nodes);
	if (!names.empty()) {
		Exec(con, "INSERT INTO tip_name VALUES " + names);
	}
}

// The counts both tests read, as CTEs: every informative tip (one with a tip_name row) paired
// with itself and each of its ancestors (up), the same for every tip, informative or not, a tip
// being a node that is no node's parent (every_up), and from them each node's count of each name
// (counts), of informative tips (informative) and of all tips (tips), and each name's total
// (totals).
const char *kCounts = R"(
WITH RECURSIVE up(tip, node) AS (
    SELECT DISTINCT node, node FROM tip_name
    UNION ALL
    SELECT up.tip, tree.parent FROM up JOIN tree ON tree.node = up.node WHERE tree.parent IS NOT NULL
),
every_up(tip, node) AS (
    SELECT node, node FROM tree WHERE node NOT IN (SELECT parent FROM tree WHERE parent IS NOT NULL)
    UNION ALL
    SELECT every_up.tip, tree.parent FROM every_up JOIN tree ON tree.node = every_up.node
    WHERE tree.parent IS NOT NULL
),
counts AS (
    SELECT up.node, t.rank, t.name, count(*) AS c FROM up JOIN tip_name t ON t.node = up.tip
    GROUP BY up.node, t.rank, t.name
),
informative AS (SELECT node, count(*) AS m FROM up GROUP BY node),
tips AS (SELECT node, count(*) AS tip_count FROM every_up GROUP BY node),
totals AS (SELECT rank, name, count(*) AS total FROM tip_name GROUP BY rank, name)
)";

// After kCounts: rank safety, the contiguity rule and the fold. MIN_COUNT is replaced by the
// case's min_count, and each STRAIN_RANK by kStrainRank.
//
// The fold orders by F1 as a double, which is exact here: 2c and total + m are integers of at
// most 100, division is correctly rounded, so equal fractions give equal doubles, and two
// different fractions with denominators that small differ by at least 1/10^4, far more than a
// rounding error.
const char *kAssign = R"(
-- Postorder, children in ascending index: a node's path of zero-padded indices from the root,
-- ended by '~', sorts after every descendant's path and before a later sibling's.
, paths(node, path) AS (
    SELECT node, lpad(node::VARCHAR, 6, '0') FROM tree WHERE parent IS NULL
    UNION ALL
    SELECT tree.node, paths.path || '/' || lpad(tree.node::VARCHAR, 6, '0')
    FROM paths JOIN tree ON tree.parent = paths.node
),
post AS (SELECT node, row_number() OVER (ORDER BY path || '~') AS post_rank FROM paths),
internal AS (SELECT DISTINCT parent AS node FROM tree WHERE parent IS NOT NULL),
eligible AS (
    SELECT counts.node, counts.rank, counts.name, counts.c, totals.total
    FROM counts JOIN totals USING (rank, name)
    WHERE counts.c >= greatest(CASE WHEN counts.rank = STRAIN_RANK THEN 1 ELSE MIN_COUNT END, (totals.total + 1) // 2)
),
safe AS (
    SELECT node, rank, any_value(name) AS name FROM eligible
    WHERE node IN (SELECT node FROM internal)
    GROUP BY node, rank HAVING count(*) = 1
),
-- A safe rank is picked when every rank from the node's first safe rank to it is safe.
picked AS (
    SELECT node, rank, name FROM (
        SELECT *, min(rank) OVER (PARTITION BY node) AS first_rank,
               row_number() OVER (PARTITION BY node ORDER BY rank) AS k
        FROM safe)
    WHERE rank - first_rank + 1 = k
),
winners AS (
    SELECT picked.rank, picked.name, picked.node, eligible.c, informative.m, eligible.total
    FROM picked
    JOIN eligible USING (node, rank, name)
    JOIN informative USING (node)
    JOIN tips USING (node)
    JOIN post USING (node)
    -- A strain only on a node whose informative tips all carry it.
    WHERE picked.rank <> STRAIN_RANK OR eligible.c = informative.m
    QUALIFY row_number() OVER (
        PARTITION BY picked.rank, picked.name
        ORDER BY (2 * eligible.c)::DOUBLE / (eligible.total + informative.m) DESC, tips.tip_count ASC,
                 post.post_rank DESC) = 1
)
)";

// The winners, then every name with tips that has none, with its reason as NotPlacedReason
// numbers it.
const char *kWinners = "SELECT rank, name, node, c, m, total FROM winners ORDER BY rank, name";
const char *kNotPlaced = R"(
SELECT t.rank, t.name, t.total,
       CASE WHEN NOT EXISTS (SELECT 1 FROM eligible e WHERE e.rank = t.rank AND e.name = t.name) THEN 0
            WHEN NOT EXISTS (SELECT 1 FROM safe s WHERE s.rank = t.rank AND s.name = t.name) THEN 1
            WHEN NOT EXISTS (SELECT 1 FROM picked p WHERE p.rank = t.rank AND p.name = t.name) THEN 2
            ELSE 3 END
FROM totals t
WHERE NOT EXISTS (SELECT 1 FROM winners w WHERE w.rank = t.rank AND w.name = t.name)
ORDER BY t.rank, t.name
)";

// kAssign with its one MIN_COUNT replaced by `min_count`, and each STRAIN_RANK by kStrainRank.
std::string FilledAssign(std::string sql, uint32_t min_count) {
	const std::string token = "MIN_COUNT";
	const auto at = sql.find(token);
	REQUIRE(at != std::string::npos);
	REQUIRE(sql.find(token, at + 1) == std::string::npos);
	sql.replace(at, token.size(), std::to_string(min_count));
	const std::string strain = "STRAIN_RANK";
	for (auto pos = sql.find(strain); pos != std::string::npos; pos = sql.find(strain, pos)) {
		sql.replace(pos, strain.size(), std::to_string(kStrainRank));
	}
	return sql;
}

void CreateTables(duckdb::Connection &con) {
	Exec(con, "CREATE TABLE tree (node INTEGER, parent INTEGER)");
	Exec(con, "CREATE TABLE tip_name (node INTEGER, rank INTEGER, name INTEGER)");
}

} // namespace

TEST_CASE("CladeCountIndex agrees with recursive-CTE counts", "[taxonomy_decorator]") {
	duckdb::DuckDB db(nullptr);
	duckdb::Connection con(db);
	CreateTables(con);

	std::mt19937 rng(20261119);
	size_t compared = 0;
	for (int trial = 0; trial < 40; trial++) {
		const uint32_t n = std::uniform_int_distribution<uint32_t>(1, 50)(rng);
		const auto c = random_taxonomy_case(rng, n);
		TaxonomyStore store(c.rows);
		const auto index = build_index(c, store);
		Load(con, c, store);
		INFO("trial " << trial << ", " << n << " nodes");

		const std::string counts = kCounts;
		std::map<std::tuple<uint32_t, size_t, NameId>, uint32_t> clade;
		ForEachRow(con, counts + "SELECT node, rank, name, c FROM counts", [&](auto col) {
			clade[{col(0), col(1), col(2)}] = col(3);
		});
		std::map<uint32_t, uint32_t> informative_tip_count;
		ForEachRow(con, counts + "SELECT node, m FROM informative",
		           [&](auto col) { informative_tip_count[col(0)] = col(1); });
		std::map<uint32_t, uint32_t> tip_count;
		ForEachRow(con, counts + "SELECT node, tip_count FROM tips", [&](auto col) { tip_count[col(0)] = col(1); });
		std::map<std::pair<size_t, NameId>, uint32_t> total;
		ForEachRow(con, counts + "SELECT rank, name, total FROM totals", [&](auto col) {
			total[{col(0), col(1)}] = col(2);
		});
		compared += clade.size();

		// Every (node, rank, name): the CTE's count, or 0 where it has no row.
		for (uint32_t v = 0; v < n; v++) {
			INFO("node " << v);
			REQUIRE(index.InformativeTipCount(v) == (informative_tip_count.count(v) ? informative_tip_count[v] : 0));
			// Every node has a tip below it, so every node has a row.
			REQUIRE(index.TipCount(v) == tip_count.at(v));
			for (size_t r = 0; r < kRanks; r++) {
				for (NameId name = 0; name < store.NameCount(r); name++) {
					auto found = clade.find({v, r, name});
					REQUIRE(index.CladeCount(v, r, name) == (found == clade.end() ? 0 : found->second));
				}
			}
		}
		for (size_t r = 0; r < kRanks; r++) {
			for (NameId name = 0; name < store.NameCount(r); name++) {
				auto found = total.find({r, name});
				REQUIRE(index.Total(r, name) == (found == total.end() ? 0 : found->second));
			}
		}
	}
	// The cases must have produced counts to compare, or agreement proves nothing.
	CHECK(compared > 1000);
}

// Rank safety, the contiguity rule and the fold, computed relationally, must assign every name
// to the same node with the same counts, and report the same names, with the same reasons, as
// assigned nowhere. Every relational result is first checked against the brute force
// (naive_assign), so a wrong query cannot pass for a wrong AssignNames, and that check runs over
// every case even while AssignNames fails.
TEST_CASE("AssignNames agrees with a relational assignment", "[taxonomy_decorator]") {
	duckdb::DuckDB db(nullptr);
	duckdb::Connection con(db);
	CreateTables(con);

	struct Trial {
		TaxonomyCase c;
		uint32_t min_count;
		std::vector<NameScore> winners;
		std::vector<NotPlacedName> unassigned;
	};
	std::vector<Trial> trials;
	std::mt19937 rng(20261123);
	size_t compared = 0, not_placed = 0;
	NaiveCoverage coverage;
	for (int k = 0; k < 40; k++) {
		const uint32_t n = std::uniform_int_distribution<uint32_t>(1, 50)(rng);
		const auto c = random_taxonomy_case(rng, n);
		TaxonomyStore store(c.rows);
		const auto naive = naive_counts(c, store);
		Load(con, c, store);
		for (uint32_t min_count = 1; min_count <= 3; min_count++) {
			INFO("trial " << k << ", " << n << " nodes, min_count " << min_count);
			const std::string ctes = std::string(kCounts) + FilledAssign(kAssign, min_count);
			Trial trial {c, min_count, {}, {}};
			ForEachRow(con, ctes + kWinners, [&](auto col) {
				trial.winners.push_back({col(0), col(1), col(2), col(3), col(4), col(5)});
			});
			ForEachRow(con, ctes + kNotPlaced, [&](auto col) {
				trial.unassigned.push_back({col(0), col(1), col(2), static_cast<NotPlacedReason>(col(3))});
			});
			const auto expected = naive_assign(c, store, naive, min_count);
			REQUIRE(trial.winners == expected.scores);
			REQUIRE(trial.unassigned == expected.not_placed);
			compared += trial.winners.size();
			not_placed += trial.unassigned.size();
			coverage.Add(expected);
			trials.push_back(std::move(trial));
		}
	}
	// The cases must have assigned names, left some unassigned for each reason, and needed each
	// tie-break, or agreement proves little about them.
	CHECK(compared > 500);
	CHECK(not_placed > 100);
	CHECK(coverage.Missing().empty());

	for (size_t k = 0; k < trials.size(); k++) {
		const auto &trial = trials[k];
		INFO("trial " << k / 3 << ", min_count " << trial.min_count);
		TaxonomyStore store(trial.c.rows);
		const auto assignment = AssignNames(build_index(trial.c, store), trial.min_count);
		REQUIRE(assignment.Scores() == trial.winners);
		REQUIRE(assignment.NotPlaced() == trial.unassigned);
	}
}

namespace {

// The tree's node_index for node v. Not v itself, so a dense index emitted in its place cannot
// pass; increasing in v, since sibling order (ascending node_index) decides the fold's postorder
// tie-break, and the C++ runs on the case's own numbering.
int64_t NodeId(uint32_t v) {
	return 3 * int64_t(v) + 10;
}

// A cell as text, NULL as a marker no value here can be, so rows compare and print alike.
constexpr const char *kNull = "<NULL>";
std::string Cell(const duckdb::Value &value) {
	return value.IsNull() ? kNull : value.ToString();
}

using Rows = std::vector<std::vector<std::string>>;

// A query's rows, in the order it returns them.
Rows Query(duckdb::Connection &con, const std::string &sql) {
	auto result = con.Query(sql);
	INFO(sql << ": " << result->GetError());
	REQUIRE_FALSE(result->HasError());
	Rows rows;
	while (auto chunk = result->Fetch()) {
		for (duckdb::idx_t row = 0; row < chunk->size(); row++) {
			std::vector<std::string> cells;
			for (duckdb::idx_t col = 0; col < chunk->ColumnCount(); col++) {
				cells.push_back(Cell(chunk->GetValue(col, row)));
			}
			rows.push_back(std::move(cells));
		}
	}
	return rows;
}

// Replaces dtree and dtax with one case: every node with its parent and, on a tip, the name the
// case's rows give it (T<v>, whether or not it has a row), internal nodes unnamed, inserted in an
// order drawn from `rng`, so the functions cannot lean on the relation's order; and every taxonomy
// row, in the case's order, which the scores' order follows.
void LoadRelations(duckdb::Connection &con, const TaxonomyCase &c, std::mt19937 &rng) {
	Exec(con, "DELETE FROM dtree");
	Exec(con, "DELETE FROM dtax");
	const auto internal = has_child(c.tree);
	std::vector<uint32_t> order(c.tree.parent.size());
	for (uint32_t v = 0; v < order.size(); v++) {
		order[v] = v;
	}
	std::shuffle(order.begin(), order.end(), rng);
	std::string nodes = "INSERT INTO dtree VALUES ";
	for (const uint32_t v : order) {
		const uint32_t parent = c.tree.parent[v];
		nodes += (v == order.front() ? "(" : ", (") + std::to_string(NodeId(v)) + ", " +
		         (internal[v] ? std::string("NULL") : duckdb::SQLString::ToString("T" + std::to_string(v))) + ", " +
		         (parent == kNoParent ? std::string("NULL") : std::to_string(NodeId(parent))) + ")";
	}
	Exec(con, nodes);
	if (c.rows.empty()) {
		return;
	}
	std::string rows = "INSERT INTO dtax VALUES ";
	for (size_t i = 0; i < c.rows.size(); i++) {
		rows += (i ? ", (" : "(") + duckdb::SQLString::ToString(c.rows[i].feature_id);
		for (const auto &name : c.rows[i].ranks) {
			rows += ", " + (name ? duckdb::SQLString::ToString(*name) : std::string("NULL"));
		}
		rows += ")";
	}
	Exec(con, rows);
}

// What the SQL functions should return for one case and min_count, from the C++ stages.
struct SqlExpected {
	size_t trial;
	uint32_t min_count;
	// tree_decorate_scores: AssignNames' scores, in its order.
	Rows scores;
	// tree_decorate's node_index, name, parent_index, is_tip and label: every node, by node_index;
	// tips keep their names, internal nodes get '' and the label Decorate and then
	// CorrectDecoration, with tree_decorate's defaults, give (NULL when it is empty).
	Rows nodes;
	// tree_lineages on that output: EmitLineages' holders, as names.
	Rows lineages;
	// How many labels correction removed and names uniquing numbered, so the cases can be checked
	// to reach both.
	size_t removed;
	size_t numbered;
	// Whether some path names a rank twice in Decorate's labels, and whether it does in the labels
	// correction leaves: the cases must reach the first, and correction must leave none.
	bool decorated_repeats;
	bool repeats;
};

SqlExpected ExpectedFromStages(size_t trial, const TaxonomyCase &c, uint32_t min_count) {
	TaxonomyStore store(c.rows);
	const auto index = build_index(c, store);
	auto result = Decorate(index, store, min_count);
	// EmitLineages ignores a tip's label, as tree_lineages does.
	std::vector<std::vector<LabelPart>> decorated(result.labels.size());
	for (size_t v = 0; v < decorated.size(); v++) {
		for (const auto &[rank, name] : result.labels[v]) {
			decorated[v].push_back({rank, store.NameText(rank, name)});
		}
	}
	const bool decorated_repeats =
	    !EmitLineages(TreeIndex::Build(c.tree.parent, c.tree.length), decorated).repeats.empty();
	// The defaults leave recovery off, so no length is read.
	const auto corrected = CorrectDecoration(std::move(result.labels), store, index.Tree(), CorrectionOptions {});
	SqlExpected out {
	    trial, min_count, {}, {}, {}, corrected.removals.size(), corrected.numbered.size(), decorated_repeats, false};
	for (const auto &s : result.assignment.Scores()) {
		out.scores.push_back({kLineageRanks[s.rank].column, store.NameText(s.rank, s.name),
		                      std::to_string(NodeId(s.node)),
		                      Cell(duckdb::Value::DOUBLE(F1Score::ScoreForReport(s.c, s.m, s.total))),
		                      std::to_string(s.c), std::to_string(s.m), std::to_string(s.total)});
	}
	const auto internal = has_child(c.tree);
	const uint32_t n = static_cast<uint32_t>(c.tree.parent.size());
	std::vector<std::vector<LabelPart>> parts(n);
	for (uint32_t v = 0; v < n; v++) {
		const uint32_t parent = c.tree.parent[v];
		std::string label;
		if (internal[v]) {
			label = FormatLabel(corrected.labels[v]);
			parts[v] = corrected.labels[v];
		}
		out.nodes.push_back({std::to_string(NodeId(v)), internal[v] ? "" : "T" + std::to_string(v),
		                     parent == kNoParent ? kNull : std::to_string(NodeId(parent)),
		                     internal[v] ? "false" : "true", label.empty() ? kNull : label});
	}
	const auto lineages = EmitLineages(TreeIndex::Build(c.tree.parent, c.tree.length), parts);
	for (size_t i = 0; i < lineages.tips.size(); i++) {
		std::vector<std::string> row {"T" + std::to_string(lineages.tips[i])};
		for (size_t r = 0; r < kRanks; r++) {
			const std::string name = HolderName(parts, lineages.holders[i][r], r);
			row.push_back(name.empty() ? kNull : name);
		}
		out.lineages.push_back(std::move(row));
	}
	out.repeats = !lineages.repeats.empty();
	return out;
}

} // namespace

// The SQL functions must return what the stages give on random cases: the scores in
// AssignNames' order, every row of the tree with the labels Decorate and CorrectDecoration give,
// and the lineages EmitLineages reads from them. Every expected value is computed first, and the
// cases must reach enough of each kind of result for agreement to mean something, which holds
// whatever state the SQL functions are in. Correction removes every label that would name a rank
// twice on a path, so tree_lineages reads each output as it is.
TEST_CASE("tree_decorate, tree_decorate_scores and tree_lineages agree with the stages", "[taxonomy_decorator]") {
	std::vector<TaxonomyCase> cases;
	std::vector<SqlExpected> expected;
	std::mt19937 rng(20261124);
	size_t scored = 0, labeled = 0, removed = 0, numbered = 0, decorated_with_repeats = 0, with_repeats = 0;
	for (size_t trial = 0; trial < 40; trial++) {
		const uint32_t n = std::uniform_int_distribution<uint32_t>(1, 50)(rng);
		cases.push_back(random_taxonomy_case(rng, n));
		for (uint32_t min_count = 1; min_count <= 3; min_count++) {
			expected.push_back(ExpectedFromStages(trial, cases.back(), min_count));
			const auto &e = expected.back();
			scored += e.scores.size();
			labeled += std::count_if(e.nodes.begin(), e.nodes.end(), [](const auto &row) { return row[4] != kNull; });
			removed += e.removed;
			numbered += e.numbered;
			decorated_with_repeats += e.decorated_repeats;
			with_repeats += e.repeats;
		}
	}
	INFO("scored " << scored << ", labeled " << labeled << ", removed " << removed << ", numbered " << numbered
	               << ", with repeats " << decorated_with_repeats << " decorated and " << with_repeats
	               << " corrected, of " << expected.size());
	CHECK(scored > 300);
	CHECK(labeled > 300);
	CHECK(removed > 0);
	CHECK(numbered > 0);
	CHECK(decorated_with_repeats > 0);
	CHECK(with_repeats == 0);

	duckdb::DuckDB db(nullptr);
	duckdb::Connection con(db);
	Exec(con, "CREATE TABLE dtree (node_index BIGINT, name VARCHAR, parent_index BIGINT)");
	Exec(con,
	     "CREATE TABLE dtax (feature_id VARCHAR, domain VARCHAR, phylum VARCHAR, class VARCHAR, \"order\" VARCHAR, "
	     "family VARCHAR, genus VARCHAR, species VARCHAR, strain VARCHAR)");
	std::optional<size_t> loaded;
	std::mt19937 order_rng(20261125);
	for (const auto &e : expected) {
		INFO("trial " << e.trial << ", " << cases[e.trial].tree.parent.size() << " nodes, min_count " << e.min_count);
		if (loaded != e.trial) {
			LoadRelations(con, cases[e.trial], order_rng);
			loaded = e.trial;
		}
		const std::string args = "('dtree', 'dtax', min_count := " + std::to_string(e.min_count) + ")";
		REQUIRE(Query(con, "SELECT * FROM tree_decorate_scores" + args) == e.scores);
		REQUIRE(Query(con, "SELECT node_index, name, parent_index, is_tip, label FROM tree_decorate" + args) ==
		        e.nodes);

		Exec(con, "CREATE OR REPLACE TABLE ddec AS SELECT * FROM tree_decorate" + args);
		REQUIRE(Query(con, "SELECT * FROM tree_lineages('ddec')") == e.lineages);
	}
}
