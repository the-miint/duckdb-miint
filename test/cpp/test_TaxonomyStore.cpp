#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "TaxonomyStore.hpp"

#include <stdexcept>
#include <type_traits>
#include <utility>

using namespace miint;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::StartsWith;

namespace {
enum Rank : size_t { kDomain, kPhylum, kClass, kOrder, kFamily, kGenus, kSpecies, kStrain };

// A row from its feature id and its names, shallowest first; unlisted ranks are NULL.
TaxonomyRow Row(std::string id, std::initializer_list<std::optional<std::string>> names) {
	TaxonomyRow row {std::move(id), {}};
	size_t i = 0;
	for (const auto &name : names) {
		row.ranks[i++] = name;
	}
	return row;
}

// The row's cleaned name at `rank`, or "<missing>".
std::string Text(const TaxonomyStore &store, size_t row, size_t rank) {
	NameId name = store.Name(row, rank);
	return name == kMissingName ? "<missing>" : store.NameText(rank, name);
}

// The message a TaxonomyStore over `rows` throws, or "" if it builds.
std::string ErrorOf(const std::vector<TaxonomyRow> &rows,
                    const std::vector<std::string> &tokens = DefaultBadNameTokens()) {
	try {
		TaxonomyStore store(rows, tokens);
	} catch (const std::invalid_argument &e) {
		return e.what();
	}
	return "";
}
} // namespace

// Names are compared as NameIds: equal text at one rank must be one NameId, and the same
// text at two ranks two different taxa.
TEST_CASE("TaxonomyStore interns names per rank", "[taxonomy_store]") {
	TaxonomyStore store({Row("G1", {"A", "B", "C", "D", "E", "F", "F g"}),
	                     Row("G2", {"A", "B", "C", "D", "E", "F", "F h"}), Row("G3", {"A", "X"}),
	                     Row("G4", {"A", "B", "C", "D", "Same", "Same"})});
	REQUIRE(store.RowCount() == 4);
	CHECK(store.FeatureId(1) == "G2");
	CHECK(store.FindRow("G3") == std::optional<size_t>(2));
	CHECK_FALSE(store.FindRow("G9").has_value());

	CHECK(store.Name(0, kGenus) == store.Name(1, kGenus));
	CHECK(store.Name(0, kSpecies) != store.Name(1, kSpecies));
	CHECK(store.NameCount(kDomain) == 1);
	CHECK(store.NameCount(kPhylum) == 2);
	CHECK(store.NameCount(kSpecies) == 2);
	CHECK(store.NameCount(kStrain) == 0);
	CHECK(Text(store, 1, kSpecies) == "F h");

	// Family "Same" and genus "Same" are two taxa, not one name with two parents.
	CHECK(Text(store, 3, kFamily) == "Same");
	CHECK(Text(store, 3, kGenus) == "Same");

	// A lineage ends where its names end; the ranks after are missing, not a problem.
	CHECK(Text(store, 2, kClass) == "<missing>");
	CHECK(store.IsInformative(2));
}

// FindRow's index views the store's own id strings, so the store refuses copies. A move
// must keep those strings where they are, even once the moved-from store is gone.
static_assert(!std::is_copy_constructible_v<TaxonomyStore> && !std::is_copy_assignable_v<TaxonomyStore>);
TEST_CASE("TaxonomyStore finds rows by feature_id after a move", "[taxonomy_store]") {
	const std::string long_id = "a feature id longer than any small-string buffer";
	std::optional<TaxonomyStore> source(std::in_place,
	                                    std::vector<TaxonomyRow> {Row("G1", {"A", "B"}), Row(long_id, {"A", "C"})});
	TaxonomyStore moved(std::move(*source));
	source.reset();
	CHECK(moved.FindRow("G1") == std::optional<size_t>(0));
	CHECK(moved.FindRow(long_id) == std::optional<size_t>(1));
}

// Each name has one parent, so walking Parent() from a name gives its one lineage.
TEST_CASE("TaxonomyStore records each name's parent", "[taxonomy_store]") {
	TaxonomyStore store({Row("G1", {"A", "B", "C", "D", "E", "F"}), Row("G2", {"A", "B", "C", "D", "E2", "F2"})});
	auto parent_text = [&](size_t row, size_t rank) {
		NameId name = store.Name(row, rank);
		REQUIRE(name != kMissingName);
		NameId parent = store.Parent(rank, name);
		REQUIRE(parent != kMissingName);
		return store.NameText(rank - 1, parent);
	};
	CHECK(parent_text(0, kGenus) == "E");
	CHECK(parent_text(1, kGenus) == "E2");
	CHECK(parent_text(0, kPhylum) == "A");
	REQUIRE(store.Name(0, kDomain) != kMissingName);
	CHECK(store.Parent(kDomain, store.Name(0, kDomain)) == kMissingName);
}

// Rank values must be bare names. Each of these would be a name no other row spells the
// same way, or, for ';', one that reads as two ranks once lineages are joined.
TEST_CASE("TaxonomyStore rejects malformed values, naming the id and column", "[taxonomy_store]") {
	struct Case {
		std::string value;
		std::string reason;
	};
	for (const auto &c : std::vector<Case> {{"", "empty"},
	                                        {" Foo", "whitespace"},
	                                        {"Foo ", "whitespace"},
	                                        {"Foo\t", "whitespace"},
	                                        {"g__Foo", "rank prefix"},
	                                        {"Foo;Bar", "';'"}}) {
		INFO("value '" << c.value << "'");
		auto message = ErrorOf({Row("ok", {"A", "B"}), Row("G1", {"A", "B", "C", "D", "E", c.value})});
		CHECK_THAT(message, ContainsSubstring("feature_id 'G1', column 'genus'"));
		CHECK_THAT(message, ContainsSubstring(c.reason));
	}
}

// A NULL above a name is a hole this store will not fill: the caller supplies a gap-free
// taxonomy. (tax2tree keeps a gap below the phylum, and empties a lineage with no phylum.)
TEST_CASE("TaxonomyStore rejects gaps", "[taxonomy_store]") {
	auto message = ErrorOf({Row("G1", {"A", std::nullopt, "C"})});
	CHECK_THAT(message, ContainsSubstring("feature_id 'G1'"));
	CHECK_THAT(message, ContainsSubstring("'phylum' is NULL"));
	// A NULL domain under a named phylum is a gap too.
	CHECK_THAT(ErrorOf({Row("G2", {std::nullopt, "B"})}), ContainsSubstring("'domain' is NULL"));
}

// The message names the first set rank below the gap, not the one directly below it, so that
// the reader can find the value that makes it a gap.
TEST_CASE("TaxonomyStore's gap message names the deeper rank that is set", "[taxonomy_store]") {
	CHECK_THAT(ErrorOf({Row("G1", {"A", std::nullopt, std::nullopt, "D"})}),
	           ContainsSubstring("'phylum' is NULL but deeper rank 'order' is not"));
}

// FindRow looks rows up by feature_id: a repeated id has no one row, and an empty one names
// nothing.
TEST_CASE("TaxonomyStore rejects empty and duplicate feature_ids", "[taxonomy_store]") {
	// One problem per repeated id, however often it repeats.
	auto repeated =
	    ErrorOf({Row("G1", {"A", "B"}), Row("G2", {"A", "B"}), Row("G1", {"A", "C"}), Row("G1", {"A", "D"})});
	CHECK_THAT(repeated, ContainsSubstring("taxonomy: 1 problem:"));
	CHECK_THAT(repeated, ContainsSubstring("feature_id 'G1' appears 3 times"));
	CHECK_THAT(ErrorOf({Row("", {"A", "B"})}), ContainsSubstring("empty feature_id"));
	// A row with no id is named by its position, so its other problems can be found.
	CHECK_THAT(ErrorOf({Row("G1", {"A", "B"}), Row("", {"A", "B", " C"})}),
	           ContainsSubstring("row 2 (empty feature_id), column 'class'"));
}

// tax2tree's own token list, in its order, then incertae sedis in two spellings, which
// tax2tree lacks. How cleaning applies the tokens differs too; see TaxonomyStore.hpp.
TEST_CASE("DefaultBadNameTokens is tax2tree's BAD_NAMES, then incertae sedis", "[taxonomy_store]") {
	CHECK(DefaultBadNameTokens() ==
	      std::vector<std::string> {"environmental sample", "uncultured", "UNNAMEABLE", "unclassified", "unidentified",
	                                "cluster", "isolate", "environmental samples", "incertae sedis", "incertae_sedis"});
}

// An incertae sedis taxon holds members whose placement is uncertain; it is not a clade, so
// it is a placeholder like "uncultured" and is cut. The cost is every name below it: NCBI
// files the genus Sulfobacillus under "Clostridiales Family XVII. Incertae Sedis", and the
// cut drops the genus with the family.
TEST_CASE("TaxonomyStore reads incertae sedis as a placeholder", "[taxonomy_store]") {
	SECTION("a uniquely named one truncates its lineage, the names below it included") {
		TaxonomyStore store({Row("G1", {"A", "B", "C", "D", "Clostridiales Family XVII. Incertae Sedis",
		                                "Sulfobacillus", "Sulfobacillus thermosulfidooxidans"})});
		CHECK(Text(store, 0, kOrder) == "D");
		CHECK(Text(store, 0, kFamily) == "<missing>");
		CHECK(Text(store, 0, kGenus) == "<missing>");
		REQUIRE(store.Truncations().size() == 1);
		CHECK(store.Truncations()[0].token == "incertae sedis");
	}
	SECTION("the underscore spelling is cut too, in any case") {
		TaxonomyStore store({Row("G1", {"A", "B", "C", "D", "D_fam_Incertae_sedis", "Foo"})});
		CHECK(Text(store, 0, kFamily) == "<missing>");
		REQUIRE(store.Truncations().size() == 1);
		CHECK(store.Truncations()[0].token == "incertae_sedis");
	}
	SECTION("one bare placeholder under several parents is cut, not a multi-parent error") {
		// Cleaning runs before the name checks, so the placeholder never reaches them.
		std::vector<TaxonomyRow> rows;
		for (int i = 1; i <= 3; i++) {
			rows.push_back(Row("G" + std::to_string(i), {"A", "B", "C", "D" + std::to_string(i), "Incertae Sedis"}));
		}
		CHECK(ErrorOf(rows).empty());
	}
}

// Emptying only the bad rank would leave the names below it under a missing rank: a gap.
// Truncating at the first bad name never leaves one.
TEST_CASE("TaxonomyStore truncates a lineage at its first bad name", "[taxonomy_store]") {
	SECTION("the bad rank and every rank below it become missing, and the cut is recorded") {
		TaxonomyStore store({Row("G1", {"A", "B", "C", "D", "uncultured family", "Foo", "Foo bar"})});
		CHECK(Text(store, 0, kOrder) == "D");
		CHECK(Text(store, 0, kFamily) == "<missing>");
		CHECK(Text(store, 0, kGenus) == "<missing>");
		CHECK(Text(store, 0, kSpecies) == "<missing>");
		REQUIRE(store.Truncations().size() == 1);
		CHECK(store.Truncations()[0].row == 0);
		CHECK(store.Truncations()[0].rank == kFamily);
		CHECK(store.Truncations()[0].token == "uncultured");
	}
	SECTION("matching ignores ASCII case, in the value and in the token") {
		TaxonomyStore store({Row("G1", {"A", "B", "C", "Uncultured order"}), Row("G2", {"A", "B", "unCULTured"})},
		                    {"UNCULTURED"});
		CHECK(Text(store, 0, kOrder) == "<missing>");
		CHECK(Text(store, 1, kClass) == "<missing>");
	}
	SECTION("only the first bad rank is recorded") {
		TaxonomyStore store({Row("G1", {"A", "B", "C", "D", "uncultured X", "isolate Y"})});
		REQUIRE(store.Truncations().size() == 1);
		CHECK(store.Truncations()[0].rank == kFamily);
	}
	SECTION("an empty token list disables the filter") {
		TaxonomyStore store({Row("G1", {"A", "B", "C", "D", "uncultured family"})}, {});
		CHECK(Text(store, 0, kFamily) == "uncultured family");
		CHECK(store.Truncations().empty());
	}
	SECTION("an empty token is an error: it would match every name") {
		CHECK_THAT(ErrorOf({Row("G1", {"A", "B"})}, {""}), ContainsSubstring("bad-name token is empty"));
	}
	SECTION("the caller can supply its own tokens") {
		TaxonomyStore store({Row("G1", {"A", "B", "C", "Candidatus Foo"})}, {"candidatus"});
		CHECK(Text(store, 0, kOrder) == "<missing>");
		REQUIRE(store.Truncations().size() == 1);
		CHECK(store.Truncations()[0].token == "candidatus");
	}
}

// A lineage missing its domain or its phylum is emptied entirely.
TEST_CASE("TaxonomyStore wipes a lineage missing its domain or phylum", "[taxonomy_store]") {
	SECTION("a bad phylum truncates to the domain, which is then wiped") {
		// tax2tree tests for a phylum before its bad-name filter, so there a bad phylum
		// leaves a lineage with a domain and no phylum.
		TaxonomyStore store({Row("G1", {"A", "unclassified Bacteria", "C"})});
		CHECK_FALSE(store.IsInformative(0));
		CHECK(Text(store, 0, kDomain) == "<missing>");
		CHECK(store.WipedRows() == std::vector<size_t> {0});
		REQUIRE(store.Truncations().size() == 1);
		CHECK(store.Truncations()[0].rank == kPhylum);
	}
	SECTION("domain 'Unclassified' is wiped by the bad-name rule, with no special case") {
		TaxonomyStore store({Row("G1", {"Unclassified", "B"})});
		CHECK_FALSE(store.IsInformative(0));
		CHECK(store.WipedRows() == std::vector<size_t> {0});
	}
	SECTION("a domain alone is wiped") {
		TaxonomyStore store({Row("G1", {"A"})});
		CHECK_FALSE(store.IsInformative(0));
		CHECK(store.WipedRows() == std::vector<size_t> {0});
	}
	SECTION("an all-NULL row is non-informative, but nothing was wiped") {
		TaxonomyStore store({Row("G1", {})});
		CHECK_FALSE(store.IsInformative(0));
		CHECK(store.WipedRows().empty());
	}
	SECTION("a wiped lineage contributes no names") {
		TaxonomyStore store({Row("G1", {"A"}), Row("G2", {"Z", "Y"})});
		CHECK(store.NameCount(kDomain) == 1);
	}
}

// Every name must have one parent, so walking Parent() from it is unambiguous.
TEST_CASE("TaxonomyStore rejects a name with more than one parent", "[taxonomy_store]") {
	SECTION("the error names the name, its rank and its parents, each in a row's lineage") {
		auto message =
		    ErrorOf({Row("G1", {"A", "B", "C", "D", "E1", "Foo"}), Row("G2", {"A", "B", "C", "D", "E2", "Foo"})});
		CHECK_THAT(message, ContainsSubstring("'Foo' (genus) is under 2 different family names"));
		CHECK_THAT(message, ContainsSubstring("[d__A; p__B; c__C; o__D; f__E1]"));
		CHECK_THAT(message, ContainsSubstring("[d__A; p__B; c__C; o__D; f__E2]"));
	}
	SECTION("each lineage shown is one a row actually has") {
		// C is under B and B2, so walking up from E2 would give p__B; G2 says p__B2.
		auto message =
		    ErrorOf({Row("G1", {"A", "B", "C", "D", "E", "F"}), Row("G2", {"A", "B2", "C", "D", "E2", "F"})});
		CHECK_THAT(message, ContainsSubstring("[d__A; p__B2; c__C; o__D; f__E2]"));
	}
	SECTION("a parent seen again is counted once") {
		// E2 repeats, and so does the first parent, E1.
		auto message =
		    ErrorOf({Row("G1", {"A", "B", "C", "D", "E1", "Foo"}), Row("G2", {"A", "B", "C", "D", "E2", "Foo"}),
		             Row("G3", {"A", "B", "C", "D", "E2", "Foo"}), Row("G4", {"A", "B", "C", "D", "E1", "Foo"})});
		CHECK_THAT(message, ContainsSubstring("is under 2 different family names"));
	}
	SECTION("a name under many parents lists the first 3") {
		std::vector<TaxonomyRow> rows;
		for (int i = 1; i <= 5; i++) {
			rows.push_back(Row("G" + std::to_string(i), {"A", "B", "C", "D" + std::to_string(i), "Foo"}));
		}
		auto message = ErrorOf(rows);
		CHECK_THAT(message, ContainsSubstring("'Foo' (family) is under 5 different order names"));
		CHECK_THAT(message, ContainsSubstring("o__D3], and 2 more"));
		CHECK_THAT(message, !ContainsSubstring("o__D4"));
	}
	SECTION("the hierarchy is built from cleaned lineages") {
		// G2's family is a placeholder, so cleaning removes it and the genus below it, and
		// Foo keeps the one parent G1 gives it.
		std::vector<TaxonomyRow> rows {Row("G1", {"A", "B", "C", "D", "E1", "Foo"}),
		                               Row("G2", {"A", "B", "C", "D", "uncultured E2", "Foo"})};
		REQUIRE(ErrorOf(rows).empty());
		TaxonomyStore store(rows);
		CHECK(store.NameCount(kFamily) == 1);
		const NameId foo = store.Name(0, kGenus);
		REQUIRE(foo != kMissingName);
		const NameId parent = store.Parent(kGenus, foo);
		REQUIRE(parent != kMissingName);
		CHECK(store.NameText(kFamily, parent) == "E1");
		CHECK(Text(store, 1, kGenus) == "<missing>");
	}
	SECTION("names are not checked while any row has a problem") {
		// G2's family has a stray space, so it is not E1. Checking parents over it would add
		// a conflict that fixing the value removes.
		auto message =
		    ErrorOf({Row("G1", {"A", "B", "C", "D", "E1", "Foo"}), Row("G2", {"A", "B", "C", "D", " E1", "Foo"})});
		CHECK_THAT(message, ContainsSubstring("taxonomy: 1 problem:"));
		CHECK_THAT(message, !ContainsSubstring("different family names"));
	}
}

// One run shows the shape of a broken taxonomy without an unbounded message.
TEST_CASE("TaxonomyStore reports the problem count and the first 10", "[taxonomy_store]") {
	// Ids descend, so input order and id order disagree.
	std::vector<TaxonomyRow> rows;
	for (int i = 12; i >= 1; i--) {
		std::string id = (i < 10 ? "B0" : "B") + std::to_string(i);
		rows.push_back(Row(id, {"A", "B", "C", "D", "E", " leading space"}));
	}
	auto message = ErrorOf(rows);
	CHECK_THAT(message, ContainsSubstring("taxonomy: 12 problems; the first 10:"));
	CHECK_THAT(message, ContainsSubstring("feature_id 'B03'"));
	CHECK_THAT(message, !ContainsSubstring("feature_id 'B02'"));
	const auto b12 = message.find("'B12'");
	const auto b11 = message.find("'B11'");
	REQUIRE(b12 != std::string::npos);
	REQUIRE(b11 != std::string::npos);
	CHECK(b12 < b11);
}

// Every problem a pass counts is a TaxonomyProblemsError, and no other error is. A caller points
// the problems at taxonomy_violations, which lists them; it has no row for the store's other
// errors, such as an empty bad-name token.
TEST_CASE("TaxonomyStore throws its problems, and only them, as TaxonomyProblemsError", "[taxonomy_store]") {
	SECTION("a row problem") {
		const std::vector<TaxonomyRow> rows {Row("G1", {"A", " B"})};
		CHECK_THROWS_AS(TaxonomyStore(rows), TaxonomyProblemsError);
	}
	SECTION("a name under two parents") {
		const std::vector<TaxonomyRow> rows {Row("G1", {"A", "B1", "C"}), Row("G2", {"A", "B2", "C"})};
		CHECK_THROWS_AS(TaxonomyStore(rows), TaxonomyProblemsError);
	}
	SECTION("an empty bad-name token is another error") {
		const std::vector<TaxonomyRow> rows {Row("G1", {"A", "B"})};
		bool problems = false;
		bool other = false;
		try {
			TaxonomyStore store(rows, {""});
		} catch (const TaxonomyProblemsError &) {
			problems = true;
		} catch (const std::invalid_argument &) {
			other = true;
		}
		CHECK_FALSE(problems);
		CHECK(other);
	}
}

// --- FindRowViolations and FindMultipleParents --------------------------------------------
//
// The checks behind both TaxonomyStore's errors and taxonomy_violations' rows. A caller that
// keeps the violations, to store them or count them, needs every one of them, each pointing at
// its input row, rather than the first 10 in a message.

namespace {
// Each violation as one line, "row 2 gap phylum", so that a failure shows the whole list.
std::vector<std::string> Describe(const std::vector<RowViolation> &violations) {
	std::vector<std::string> out;
	for (const auto &v : violations) {
		std::string line = "row " + std::to_string(v.row) + " " + TaxonomyViolationKindName(v.kind);
		switch (v.kind) {
		case TaxonomyViolationKind::InvalidValue:
			line += std::string(" ") + kLineageRanks[v.rank].column + ": " + (v.reason ? v.reason : "<no reason>");
			break;
		case TaxonomyViolationKind::DuplicateId:
			line += " x" + std::to_string(v.count);
			break;
		case TaxonomyViolationKind::Gap:
			line += std::string(" ") + kLineageRanks[v.rank].column;
			break;
		case TaxonomyViolationKind::InvalidId:
			break;
		}
		out.push_back(std::move(line));
	}
	return out;
}

// Each label as one line, "family 'fA': 'oA' [0 1]; NULL [2]", its parents in the order given,
// with the text read from the rows as MultipleParents documents.
std::vector<std::string> Describe(const std::vector<TaxonomyRow> &rows, const std::vector<MultipleParents> &found) {
	std::vector<std::string> out;
	for (const auto &label : found) {
		REQUIRE(label.rank >= 1);
		REQUIRE(!label.rows_by_parent.empty());
		REQUIRE(!label.rows_by_parent[0].empty());
		const auto &name = rows[label.rows_by_parent[0][0]].ranks[label.rank];
		REQUIRE(name);
		std::string line = std::string(kLineageRanks[label.rank].column) + " '" + *name + "':";
		for (size_t p = 0; p < label.rows_by_parent.size(); p++) {
			const auto &under = label.rows_by_parent[p];
			REQUIRE(!under.empty());
			const auto &parent = rows[under[0]].ranks[label.rank - 1];
			line += (p == 0 ? " " : "; ") + (parent ? "'" + *parent + "'" : std::string("NULL")) + " [";
			for (size_t i = 0; i < under.size(); i++) {
				line += (i == 0 ? "" : " ") + std::to_string(under[i]);
			}
			line += "]";
		}
		out.push_back(std::move(line));
	}
	return out;
}

using Lines = std::vector<std::string>;
} // namespace

// Each row is checked in full, so a row with several problems shows them all, and they come in
// the order TaxonomyStore's message lists them: input order, and within a row its id, its
// values by rank, then its gap.
TEST_CASE("FindRowViolations reports every row problem in input order", "[taxonomy_store]") {
	std::vector<TaxonomyRow> rows {Row("G1", {"A", "B", "C"}), Row("", {"A", " B"}),
	                               Row("G2", {"A", std::nullopt, "C", std::nullopt, "E"}),
	                               Row("G3", {"A", "B", "C", "", "g__F"})};
	CHECK(Describe(FindRowViolations(rows)) == Lines {"row 1 invalid_id",
	                                                  "row 1 invalid_value phylum: starts or ends "
	                                                  "with whitespace",
	                                                  "row 2 gap phylum", "row 3 invalid_value order: is empty",
	                                                  "row 3 invalid_value family: starts with a rank prefix such "
	                                                  "as 'p__'"});
	// A clean taxonomy, and an empty one, have no violations.
	CHECK(FindRowViolations({Row("G1", {"A", "B"}), Row("G2", {"A", "C"})}).empty());
	CHECK(FindRowViolations({}).empty());
}

// Within a row, the value problems come before the gap, whatever their ranks: TaxonomyStore lists
// the first 10 problems in this order, so it decides which ones its error shows.
TEST_CASE("FindRowViolations reports a row's values before its gap", "[taxonomy_store]") {
	CHECK(Describe(FindRowViolations({Row("G1", {"A", std::nullopt, " C"})})) ==
	      Lines {"row 0 invalid_value class: starts or ends with whitespace", "row 0 gap phylum"});
}

// The reasons are the text taxonomy_violations returns in `detail`. A value with a stray space or
// prefix would not match the same name written cleanly in another row, and a ';' reads as two
// ranks once a lineage is joined into one string.
TEST_CASE("FindRowViolations gives the reason a value is not a name", "[taxonomy_store]") {
	struct Case {
		std::string value;
		std::string reason;
	};
	for (const auto &c : std::vector<Case> {{"", "is empty"},
	                                        {" Foo", "starts or ends with whitespace"},
	                                        {"Foo\t", "starts or ends with whitespace"},
	                                        {"g__Foo", "starts with a rank prefix such as 'p__'"},
	                                        {"Foo;Bar", "contains ';'"}}) {
		INFO("value '" << c.value << "'");
		CHECK(Describe(FindRowViolations({Row("G1", {"A", "B", "C", "D", "E", c.value})})) ==
		      Lines {"row 0 invalid_value genus: " + c.reason});
	}
}

// A repeated id gives a feature two lineages. A caller counting how many rows carry it, or looking
// for the rows at fault, needs each of them, so every occurrence is reported with the total. An
// empty id is reported as such, and is not a repeat: it names no feature.
TEST_CASE("FindRowViolations reports every occurrence of a repeated id", "[taxonomy_store]") {
	std::vector<TaxonomyRow> rows {Row("G1", {"A", "B"}), Row("G2", {"A", "B"}), Row("G1", {"A", "C"}),
	                               Row("G1", {"A", "D"}), Row("", {"A"}),        Row("", {"A"})};
	CHECK(Describe(FindRowViolations(rows)) == Lines {"row 0 duplicate_id x3", "row 2 duplicate_id x3",
	                                                  "row 3 duplicate_id x3", "row 4 invalid_id", "row 5 invalid_id"});
}

// A gap is a NULL rank above a set one; the first NULL rank is the one reported, once per row.
// NULLs at the end of a lineage are not gaps: a lineage may stop at any rank, or be NULL
// throughout.
TEST_CASE("FindRowViolations reports a gap at its first NULL rank", "[taxonomy_store]") {
	CHECK(Describe(FindRowViolations({Row("G1", {"A", std::nullopt, "C"})})) == Lines {"row 0 gap phylum"});
	// d__dA; p__; c__cZ; o__; f__fZ: two NULLs above set ranks, one gap, at the phylum.
	CHECK(Describe(FindRowViolations({Row("L2", {"dA", std::nullopt, "cZ", std::nullopt, "fZ"})})) ==
	      Lines {"row 0 gap phylum"});
	CHECK(Describe(FindRowViolations({Row("L2", {"dA", "pA", std::nullopt, "oZ", "fZ", "gZ", "gZ sZ"})})) ==
	      Lines {"row 0 gap class"});
	// A NULL domain under a set phylum is a gap too.
	CHECK(Describe(FindRowViolations({Row("G2", {std::nullopt, "B"})})) == Lines {"row 0 gap domain"});
	CHECK(FindRowViolations({Row("G1", {"A", "B"}), Row("G2", {}), Row("G3", {"A", "B", "C", "D", "E", "F", "G", "H"})})
	          .empty());
}

// A label is a rank and a whole name, and its parent is the value directly above it, NULL
// included, so a NULL family is a parent like any other.
TEST_CASE("FindMultipleParents counts a NULL rank as a parent", "[taxonomy_store]") {
	std::vector<TaxonomyRow> rows {Row("G1", {"dA", "pA", "cA", "oA", "fA", "gA", "gA sA"}),
	                               Row("L1", {"dA", "pA", "cA", "oA", "fA", "gA"}),
	                               Row("L1", {"dA", "pA", "cA", "oA", std::nullopt, "gA", "gA sB"})};
	CHECK(Describe(rows, FindMultipleParents(rows)) == Lines {"genus 'gA': 'fA' [0 1]; NULL [2]"});
}

TEST_CASE("FindMultipleParents checks a species under its genus", "[taxonomy_store]") {
	std::vector<TaxonomyRow> rows {Row("G1", {"dA", "pA", "cA", "oA", "fA", "gA", "gA sA"}),
	                               Row("L1", {"dA", "pA", "cA", "oA", "fA", "gB", "gA sA"})};
	CHECK(Describe(rows, FindMultipleParents(rows)) == Lines {"species 'gA sA': 'gA' [0]; 'gB' [1]"});
}

// Names compare whole: GTDB's suffixes make Bacillus and Bacillus_A two taxa, which may sit in
// different families. The same text at two ranks is two labels too. A domain has no parent.
TEST_CASE("FindMultipleParents compares labels whole and per rank", "[taxonomy_store]") {
	std::vector<TaxonomyRow> rows {Row("G1", {"dA", "pA", "cA", "oA", "f1", "Bacillus"}),
	                               Row("G2", {"dA", "pA", "cA", "oA", "f2", "Bacillus_A"}),
	                               Row("G3", {"dA", "pA", "cA", "oA", "X", "gX"}),
	                               Row("G4", {"dA", "pA", "cA", "oA", "f3", "X"}), Row("G5", {"dB", "pB"})};
	CHECK(FindMultipleParents(rows).empty());
	// A phylum under two domains is a label under two parents.
	rows.push_back(Row("G6", {"dB", "pA"}));
	CHECK(Describe(rows, FindMultipleParents(rows)) == Lines {"phylum 'pA': 'dA' [0 1 2 3]; 'dB' [5]"});
}

// The parent check runs over every row, a repeated id's included, so that it can check two files
// together that share ids. Every row under each parent is listed, so the rows at fault can be
// found.
TEST_CASE("FindMultipleParents lists every row under each parent", "[taxonomy_store]") {
	std::vector<TaxonomyRow> rows {Row("G1", {"dA", "pA", "cA", "oA", "fA"}), Row("G1", {"dA", "pA", "cA", "oA", "fA"}),
	                               Row("G2", {"dA", "pA", "cA", "oB", "fA"}),
	                               Row("G3", {"dA", "pA", "cA", "oA", "fA"})};
	CHECK(Describe(rows, FindMultipleParents(rows)) == Lines {"family 'fA': 'oA' [0 1 3]; 'oB' [2]"});
}

// The order is the input's, so a run is reproducible: labels in the order their second parent
// first appears (as TaxonomyStore's message lists them), and each label's parents in the order
// they were first seen.
TEST_CASE("FindMultipleParents keeps input order", "[taxonomy_store]") {
	std::vector<TaxonomyRow> rows {
	    Row("R0", {"d", "p", "c", "oA", "fX"}), Row("R1", {"d", "p", "c", "oA", "fY"}),
	    Row("R2", {"d", "p", "c", "oB", "fY"}), Row("R3", {"d", "p", "c", "oB", "fX"}),
	    Row("R4", {"d", "p", "c", "oC", "fY"}),
	};
	CHECK(Describe(rows, FindMultipleParents(rows)) ==
	      Lines {"family 'fY': 'oA' [1]; 'oB' [2]; 'oC' [4]", "family 'fX': 'oA' [0]; 'oB' [3]"});
}

// TaxonomyStore checks parents over its cleaned lineages, which it describes by depth: the
// ranks a cut removed must not count, or a placeholder cleaning drops would still conflict.
TEST_CASE("FindMultipleParents reads only the ranks above each row's depth", "[taxonomy_store]") {
	std::vector<TaxonomyRow> rows {Row("G1", {"dA", "pA", "cA", "oA", "fA"}),
	                               Row("G2", {"dA", "pA", "cA", "oB", "fA"})};
	CHECK(Describe(rows, FindMultipleParents(rows)) == Lines {"family 'fA': 'oA' [0]; 'oB' [1]"});
	const std::vector<size_t> cut_at_family {5, 4};
	CHECK(FindMultipleParents(rows, &cut_at_family).empty());
	const std::vector<size_t> wiped {5, 0};
	CHECK(FindMultipleParents(rows, &wiped).empty());
	const std::vector<size_t> whole {8, 8};
	CHECK(Describe(rows, FindMultipleParents(rows, &whole)) == Lines {"family 'fA': 'oA' [0]; 'oB' [1]"});
}

// --- Pins ----------------------------------------------------------------------------------
//
// Pins are known lineages for listed tips, a second relation of the taxonomy's schema. The store
// checks and cleans them as it does the taxonomy, and requires the two to form one hierarchy, so
// that injection and correction can judge every name against it.

namespace {
// The pin's cleaned name at `rank`, or "<missing>".
std::string PinText(const TaxonomyStore &store, size_t pin, size_t rank) {
	NameId name = store.PinName(pin, rank);
	return name == kMissingName ? "<missing>" : store.NameText(rank, name);
}

// How many pins a store over `rows` and `pins` holds: a check that it builds and read the pins.
size_t PinsTaken(const std::vector<TaxonomyRow> &rows, const std::vector<TaxonomyRow> &pins) {
	TaxonomyStore store(rows, DefaultBadNameTokens(), pins);
	return store.PinCount();
}

struct Thrown {
	TaxonomyRelation relation;
	std::string message;
};

// The problems a store over `rows` and `pins` throws: the input they are in, and what(). The test
// fails if the store builds.
Thrown ProblemsOf(const std::vector<TaxonomyRow> &rows, const std::vector<TaxonomyRow> &pins) {
	try {
		TaxonomyStore store(rows, DefaultBadNameTokens(), pins);
	} catch (const TaxonomyProblemsError &e) {
		return {e.Relation(), e.what()};
	}
	FAIL("the store built: no problem was found");
	return {};
}
} // namespace

// CladeCountIndex and AssignNames read the taxonomy alone, so a pin adds no row and leaves the row
// of the tip it pins as it was. A pin's names share the taxonomy's NameIds, so injection compares
// them with labels as the other stages do, and a name only a pin gives has its parent, so
// correction can judge a label holding it. A pin is found by its id as a row is, each relation
// apart: an id both list has a row and a pin.
TEST_CASE("TaxonomyStore keeps the pins apart from the taxonomy's rows", "[taxonomy_store]") {
	const std::vector<TaxonomyRow> rows {Row("G1", {"A", "B", "C", "D", "E", "F", "F g"}),
	                                     Row("G2", {"A", "B", "C", "D", "E", "F"})};
	const std::vector<TaxonomyRow> pins {Row("G2", {"A", "B", "C", "D", "E", "F", "F h"}),
	                                     Row("P1", {"A", "B", "C", "D", "E", "H"})};
	const TaxonomyStore plain(rows);
	const TaxonomyStore store(rows, DefaultBadNameTokens(), pins);
	CHECK(plain.PinCount() == 0);

	REQUIRE(store.RowCount() == 2);
	CHECK(store.FeatureId(1) == "G2");
	CHECK_FALSE(store.FindRow("P1").has_value());
	for (size_t row = 0; row < rows.size(); row++) {
		for (size_t rank = 0; rank < kLineageRanks.size(); rank++) {
			INFO("row " << row << ", rank " << rank);
			CHECK(Text(store, row, rank) == Text(plain, row, rank));
		}
	}

	REQUIRE(store.PinCount() == 2);
	CHECK(store.PinFeatureId(0) == "G2");
	CHECK(store.PinFeatureId(1) == "P1");
	CHECK(store.FindPin("G2") == std::optional<size_t>(0));
	CHECK(store.FindPin("P1") == std::optional<size_t>(1));
	CHECK(store.FindRow("G2") == std::optional<size_t>(1));
	CHECK_FALSE(store.FindPin("G1").has_value());
	CHECK_FALSE(plain.FindPin("G2").has_value());
	CHECK(PinText(store, 0, kSpecies) == "F h");
	CHECK(PinText(store, 1, kGenus) == "H");
	CHECK(PinText(store, 1, kSpecies) == "<missing>");
	CHECK(store.IsPinInformative(0));
	CHECK(store.PinName(0, kGenus) == store.Name(0, kGenus));

	const NameId h = store.PinName(1, kGenus);
	REQUIRE(h != kMissingName);
	const NameId parent = store.Parent(kGenus, h);
	REQUIRE(parent != kMissingName);
	CHECK(store.NameText(kFamily, parent) == "E");
}

// The taxonomy and the pins must form one hierarchy: a pin that put one of the taxonomy's names
// under another parent would hold a tip to a lineage the taxonomy says does not exist. It is an
// input error, as a name under two parents in the taxonomy is, and it says which relation gave each
// parent.
TEST_CASE("TaxonomyStore rejects a pin that puts a taxonomy name under another parent", "[taxonomy_store]") {
	const std::vector<TaxonomyRow> rows {Row("G1", {"A", "B", "C", "D", "E1", "Foo"})};
	SECTION("the error names the name, its rank, and each relation's lineage above it") {
		const auto thrown = ProblemsOf(rows, {Row("P1", {"A", "B", "C", "D", "E2", "Foo"})});
		CHECK(thrown.relation == TaxonomyRelation::kTaxonomyAndPins);
		CHECK_THAT(thrown.message, StartsWith("taxonomy and pins: 1 problem:"));
		CHECK_THAT(thrown.message, ContainsSubstring("'Foo' (genus) is under different family names in the taxonomy "
		                                             "[d__A; p__B; c__C; o__D; f__E1] and in the pins "
		                                             "[d__A; p__B; c__C; o__D; f__E2]"));
	}
	SECTION("a domain is a parent too") {
		const auto thrown = ProblemsOf(rows, {Row("P1", {"Z", "B"})});
		CHECK(thrown.relation == TaxonomyRelation::kTaxonomyAndPins);
		CHECK_THAT(thrown.message, ContainsSubstring("'B' (phylum) is under different domain names in the taxonomy "
		                                             "[d__A] and in the pins [d__Z]"));
	}
	SECTION("a conflict is one problem, however many pins repeat it") {
		const auto thrown = ProblemsOf(
		    rows, {Row("P1", {"A", "B", "C", "D", "E2", "Foo"}), Row("P2", {"A", "B", "C", "D", "E2", "Foo"})});
		CHECK_THAT(thrown.message, StartsWith("taxonomy and pins: 1 problem:"));
	}
	SECTION("a pin under the taxonomy's parents is no problem") {
		CHECK(PinsTaken(rows, {Row("P1", {"A", "B", "C", "D", "E1", "Foo", "Foo x"})}) == 1);
	}
}

// A name the pins give must have one parent across them, so that walking Parent() from it gives one
// lineage. The pins then disagree with themselves, whatever the taxonomy says, so the problem is
// theirs, as a taxonomy's own conflict is the taxonomy's, and taxonomy_violations over the pins
// lists it.
TEST_CASE("TaxonomyStore rejects pins that put a name under two parents", "[taxonomy_store]") {
	SECTION("a name only the pins have") {
		const auto thrown = ProblemsOf({Row("G1", {"A", "B"})}, {Row("P1", {"A", "B", "C", "D", "E1", "Foo"}),
		                                                         Row("P2", {"A", "B", "C", "D", "E2", "Foo"})});
		CHECK(thrown.relation == TaxonomyRelation::kPins);
		CHECK_THAT(thrown.message, StartsWith("pins: 1 problem:"));
		CHECK_THAT(thrown.message, ContainsSubstring("'Foo' (genus) is under 2 different family names: "
		                                             "[d__A; p__B; c__C; o__D; f__E1], "
		                                             "[d__A; p__B; c__C; o__D; f__E2]"));
	}
	SECTION("a name the taxonomy has too, under one of the two") {
		const auto thrown =
		    ProblemsOf({Row("G1", {"A", "B", "C", "D", "E1", "Foo"})},
		               {Row("P1", {"A", "B", "C", "D", "E1", "Foo"}), Row("P2", {"A", "B", "C", "D", "E2", "Foo"})});
		CHECK(thrown.relation == TaxonomyRelation::kPins);
	}
	// A taxonomy's own conflict is the taxonomy's, so the pointer goes to it, and it is found
	// first: the pins are judged against the taxonomy's names.
	SECTION("the taxonomy's own conflict, reported first and as the taxonomy's") {
		const std::vector<TaxonomyRow> rows {Row("G1", {"A", "B", "C", "D", "E1", "Bar"}),
		                                     Row("G2", {"A", "B", "C", "D", "E2", "Bar"})};
		for (const auto &pins : {std::vector<TaxonomyRow> {Row("P1", {"A", "B", "C", "D", "E1", "Foo"})},
		                         std::vector<TaxonomyRow> {Row("P1", {"A", "B", "C", "D", "E1", "Foo"}),
		                                                   Row("P2", {"A", "B", "C", "D", "E2", "Foo"})}}) {
			const auto thrown = ProblemsOf(rows, pins);
			CHECK(thrown.relation == TaxonomyRelation::kTaxonomy);
			CHECK_THAT(thrown.message, StartsWith("taxonomy: 1 problem:"));
			CHECK_THAT(thrown.message, ContainsSubstring("'Bar' (genus)"));
		}
	}
}

// Pins are read as the taxonomy is: a repeated id, a gap or a value that is not a bare name would
// read as two lineages or none. The problems are the pins', so a caller points at
// taxonomy_violations over the pins. The taxonomy is checked first.
TEST_CASE("TaxonomyStore checks the pins' rows as it checks the taxonomy's", "[taxonomy_store]") {
	const std::vector<TaxonomyRow> rows {Row("G1", {"A", "B"})};
	SECTION("the problems are the pins', in the taxonomy's words") {
		const auto thrown = ProblemsOf(rows, {Row("P1", {"A", "B"}), Row("P1", {"A", "C"}),
		                                      Row("P2", {"A", std::nullopt, "C"}), Row("P3", {"A", " B"})});
		CHECK(thrown.relation == TaxonomyRelation::kPins);
		CHECK_THAT(thrown.message, StartsWith("pins: 3 problems:"));
		CHECK_THAT(thrown.message, ContainsSubstring("feature_id 'P1' appears 2 times"));
		CHECK_THAT(thrown.message,
		           ContainsSubstring("feature_id 'P2': 'phylum' is NULL but deeper rank 'class' is not"));
		CHECK_THAT(thrown.message,
		           ContainsSubstring("feature_id 'P3', column 'phylum': value ' B' starts or ends with whitespace"));
	}
	SECTION("a taxonomy with problems is reported first") {
		const auto thrown = ProblemsOf({Row("G1", {"A", " B"})}, {Row("P1", {"A", " B"})});
		CHECK(thrown.relation == TaxonomyRelation::kTaxonomy);
		CHECK_THAT(thrown.message, StartsWith("taxonomy: 1 problem:"));
	}
	SECTION("an id in both is no repeat: a pin is for a tip the taxonomy may also name") {
		CHECK(PinsTaken(rows, {Row("G1", {"A", "B", "C"})}) == 1);
	}
}

// A pinned tip's own taxonomy row must agree with its pin, or the tip would be counted under one
// lineage and held to another. They agree when, at every rank both name, the row names the pinned
// name or a polyphyletic form of it: GTDB's g__Foo_A is one of the clades g__Foo was split into, so
// it holds a pin of g__Foo. Either may go deeper than the other.
TEST_CASE("TaxonomyStore rejects a pinned id whose taxonomy row disagrees with its pin", "[taxonomy_store]") {
	SECTION("a different name at a rank both name") {
		const auto thrown =
		    ProblemsOf({Row("G1", {"A", "B", "C", "D", "E", "Bar"}), Row("G2", {"A", "B", "C", "D", "E", "Foo"})},
		               {Row("G1", {"A", "B", "C", "D", "E", "Foo", "Foo x"})});
		CHECK(thrown.relation == TaxonomyRelation::kTaxonomyAndPins);
		CHECK_THAT(thrown.message, StartsWith("taxonomy and pins: 1 problem:"));
		CHECK_THAT(thrown.message,
		           ContainsSubstring("feature_id 'G1' is pinned to 'Foo' (genus), but its taxonomy row names 'Bar'"));
	}
	SECTION("one problem per pin, at the first rank that disagrees") {
		const auto thrown = ProblemsOf({Row("G1", {"A", "B", "C", "D", "E", "Bar", "Bar y"})},
		                               {Row("G1", {"A", "B", "C", "D", "E", "Foo", "Foo x"})});
		CHECK_THAT(thrown.message, StartsWith("taxonomy and pins: 1 problem:"));
		CHECK_THAT(thrown.message, ContainsSubstring("pinned to 'Foo' (genus)"));
	}
	SECTION("the pin may go deeper than the row, and the row deeper than the pin") {
		const std::vector<TaxonomyRow> rows {Row("G1", {"A", "B", "C", "D", "E", "Foo"}),
		                                     Row("G2", {"A", "B", "C", "D", "E", "Foo", "Foo y"})};
		CHECK(PinsTaken(rows, {Row("G1", {"A", "B", "C", "D", "E", "Foo", "Foo x"}),
		                       Row("G2", {"A", "B", "C", "D", "E", "Foo"})}) == 2);
	}
	SECTION("a polyphyletic form agrees, at the genus and in a species' genus part") {
		CHECK(PinsTaken({Row("G1", {"A", "B", "C", "D", "E", "Foo_A", "Foo_A x"})},
		                {Row("G1", {"A", "B", "C", "D", "E", "Foo", "Foo x"})}) == 1);
	}
	SECTION("the form rule runs one way, and a species' rest must be equal") {
		struct Case {
			std::string why;
			std::string row_genus;
			std::optional<std::string> row_species;
			std::string pin_genus;
			std::optional<std::string> pin_species;
			std::string problem;
		};
		// The last case: numbers are aside only where decoration added them. In an input they are
		// part of the name.
		const std::vector<Case> cases {{"backwards: Foo is not a form of Foo_A", "Foo", std::nullopt, "Foo_A",
		                                std::nullopt, "is pinned to 'Foo_A' (genus), but its taxonomy row names 'Foo'"},
		                               {"sideways: Foo_B is not a form of Foo_A", "Foo_B", std::nullopt, "Foo_A",
		                                std::nullopt,
		                                "is pinned to 'Foo_A' (genus), but its taxonomy row names 'Foo_B'"},
		                               {"the epithets differ", "Foo_A", "Foo_A y", "Foo", "Foo x",
		                                "is pinned to 'Foo x' (species), but its taxonomy row names 'Foo_A y'"},
		                               {"a digit suffix is not a form", "Foo_2", std::nullopt, "Foo", std::nullopt,
		                                "is pinned to 'Foo' (genus), but its taxonomy row names 'Foo_2'"}};
		for (const auto &c : cases) {
			INFO(c.why);
			const auto thrown = ProblemsOf({Row("G1", {"A", "B", "C", "D", "E", c.row_genus, c.row_species})},
			                               {Row("G1", {"A", "B", "C", "D", "E", c.pin_genus, c.pin_species})});
			CHECK(thrown.relation == TaxonomyRelation::kTaxonomyAndPins);
			CHECK_THAT(thrown.message, StartsWith("taxonomy and pins: 1 problem:"));
			CHECK_THAT(thrown.message, ContainsSubstring("feature_id 'G1' " + c.problem));
		}
	}
	SECTION("the two are compared as cleaned") {
		// The row's family is a placeholder, so the row names no family to disagree with.
		CHECK(PinsTaken({Row("G1", {"A", "B", "C", "D", "uncultured E", "Foo"})},
		                {Row("G1", {"A", "B", "C", "D", "E2", "Foo"})}) == 1);
	}
}

// Pins are cleaned as the taxonomy is, as tax2tree cleans its secondary taxonomy: a placeholder is
// no name to hold a tip to. The cuts are recorded apart from the taxonomy's, so that a caller can
// report them as the pins'.
TEST_CASE("TaxonomyStore cleans pins as it cleans the taxonomy", "[taxonomy_store]") {
	const std::vector<TaxonomyRow> rows {Row("G1", {"A", "B", "C", "D", "E1", "Foo"})};
	SECTION("a pin is truncated at its first bad name, and the cut recorded") {
		TaxonomyStore store(rows, DefaultBadNameTokens(),
		                    {Row("P1", {"A", "B", "C", "D", "uncultured family", "Bar", "Bar x"})});
		REQUIRE(store.PinCount() == 1);
		CHECK(PinText(store, 0, kOrder) == "D");
		CHECK(PinText(store, 0, kFamily) == "<missing>");
		CHECK(PinText(store, 0, kGenus) == "<missing>");
		REQUIRE(store.PinTruncations().size() == 1);
		CHECK(store.PinTruncations()[0].row == 0);
		CHECK(store.PinTruncations()[0].rank == kFamily);
		CHECK(store.PinTruncations()[0].token == "uncultured");
		CHECK(store.Truncations().empty());
	}
	SECTION("the caller's tokens apply to the pins too") {
		TaxonomyStore store(rows, {"candidatus"}, {Row("P1", {"A", "B", "C", "Candidatus Foo"})});
		REQUIRE(store.PinCount() == 1);
		CHECK(PinText(store, 0, kOrder) == "<missing>");
	}
	SECTION("a pin left without a domain or a phylum is wiped") {
		TaxonomyStore store(rows, DefaultBadNameTokens(),
		                    {Row("P1", {"A", "unclassified Bacteria", "C"}), Row("P2", {"A"}), Row("P3", {})});
		REQUIRE(store.PinCount() == 3);
		CHECK_FALSE(store.IsPinInformative(0));
		CHECK_FALSE(store.IsPinInformative(1));
		// All NULL from the start: nothing to hold, and nothing was removed.
		CHECK_FALSE(store.IsPinInformative(2));
		CHECK(store.WipedPins() == std::vector<size_t> {0, 1});
		CHECK(store.WipedRows().empty());
	}
	SECTION("a name cleaning removed from a pin cannot conflict") {
		CHECK(PinsTaken(rows, {Row("P1", {"A", "B", "C", "D", "uncultured E2", "Foo"})}) == 1);
	}
}

// HoldsPinnedName decides whether a name holds a pinned name: the name itself, or a polyphyletic
// form of it with a capital-letters suffix, one way only. A species holds a pinned species by its
// genus part so, and the rest of its name exactly; a species with no space is all genus part.
TEST_CASE("HoldsPinnedName holds a pinned name as itself or a form of it", "[taxonomy_store]") {
	const size_t genus = kSpeciesRank - 1;
	struct Case {
		size_t rank;
		const char *name;
		const char *pinned;
		bool holds;
	};
	const std::vector<Case> cases {
	    {genus, "Foo", "Foo", true},
	    {genus, "Foo_A", "Foo", true},
	    {genus, "Foo_AB", "Foo", true},
	    {genus, "Foo", "Foo_A", false},
	    {genus, "Foo_B", "Foo_A", false},
	    {genus, "Foo_2", "Foo", false},
	    {genus, "Foo_A2", "Foo", false},
	    {genus, "Bar", "Foo", false},
	    {kSpeciesRank, "Foo bar", "Foo bar", true},
	    {kSpeciesRank, "Foo_A bar", "Foo bar", true},
	    {kSpeciesRank, "Foo bar_A", "Foo bar", false},
	    {kSpeciesRank, "Foo qux", "Foo bar", false},
	    {kSpeciesRank, "Foo bar", "Foo_A bar", false},
	    {kSpeciesRank, "Foo", "Foo", true},
	    {kSpeciesRank, "Foo_A", "Foo", true},
	    {kSpeciesRank, "Foo_A bar", "Foo", false},
	    {kSpeciesRank, "Foo", "Foo bar", false},
	};
	for (const auto &c : cases) {
		INFO(kLineageRanks[c.rank].column << ": '" << c.name << "' holds '" << c.pinned << "'");
		CHECK(HoldsPinnedName(c.rank, c.name, c.pinned) == c.holds);
	}
}
