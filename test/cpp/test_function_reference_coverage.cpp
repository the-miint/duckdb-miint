// The fragments under src/reference/ are the one source of the descriptions that .manual and duckdb_functions() show.
// A name registered without a fragment shows no description, and the SQL tests, which check the names they know, do
// not notice. These tests scan the system catalog for every function, macro and COPY format miint registers:
//
// - each public name has a fragment or is on src/reference/_undocumented.txt, so a new name must take one or the other,
//   and `scripts/generate-reference.py check` refuses a documented name on the list, so documenting a name takes
//   it off;
// - each documented function carries its description and its group on every catalog entry;
// - duckdb_functions() lists no COPY format. The COPY fragments are compiled apart from the functions, with no
//   FunctionDescription, because nothing would show one; a DuckDB that starts listing COPY formats must be noticed.

#include <catch2/catch_test_macros.hpp>

#include "duckdb/catalog/catalog.hpp"
#include "duckdb/catalog/catalog_entry/function_entry.hpp"
#include "duckdb/catalog/catalog_entry/schema_catalog_entry.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"
#include "function_reference.hpp"

#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace {

using namespace duckdb;

// One catalog entry miint registered.
struct Registered {
	std::string name;
	CatalogType type;
	// Empty for a COPY format, which has no FunctionDescription.
	vector<FunctionDescription> descriptions;
};

// Every public entry miint registered, in every schema of the system catalog. A scalar scan also returns aggregates,
// macros and window functions, and a table scan returns table macros.
std::vector<Registered> RegisteredByMiint(ClientContext &context) {
	std::vector<Registered> found;
	// Scanning the catalog needs an open transaction.
	context.RunFunctionInTransaction([&]() {
		Catalog::GetSystemCatalog(context).ScanSchemas(context, [&](SchemaCatalogEntry &schema) {
			for (auto type : {CatalogType::SCALAR_FUNCTION_ENTRY, CatalogType::TABLE_FUNCTION_ENTRY,
			                  CatalogType::PRAGMA_FUNCTION_ENTRY, CatalogType::COPY_FUNCTION_ENTRY}) {
				schema.Scan(context, type, [&](CatalogEntry &entry) {
					auto &name = entry.name.GetIdentifierName();
					if (entry.extension_name != "miint" || StringUtil::StartsWith(name, "_")) {
						return;
					}
					Registered registered {name, entry.type, {}};
					if (entry.type != CatalogType::COPY_FUNCTION_ENTRY) {
						registered.descriptions = entry.Cast<FunctionEntry>().descriptions;
					}
					found.push_back(std::move(registered));
				});
			}
		});
	});
	return found;
}

bool IsCopy(const Registered &entry) {
	return entry.type == CatalogType::COPY_FUNCTION_ENTRY;
}

std::set<std::string> AsSet(const std::vector<std::string> &names) {
	return {names.begin(), names.end()};
}

std::string Lines(const std::set<std::string> &lines) {
	std::ostringstream out;
	for (auto &line : lines) {
		out << "\n  " << line;
	}
	return out.str();
}

struct Fixture {
	DuckDB db;
	Connection con;
	std::vector<Registered> registered;

	Fixture() : db(nullptr), con(db), registered(RegisteredByMiint(*con.context)) {
	}
};

} // namespace

TEST_CASE("The catalog scan finds every kind of entry miint registers", "[reference]") {
	// Without this, a scan that matched nothing would pass every test below.
	Fixture fixture;
	std::set<std::string> found;
	for (auto &entry : fixture.registered) {
		found.insert(entry.name);
	}
	for (auto name : {"read_fastx", "alignment_is_paired", "cigar_pooled_identity", "parse_gff_attributes",
	                  "prodigal_proteins", "fasta"}) {
		INFO(name << " (registered in every build) was not found by the scan");
		CHECK(found.count(name) == 1);
	}
	// And the lookup the tests below rely on finds a documented function's group.
	REQUIRE(miint::reference::FunctionGroup("read_fastx") != nullptr);
	CHECK(std::string(miint::reference::FunctionGroup("read_fastx")) == "reading");
}

TEST_CASE("Every public miint name is documented or on the gap list", "[reference]") {
	Fixture fixture;
	auto gaps = AsSet(miint::reference::Undocumented());
	auto copy_formats = AsSet(miint::reference::CopyFormats());
	std::set<std::string> missing;
	for (auto &entry : fixture.registered) {
		// A function documented as a COPY format, or the reverse, is not documented: the kinds must match.
		bool documented =
		    IsCopy(entry) ? copy_formats.count(entry.name) > 0 : miint::reference::FunctionGroup(entry.name) != nullptr;
		if (!documented && gaps.count(entry.name) == 0) {
			missing.insert(entry.name);
		}
	}
	INFO("These public names have no fragment under src/reference/ and are not on src/reference/_undocumented.txt; "
	     "document each, or add it to the list:"
	     << Lines(missing));
	CHECK(missing.empty());
}

TEST_CASE("Every documented function carries its description and its group", "[reference]") {
	// .manual shows the description, and the group places the function in the reference; DuckDB keeps both per
	// catalog entry, so each entry of a documented name must carry them.
	Fixture fixture;
	std::set<std::string> problems;
	for (auto &entry : fixture.registered) {
		auto group = IsCopy(entry) ? nullptr : miint::reference::FunctionGroup(entry.name);
		if (!group) {
			continue;
		}
		if (entry.descriptions.empty()) {
			problems.insert(entry.name + ": no description");
		}
		if (entry.descriptions.size() > 1) {
			// Describe's entry has no parameter types; DuckDB shows such an entry on every overload only
			// when it is the entry's one description, so the name must be described at one site.
			problems.insert(entry.name + ": more than one description");
		}
		for (auto &description : entry.descriptions) {
			if (description.description.empty()) {
				problems.insert(entry.name + ": an empty description");
			}
			if (description.categories != vector<string> {group}) {
				problems.insert(entry.name + ": categories are not [" + group + "]");
			}
		}
	}
	INFO("Documented functions registered without their reference description; register them through "
	     "miint::reference::Describe:"
	     << Lines(problems));
	CHECK(problems.empty());
}

TEST_CASE("duckdb_functions() lists no COPY format", "[reference]") {
	Fixture fixture;
	std::set<std::string> formats;
	for (auto &entry : fixture.registered) {
		if (IsCopy(entry)) {
			formats.insert(entry.name);
		}
	}
	REQUIRE(formats.count("fasta") == 1);
	auto result = fixture.con.Query("SELECT DISTINCT function_name FROM duckdb_functions()");
	REQUIRE_FALSE(result->HasError());
	std::set<std::string> listed;
	while (auto chunk = result->Fetch()) {
		for (idx_t row = 0; row < chunk->size(); row++) {
			auto name = chunk->GetValue(0, row).ToString();
			if (formats.count(name)) {
				listed.insert(name);
			}
		}
	}
	INFO("duckdb_functions() now lists these COPY formats; their fragments could carry a FunctionDescription:"
	     << Lines(listed));
	CHECK(listed.empty());
}
