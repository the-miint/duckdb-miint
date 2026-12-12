// The fragments under src/reference/ are the one source of the descriptions that .manual and duckdb_functions() show.
// A name registered without a fragment shows no description, and the SQL tests, which check the names they know, do
// not notice. These tests scan the system catalog for every function, macro and COPY format miint registers:
//
// - each public name has a fragment or is on src/reference/_undocumented.txt, so a new name must take one or the other,
//   and `scripts/generate-reference.py check` refuses a documented name on the list, so documenting a name takes
//   it off;
// - each documented function carries its description and its group on every catalog entry;
// - duckdb_functions() lists no COPY format. The COPY fragments are compiled apart from the functions, with no
//   FunctionDescription, because nothing would show one; a DuckDB that starts listing COPY formats must be noticed;
// - in reverse, each documented name is registered, unless its fragment requires a library the build lacks
//   (<!-- manual:requires ... -->). The scans above start from the catalog, so they cannot see a fragment whose name
//   is never registered;
// - and no documented name is registered while a library its fragment requires is absent, so a misspelled library
//   cannot excuse the name in every build.

#include <catch2/catch_test_macros.hpp>

#include "duckdb/catalog/catalog.hpp"
#include "duckdb/catalog/catalog_entry/function_entry.hpp"
#include "duckdb/catalog/catalog_entry/schema_catalog_entry.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"
#include "function_reference.hpp"

#include <map>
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
	     "miint::reference::Register:"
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

TEST_CASE("The reverse check reports a documented name that is not registered", "[reference]") {
	// A registration dropped or renamed leaves its fragment documenting a name no build has.
	std::vector<miint::reference::DocumentedName> documented {{"dropped", {}}, {"kept", {}}};
	CHECK(miint::reference::MissingDocumented(documented, {"kept"}, {"hmmer"}) == std::set<std::string> {"dropped"});
}

TEST_CASE("The reverse check excuses a missing name only when a library it requires is absent", "[reference]") {
	// A name behind an #ifdef MIINT_HAS_* is registered by every build that has its libraries, so in such a build it
	// is as missing as any other name. Any one absent library is enough to excuse it: the registration needs them
	// all.
	std::vector<miint::reference::DocumentedName> documented {
	    {"needs_absent", {"vsearch"}},
	    {"needs_present", {"hmmer"}},
	    {"needs_one_absent", {"hmmer", "vsearch"}},
	};
	CHECK(miint::reference::MissingDocumented(documented, {}, {"hmmer"}) == std::set<std::string> {"needs_present"});
}

TEST_CASE("The reverse check passes a registered name, optional or not", "[reference]") {
	std::vector<miint::reference::DocumentedName> documented {{"plain", {}}, {"optional", {"hmmer"}}, {"dropped", {}}};
	CHECK(miint::reference::MissingDocumented(documented, {"plain", "optional"}, {"hmmer"}) ==
	      std::set<std::string> {"dropped"});
}

TEST_CASE("The reverse check reports a registered name whose required library is absent", "[reference]") {
	// A library misspelled in manual:requires, Vsearch for vsearch, is absent from every build, so it would excuse the
	// name everywhere, even in a build that has vsearch and dropped the registration. A build that registers the name
	// has every library the name needs, so there the misspelling shows.
	std::vector<miint::reference::DocumentedName> documented {
	    {"misspelled", {"Vsearch"}},
	    {"spelled", {"vsearch"}},
	    {"plain", {}},
	    {"misspelled_and_missing", {"Vsearch"}},
	};
	CHECK(miint::reference::RegisteredWithAbsentLibrary(documented, {"misspelled", "spelled", "plain"}, {"vsearch"}) ==
	      std::set<std::string> {"misspelled"});
}

TEST_CASE("Every documented name is registered, unless a library it requires is absent from the build", "[reference]") {
	Fixture fixture;
	std::set<std::string> registered;
	for (auto &entry : fixture.registered) {
		registered.insert(entry.name);
	}
	auto result = fixture.con.Query("SELECT library FROM miint_versions()");
	REQUIRE_FALSE(result->HasError());
	std::set<std::string> libraries;
	while (auto chunk = result->Fetch()) {
		for (idx_t row = 0; row < chunk->size(); row++) {
			libraries.insert(chunk->GetValue(0, row).ToString());
		}
	}
	auto documented = miint::reference::DocumentedNames();

	// Without these, an empty list on any side would pass the check below. read_fastx is a documented function and
	// fasta a documented COPY format.
	REQUIRE(libraries.count("htslib") == 1);
	std::map<std::string, std::vector<std::string>> requires_by_name;
	for (auto &name : documented) {
		requires_by_name[name.name] = name.libraries;
	}
	for (auto name : {"read_fastx", "fasta"}) {
		INFO(name << " is documented but missing from DocumentedNames(), which must hold every documented function "
		             "and COPY format");
		CHECK(requires_by_name.count(name) == 1);
	}
	// And the names carry their libraries, for functions and for a COPY format. Without them, a build lacking one of
	// these libraries would fail the check below on a name it cannot register.
	CHECK(requires_by_name["mask_dust"] == std::vector<std::string> {"vsearch"});
	CHECK(requires_by_name["search_sequences_hmmsearch"] == std::vector<std::string> {"hmmer"});
	CHECK(requires_by_name["biom"] == std::vector<std::string> {"HDF5"});

	auto missing = miint::reference::MissingDocumented(documented, registered, libraries);
	INFO("These documented names are not registered, though this build has every library their fragments require "
	     "(<!-- manual:requires ... -->): register each, or correct its fragment:"
	     << Lines(missing));
	CHECK(missing.empty());

	auto misdeclared = miint::reference::RegisteredWithAbsentLibrary(documented, registered, libraries);
	INFO("These documented names are registered, though their fragments require a library miint_versions() does not "
	     "list: correct the library's spelling in the fragment's manual:requires, or remove it:"
	     << Lines(misdeclared));
	CHECK(misdeclared.empty());
}
