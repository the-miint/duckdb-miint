// read_sra and read_ncbi_sra_sequences reword a remote run's failed fetch as their own error, naming the run. A caller
// fetching runs from more than one source decides what to do from the failure's HTTP status: a 404 means this source
// has no object for the run, so it tries the next source; a 503 is transient, so it retries later. Recorded as
// permanent, a transient failure loses the run. The status must therefore survive the rewording as httpfs's
// HTTPException carries it: as `status_code` in the error's extra info, on an error still typed HTTP, since that is
// where clients read it (duckdb-python's HTTPException.status_code is filled only for HTTP errors). Otherwise the only
// way to tell the two apart is to parse the message, whose wording is no contract.
//
// The SQL test runner compares messages only, so these checks need the error object. They need httpfs installed
// under HOME and the range server (test/scripts/range_http_server.py) at MIINT_HTTPS_TEST_URL, so they are hidden
// from a plain run; run_tests.sh's httpfs pass runs them by their tag.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "duckdb/common/error_data.hpp"
#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"

#include <cstdlib>
#include <string>

namespace {

using namespace duckdb;
using Catch::Matchers::StartsWith;

struct FetchFailure {
	std::string why;
	std::string path;
	std::string accession;
	std::string status_code;
};

} // namespace

TEST_CASE("read_sra keeps the HTTP status of a failed fetch", "[read_sra][.httpfs]") {
	const char *base = std::getenv("MIINT_HTTPS_TEST_URL");
	if (base == nullptr || *base == '\0') {
		// Selected by its tag, so its server must be there: a skip would hide that it never ran.
		FAIL("MIINT_HTTPS_TEST_URL is not set; run_tests.sh's httpfs pass sets it and runs this test");
	}
	DuckDB db(nullptr);
	Connection con(db);
	auto load = con.Query("LOAD httpfs");
	INFO((load->HasError() ? load->GetError() : std::string()));
	REQUIRE_FALSE(load->HasError());
	// One quick retry: the 503 case still spends httpfs's retries, as a caller meets it, without the default
	// backoff's half minute.
	for (auto sql : {"SET http_retries = 1", "SET http_retry_wait_ms = 1", "SET http_retry_backoff = 1"}) {
		REQUIRE_FALSE(con.Query(sql)->HasError());
	}

	const FetchFailure failures[] = {
	    {"no object at the URL: the caller tries another source", "/sra/SRR0000000.sra", "SRR0000000", "404"},
	    // Answered to every request, so it is still the status once httpfs's retries are spent.
	    {"service unavailable: the caller retries", "/status/503/sra/SRR4439672.sra", "SRR4439672", "503"},
	    // The HEAD that opens the file succeeds and its range GETs fail: the failure of a read, not of the open.
	    {"reads unavailable once open: the caller retries", "/getstatus/503/sra/SRR4439672.sra", "SRR4439672", "503"},
	};
	for (const auto &f : failures) {
		DYNAMIC_SECTION(f.status_code << ", " << f.why) {
			auto result = con.Query("SELECT count(*) FROM read_sra('" + std::string(base) + f.path + "')");
			REQUIRE(result->HasError());
			const auto &error = result->GetErrorObject();
			INFO(error.Message());
			// Still read_sra's error, naming the run, with its wording unchanged.
			CHECK_THAT(error.RawMessage(), StartsWith("read_sra: " + f.accession + ": "));
			CHECK(error.Type() == ExceptionType::HTTP);
			const auto status = error.ExtraInfo().find("status_code");
			REQUIRE(status != error.ExtraInfo().end());
			CHECK(status->second == f.status_code);
		}
	}
	SECTION("no HTTP response: an I/O error, with no status") {
		// Nothing listens on port 1, so the connection is refused before any response.
		auto result = con.Query("SELECT count(*) FROM read_sra('http://127.0.0.1:1/sra/SRR4439672.sra')");
		REQUIRE(result->HasError());
		const auto &error = result->GetErrorObject();
		INFO(error.Message());
		CHECK_THAT(error.RawMessage(), StartsWith("read_sra: SRR4439672: "));
		CHECK(error.Type() == ExceptionType::IO);
		CHECK(error.ExtraInfo().find("status_code") == error.ExtraInfo().end());
	}
}

TEST_CASE("read_ncbi_sra_sequences keeps the HTTP status of a run it cannot read", "[read_sra][.httpfs]") {
	// The same caller reads runs by accession, through the same fetch pool; with one run asked for, a run that
	// cannot be opened fails the query rather than being skipped, and that failure must carry its status as
	// read_sra's does.
	const char *base = std::getenv("MIINT_HTTPS_TEST_URL");
	if (base == nullptr || *base == '\0') {
		FAIL("MIINT_HTTPS_TEST_URL is not set; run_tests.sh's httpfs pass sets it and runs this test");
	}
	DuckDB db(nullptr);
	Connection con(db);
	auto load = con.Query("LOAD httpfs");
	INFO((load->HasError() ? load->GetError() : std::string()));
	REQUIRE_FALSE(load->HasError());
	for (auto sql : {"SET http_retries = 1", "SET http_retry_wait_ms = 1", "SET http_retry_backoff = 1"}) {
		REQUIRE_FALSE(con.Query(sql)->HasError());
	}

	const FetchFailure failures[] = {
	    {"a run the bucket does not hold: the caller tries another source", "/sra/{acc}.sra", "SRR0000000", "404"},
	    {"service unavailable: the caller retries", "/status/503/sra/{acc}.sra", "SRR4439672", "503"},
	    {"reads unavailable once open: the caller retries", "/getstatus/503/sra/{acc}.sra", "SRR4439672", "503"},
	};
	for (const auto &f : failures) {
		DYNAMIC_SECTION(f.status_code << ", " << f.why) {
			REQUIRE_FALSE(con.Query("SET miint_sra_run_url = '" + std::string(base) + f.path + "'")->HasError());
			auto result = con.Query("SELECT count(*) FROM read_ncbi_sra_sequences('" + f.accession + "')");
			REQUIRE(result->HasError());
			const auto &error = result->GetErrorObject();
			INFO(error.Message());
			CHECK_THAT(error.RawMessage(), StartsWith("read_ncbi_sra_sequences: " + f.accession + ": "));
			CHECK(error.Type() == ExceptionType::HTTP);
			const auto status = error.ExtraInfo().find("status_code");
			REQUIRE(status != error.ExtraInfo().end());
			CHECK(status->second == f.status_code);
		}
	}
}
