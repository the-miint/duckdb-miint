// The root attributes COPY FORMAT BIOM writes, read back with HDF5. read_biom does not return them, so no SQL
// test can check them.
//
// Built only with HDF5 (CMakeLists.txt).

#include <catch2/catch_test_macros.hpp>

#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"

#include <H5Cpp.h>

#include <chrono>
#include <filesystem>
#include <string>

namespace {

using namespace duckdb;

std::string ReadStringAttribute(const std::filesystem::path &file, const std::string &name) {
	H5::H5File h5(file.string(), H5F_ACC_RDONLY);
	H5::Attribute attribute = h5.openGroup("/").openAttribute(name);
	std::string value;
	attribute.read(attribute.getStrType(), value);
	return value;
}

} // namespace

TEST_CASE("COPY FORMAT BIOM writes the table type biom-format validates", "[biom][copy]") {
	DuckDB db(nullptr);
	Connection con(db);
	auto dir = std::filesystem::temp_directory_path() /
	           ("miint_copy_biom_root_attributes_" +
	            std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
	std::filesystem::create_directories(dir);
	auto target = dir / "table.biom";

	auto copied = con.Query("COPY (SELECT 'F1' AS feature_id, 'S1' AS sample_id, 1.0::DOUBLE AS value) TO '" +
	                        target.string() + "' (FORMAT BIOM)");
	REQUIRE_FALSE(copied->HasError());

	// `biom validate-table` refuses an empty type, and any not in the BIOM spec's list
	REQUIRE(ReadStringAttribute(target, "type") == "OTU table");

	std::error_code ignored;
	std::filesystem::remove_all(dir, ignored);
}
