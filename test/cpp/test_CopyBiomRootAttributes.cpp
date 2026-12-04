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

// A directory of its own, removed when the test ends, failed or not
struct ScratchDir {
	std::filesystem::path path;

	ScratchDir() {
		path = std::filesystem::temp_directory_path() /
		       ("miint_copy_biom_root_attributes_" +
		        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
		std::filesystem::create_directories(path);
	}

	~ScratchDir() {
		std::error_code ignored;
		std::filesystem::remove_all(path, ignored);
	}
};

std::string ReadStringAttribute(const std::filesystem::path &file, const std::string &name) {
	H5::H5File h5(file.string(), H5F_ACC_RDONLY);
	H5::Attribute attribute = h5.openGroup("/").openAttribute(name);
	std::string value;
	attribute.read(attribute.getStrType(), value);
	return value;
}

// Writes a one-cell table to `target` with the given COPY options after FORMAT BIOM
void CopyOneCell(const std::filesystem::path &target, const std::string &options = "") {
	DuckDB db(nullptr);
	Connection con(db);
	auto copied = con.Query("COPY (SELECT 'F1' AS feature_id, 'S1' AS sample_id, 1.0::DOUBLE AS value) TO '" +
	                        target.string() + "' (FORMAT BIOM" + options + ")");
	INFO((copied->HasError() ? copied->GetError() : std::string()));
	REQUIRE_FALSE(copied->HasError());
}

} // namespace

// Why this value: WriteRootAttributes, src/copy_biom.cpp
TEST_CASE("COPY FORMAT BIOM writes 'OTU table' as the table type", "[biom][copy]") {
	ScratchDir dir;
	auto target = dir.path / "table.biom";
	CopyOneCell(target);
	REQUIRE(ReadStringAttribute(target, "type") == "OTU table");
}

TEST_CASE("COPY FORMAT BIOM writes an empty ID and GENERATED_BY as empty attributes", "[biom][copy]") {
	ScratchDir dir;
	auto target = dir.path / "empty.biom";
	CopyOneCell(target, ", ID '', GENERATED_BY ''");
	REQUIRE(ReadStringAttribute(target, "id").empty());
	REQUIRE(ReadStringAttribute(target, "generated-by").empty());
}
