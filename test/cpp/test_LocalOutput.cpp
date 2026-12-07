#include <catch2/catch_test_macros.hpp>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

#include "duckdb.hpp"
#include "remote_file_helper.hpp"

namespace stdfs = std::filesystem;

// A fresh, empty directory for one test case.
static stdfs::path FreshDir(const std::string &name) {
	auto dir = stdfs::temp_directory_path() / ("miint_local_output_" + name);
	stdfs::remove_all(dir);
	stdfs::create_directories(dir);
	return dir;
}

static void WriteText(const stdfs::path &path, const std::string &text) {
	stdfs::create_directories(path.parent_path());
	std::ofstream(path, std::ios::binary) << text;
}

static std::string ReadText(const stdfs::path &path) {
	std::ifstream in(path, std::ios::binary);
	std::stringstream ss;
	ss << in.rdbuf();
	return ss.str();
}

// What WASM does for every target: the writer gets a temp path, and only Commit puts the output at the target. Natively
// a target the C library can write is used as it is, so these stage explicitly.
TEST_CASE("LocalOutput writes a local target in place", "[remote]") {
	duckdb::DuckDB db(nullptr);
	duckdb::Connection con(db);
	auto &fs = duckdb::FileSystem::GetFileSystem(*con.context);
	const auto target = (FreshDir("in_place") / "out.bam").string();

	miint::LocalOutput output(fs, *con.context, target);
	CHECK(output.Path() == target);
	WriteText(output.Path(), "bytes");
	output.Commit();
	CHECK(ReadText(target) == "bytes");
}

TEST_CASE("LocalOutput stages a file and copies it to the target on Commit", "[remote]") {
	duckdb::DuckDB db(nullptr);
	duckdb::Connection con(db);
	auto &fs = duckdb::FileSystem::GetFileSystem(*con.context);
	const auto target = FreshDir("file") / "out.bam";
	WriteText(target, "an older, longer file to replace");

	std::string staged;
	{
		miint::LocalOutput output(fs, *con.context, target.string(), true);
		staged = output.Path();
		CHECK(staged != target.string());
		WriteText(staged, "new bytes");
		CHECK(ReadText(target) == "an older, longer file to replace");
		output.Commit();
		CHECK(ReadText(target) == "new bytes");
	}
	CHECK_FALSE(stdfs::exists(staged));
}

// A RYpe index is a directory: every file under it reaches the same place under the target.
TEST_CASE("LocalOutput copies a staged directory to the target on Commit", "[remote]") {
	duckdb::DuckDB db(nullptr);
	duckdb::Connection con(db);
	auto &fs = duckdb::FileSystem::GetFileSystem(*con.context);
	const auto target = FreshDir("dir") / "index.ryxdi";

	std::string staged;
	{
		miint::LocalOutput output(fs, *con.context, target.string(), true);
		staged = output.Path();
		WriteText(stdfs::path(staged) / "manifest.toml", "k = 32");
		WriteText(stdfs::path(staged) / "inverted" / "shard.0.parquet", "shard");
		output.Commit();
	}
	CHECK(ReadText(target / "manifest.toml") == "k = 32");
	CHECK(ReadText(target / "inverted" / "shard.0.parquet") == "shard");
	CHECK_FALSE(stdfs::exists(staged));
}

// A writer that fails never reaches Commit: nothing appears at the target, and the temp output is removed.
TEST_CASE("LocalOutput without Commit leaves the target alone", "[remote]") {
	duckdb::DuckDB db(nullptr);
	duckdb::Connection con(db);
	auto &fs = duckdb::FileSystem::GetFileSystem(*con.context);
	const auto target = FreshDir("no_commit") / "out.bam";

	std::string staged;
	{
		miint::LocalOutput output(fs, *con.context, target.string(), true);
		staged = output.Path();
		WriteText(staged, "partial");
	}
	CHECK_FALSE(stdfs::exists(target));
	CHECK_FALSE(stdfs::exists(staged));
}
