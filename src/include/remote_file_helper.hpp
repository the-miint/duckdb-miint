#pragma once
#include <string>
#include <vector>

#ifdef MIINT_STATIC_BUILD
#include "duckdb/common/file_system.hpp"
#include "duckdb/main/client_context.hpp"
#endif

namespace miint {

// Result of resolving a path that may be remote
struct ResolvedFile {
	std::string local_path;
	bool is_temp;

	ResolvedFile(std::string path, bool temp) : local_path(std::move(path)), is_temp(temp) {
	}
};

// RAII wrapper — deletes temp files on destruction
class ResolvedFileSet {
public:
	~ResolvedFileSet();

	// Non-copyable (destructor deletes temp files; copy would double-delete)
	ResolvedFileSet(const ResolvedFileSet &) = delete;
	ResolvedFileSet &operator=(const ResolvedFileSet &) = delete;
	ResolvedFileSet(ResolvedFileSet &&) = default;
	ResolvedFileSet &operator=(ResolvedFileSet &&) = default;
	ResolvedFileSet() = default;

	void Add(ResolvedFile file);
	const std::vector<ResolvedFile> &Files() const;

private:
	std::vector<ResolvedFile> files_;
};

class RemoteFileHelper {
public:
	// Every URI scheme but file:// (https://, s3://, az://, ...) is remote: a caller opens it through
	// DuckDB's file systems or refuses it. Plain paths and file:// URIs are local.
	static bool IsRemotePath(const std::string &path);

	// Whether a reader opens `path` through DuckDB's FileSystem because the C library (fopen, zlib,
	// htslib, HDF5) cannot: a remote path, or in WASM any path. duckdb-wasm keeps its files (registered
	// buffers, File handles, OPFS, COPY output) in its own file table, which Emscripten's C library
	// file system does not see.
	static bool ReadThroughFileSystem(const std::string &path);

	// For local files only — returns path as-is with is_temp=false.
	// Use the overload with FileSystem for remote paths.
	static ResolvedFile ResolveToLocal(const std::string &path);

#ifdef MIINT_STATIC_BUILD
	// Copy a file the C library cannot open (ReadThroughFileSystem) to a temp file it can, and return
	// that path. Other paths are returned as-is.
	static ResolvedFile ResolveToLocal(duckdb::FileSystem &fs, duckdb::ClientContext &context, const std::string &path);

	// Resolve multiple paths
	static ResolvedFileSet ResolveAllToLocal(duckdb::FileSystem &fs, duckdb::ClientContext &context,
	                                         const std::vector<std::string> &paths);

	// Get cross-platform temp directory
	static std::string GetTempDirectory(duckdb::ClientContext &context);
#endif
};

} // namespace miint
