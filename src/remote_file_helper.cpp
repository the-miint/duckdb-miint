#include "remote_file_helper.hpp"

#include <atomic>
#include <chrono>
#include <cstdio>
#include <random>
#include <thread>
#ifdef _WIN32
#include <windows.h>
#endif

#ifdef MIINT_STATIC_BUILD
#include "duckdb/common/exception.hpp"
#include "duckdb/common/file_open_flags.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/storage/buffer_manager.hpp"
#endif

namespace miint {

// ===== ResolvedFileSet =====

// Removes a temp file, or a temp directory and what is in it. Best-effort: never throws.
static void RemoveTemp(const std::string &path) {
	if (std::remove(path.c_str()) == 0) {
		return;
	}
#ifdef MIINT_STATIC_BUILD
	try {
		duckdb::FileSystem::CreateLocal()->RemoveDirectory(path);
	} catch (...) {
	}
#endif
}

ResolvedFileSet::~ResolvedFileSet() {
	for (auto &f : files_) {
		if (f.is_temp) {
			RemoveTemp(f.local_path);
		}
	}
}

void ResolvedFileSet::Add(ResolvedFile file) {
	files_.push_back(std::move(file));
}

const std::vector<ResolvedFile> &ResolvedFileSet::Files() const {
	return files_;
}

// ===== RemoteFileHelper =====

static bool IsAsciiLetter(char c) {
	return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z');
}

// The length of the URI scheme `path` starts with ("s3" in "s3://..."), or 0 if it has none: an ASCII
// letter, then ASCII letters, digits, '+', '-' or '.', then "://" (RFC 3986). One letter is a Windows
// drive ("C://"). DuckDB's Path::IsRemote is not used: this file is also built into the C++ test binary,
// which does not link DuckDB, and Path takes a scheme that starts with a digit.
static size_t UriSchemeLength(const std::string &path) {
	const size_t sep = path.find("://");
	if (sep == std::string::npos || sep < 2 || !IsAsciiLetter(path[0])) {
		return 0;
	}
	for (size_t i = 1; i < sep; i++) {
		const char c = path[i];
		if (!IsAsciiLetter(c) && !(c >= '0' && c <= '9') && c != '+' && c != '-' && c != '.') {
			return 0;
		}
	}
	return sep;
}

bool RemoteFileHelper::IsRemotePath(const std::string &path) {
	const size_t len = UriSchemeLength(path);
	if (len == 0) {
		return false;
	}
	static constexpr char FILE_SCHEME[] = "file";
	if (len != sizeof(FILE_SCHEME) - 1) {
		return true;
	}
	for (size_t i = 0; i < len; i++) {
		if ((path[i] | 0x20) != FILE_SCHEME[i]) {
			return true;
		}
	}
	return false;
}

bool RemoteFileHelper::ReadThroughFileSystem(const std::string &path) {
#ifdef __EMSCRIPTEN__
	return true;
#else
	return IsRemotePath(path);
#endif
}

ResolvedFile RemoteFileHelper::ResolveToLocal(const std::string &path) {
	if (IsRemotePath(path)) {
		throw std::runtime_error(
		    "Remote path requires FileSystem context. Use the overload with FileSystem & ClientContext.");
	}
	return {path, false};
}

#ifdef MIINT_STATIC_BUILD

static constexpr duckdb::idx_t DOWNLOAD_BUFFER_SIZE = 1048576; // 1MB — matches DuckDB httpfs chunk size

std::string RemoteFileHelper::GetTempDirectory(duckdb::ClientContext &context) {
	auto &buffer_manager = duckdb::BufferManager::GetBufferManager(context);
	const auto &temp_dir = buffer_manager.GetTemporaryDirectory();
	if (!temp_dir.empty()) {
		return temp_dir;
	}
#ifdef EMSCRIPTEN
	return "/tmp";
#elif defined(_WIN32)
	char buf[260];
	DWORD len = GetTempPathA(260, buf);
	if (len > 0 && len < 260) {
		return std::string(buf, len);
	}
	return "C:\\Temp";
#else
	return "/tmp";
#endif
}

static std::string GenerateTempFileName() {
	// The call count keeps names unique within the process (WASM's clock is coarse, and it has one
	// thread); the clock and thread seed only tell apart processes sharing the temp directory.
	auto seed = static_cast<uint64_t>(std::chrono::steady_clock::now().time_since_epoch().count()) ^
	            (std::hash<std::thread::id> {}(std::this_thread::get_id()) * 2654435761ULL);
	std::mt19937_64 rng(seed);
	auto rand_val = rng();
	static std::atomic<uint64_t> calls {0};
	return duckdb::StringUtil::Format("miint_%016llx_%llu.tmp", static_cast<unsigned long long>(rand_val),
	                                  static_cast<unsigned long long>(calls++));
}

// A new temp path, for a file or a directory, on the file system the C library sees (`local_fs`).
static std::string NewLocalTempPath(duckdb::ClientContext &context, duckdb::FileSystem &local_fs) {
#ifdef __EMSCRIPTEN__
	// Not the temp_directory duckdb-wasm sets (js_buffer://tmp): that is in its own file table.
	const std::string temp_dir = "/tmp";
#else
	auto temp_dir = RemoteFileHelper::GetTempDirectory(context);
#endif
	// DuckDB creates the temp directory lazily when the buffer manager spills;
	// a pure-read workload may never trigger that path, so ensure it exists
	// before we try to write. Recursive form handles user-configured nested
	// paths (e.g. SET temp_directory = '/var/run/myapp/nested/tmp').
	local_fs.CreateDirectoriesRecursive(temp_dir);
	return local_fs.JoinPath(temp_dir, GenerateTempFileName());
}

static void CopyFile(duckdb::FileSystem &src_fs, const std::string &src, duckdb::FileSystem &dest_fs,
                     const std::string &dest) {
	using duckdb::FileOpenFlags;
	auto source = src_fs.OpenFile(src, FileOpenFlags(FileOpenFlags::FILE_FLAGS_READ));
	auto out = dest_fs.OpenFile(
	    dest, FileOpenFlags(FileOpenFlags::FILE_FLAGS_WRITE | FileOpenFlags::FILE_FLAGS_FILE_CREATE_NEW));
	auto buffer = duckdb::unique_ptr<char[]>(new char[DOWNLOAD_BUFFER_SIZE]);
	while (true) {
		auto bytes_read = source->Read(buffer.get(), DOWNLOAD_BUFFER_SIZE);
		if (bytes_read == 0) {
			break;
		}
		out->Write(buffer.get(), bytes_read);
	}
	out->Close();
}

// Copies `src` to `dest`: the file, or, when `src` names no file but has files under it (a directory,
// or a prefix of duckdb-wasm's flat file table), each of them to the same relative path under `dest`.
static void CopyTree(duckdb::FileSystem &src_fs, const std::string &src, duckdb::FileSystem &dest_fs,
                     const std::string &dest) {
	if (!src_fs.FileExists(src)) {
		const auto prefix = duckdb::StringUtil::EndsWith(src, "/") ? src : src + "/";
		// A file system that cannot list (httpfs refuses a glob over plain http) has no tree here: the
		// copy below then fails naming `src`.
		duckdb::vector<duckdb::OpenFileInfo> files;
		try {
			files = src_fs.Glob(prefix + "**");
		} catch (const std::exception &) {
		}
		if (!files.empty()) {
			for (const auto &file : files) {
				if (src_fs.DirectoryExists(file.path)) {
					continue;
				}
				if (!duckdb::StringUtil::StartsWith(file.path, prefix)) {
					throw duckdb::IOException("Cannot copy '%s': its file '%s' is not under it", src, file.path);
				}
				const auto to = dest + "/" + file.path.substr(prefix.size());
				dest_fs.CreateDirectoriesRecursive(to.substr(0, to.rfind('/')));
				CopyFile(src_fs, file.path, dest_fs, to);
			}
			return;
		}
	}
	CopyFile(src_fs, src, dest_fs, dest);
}

ResolvedFile RemoteFileHelper::ResolveToLocal(duckdb::FileSystem &fs, duckdb::ClientContext &context,
                                              const std::string &path) {
	if (!ReadThroughFileSystem(path)) {
		return {path, false};
	}
#ifdef __EMSCRIPTEN__
	// The copy is for the C library, which sees the local file system (Emscripten's MEMFS), not `fs`,
	// which is duckdb-wasm's own.
	auto local_fs = duckdb::FileSystem::CreateLocal();
	auto &dest_fs = *local_fs;
#else
	auto &dest_fs = fs;
#endif
	auto temp_path = NewLocalTempPath(context, dest_fs);
	try {
		CopyTree(fs, path, dest_fs, temp_path);
	} catch (...) {
		RemoveTemp(temp_path);
		throw;
	}
	return {temp_path, true};
}

ResolvedFileSet RemoteFileHelper::ResolveAllToLocal(duckdb::FileSystem &fs, duckdb::ClientContext &context,
                                                    const std::vector<std::string> &paths) {
	ResolvedFileSet result;
	for (const auto &path : paths) {
		result.Add(ResolveToLocal(fs, context, path));
	}
	return result;
}

// ===== LocalOutput =====

LocalOutput::LocalOutput(duckdb::FileSystem &fs, duckdb::ClientContext &context, std::string target)
    : LocalOutput(fs, context, target, RemoteFileHelper::ReadThroughFileSystem(target)) {
}

LocalOutput::LocalOutput(duckdb::FileSystem &fs, duckdb::ClientContext &context, std::string target, bool stage)
    : fs_(fs), target_(std::move(target)), path_(target_), staged_(stage) {
	if (staged_) {
		path_ = NewLocalTempPath(context, *duckdb::FileSystem::CreateLocal());
	}
}

LocalOutput::~LocalOutput() {
	if (staged_) {
		RemoveTemp(path_);
	}
}

void LocalOutput::Commit() {
	if (staged_) {
		CopyTree(*duckdb::FileSystem::CreateLocal(), path_, fs_, target_);
	}
}

#endif // MIINT_STATIC_BUILD

} // namespace miint
