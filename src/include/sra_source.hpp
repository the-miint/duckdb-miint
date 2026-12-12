#pragma once

#include <cstdint>
#include <fstream>
#include <functional>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace miint {
namespace sra {

// The bytes of a .sra file are damaged or truncated: a structure the format defines could not
// be read. Distinct from SraUnsupportedError so a caller can tell a bad download from a run
// miint deliberately does not read.
class SraFormatError : public std::runtime_error {
public:
	using std::runtime_error::runtime_error;
};

// The file is well formed but holds something miint does not read: an archive variant never
// seen in public runs, or a kind of run (cSRA, SRA Lite, ...) that is rejected by design. The
// message names what was found, without a prefix; the table function adds the run.
class SraUnsupportedError : public std::runtime_error {
public:
	using std::runtime_error::runtime_error;
};

// Random access to the bytes of one .sra file. ReadAt must be safe to call from several threads
// at once: the table functions decode different row ranges of one run in parallel.
class SraByteSource {
public:
	virtual ~SraByteSource() = default;
	virtual uint64_t Size() const = 0;
	// Reads exactly n bytes at pos, or throws SraFormatError if the file is shorter.
	virtual void ReadAt(uint64_t pos, uint8_t *buf, size_t n) const = 0;
	// A hint that these bytes will be read soon. A source that fetches ahead starts on them; others
	// ignore it.
	virtual void Prefetch(uint64_t pos, uint64_t n) const {
	}

	std::vector<uint8_t> Read(uint64_t pos, size_t n) const;
};

// A local file. Used by the C++ tests; the table functions read through DuckDB's file system.
class SraFileSource : public SraByteSource {
public:
	explicit SraFileSource(const std::string &path);
	uint64_t Size() const override;
	void ReadAt(uint64_t pos, uint8_t *buf, size_t n) const override;

private:
	mutable std::mutex mutex_;
	mutable std::ifstream in_;
	uint64_t size_;
};

// Bytes held in memory: lets a test damage a real file, or build a structure by hand.
class SraMemorySource : public SraByteSource {
public:
	explicit SraMemorySource(std::vector<uint8_t> bytes);
	uint64_t Size() const override;
	void ReadAt(uint64_t pos, uint8_t *buf, size_t n) const override;

private:
	std::vector<uint8_t> bytes_;
};

// Remote .sra files read through many concurrent range requests: one HTTP stream from NCBI's S3
// bucket is several times slower than 16-32 at once (docs/internals/sra-reader.md,
// "Measurements"), so files are fetched in fixed blocks by a pool of workers. A block read on
// demand also queues the blocks after it, so each column a decoder walks through is fetched ahead
// of it. Blocks stay cached up to a bound; past it, blocks already read are dropped first, least
// recently used first, then blocks fetched ahead and not yet read. The bound must hold every
// reader's current and previous block and its read-ahead, or blocks are fetched twice. Blocks
// fetched ahead and not yet read may fill at most three quarters of it, so they cannot push out
// the blocks readers read again and again (a run's small columns); one nothing has asked for while
// readers read a cache's worth of other blocks (past a region a decoder reads) gives way to new
// read-ahead, so such blocks cannot fill that share and stop read-ahead.
//
// One pool serves every file of a scan, so neither its threads nor its memory grow with the number
// of runs read; each file is read through an SraPrefetchingSource.
class SraFetchPool {
public:
	struct Options {
		// Measured on a 1.35 GB run from S3 (docs/internals/sra-reader.md): 2 MiB blocks with 16
		// of read-ahead kept every worker busy and matched a plain parallel download; 4 MiB
		// blocks with less read-ahead left half the workers idle.
		size_t block_size = 2 << 20;
		size_t max_cached_blocks = 96;
		size_t fetch_threads = 32;
		size_t read_ahead = 16;
		// Called at least every INTERRUPT_POLL_INTERVAL while a reader waits for a block; it ends
		// the wait by throwing (DuckDB's BlockingInterruptCheck). Empty: wait without checking.
		std::function<void()> interrupt_check;

		// The options of a scan's pool (read_sra.cpp, OpenTable): `fetch_threads` requests in
		// flight, and cache for `readers` decoding threads, at most 1 GiB.
		static Options ForScan(size_t fetch_threads, size_t readers, size_t block_size);
	};

	explicit SraFetchPool(Options options);
	// Stops the workers; each finishes the fetch it is in.
	~SraFetchPool();
	SraFetchPool(const SraFetchPool &) = delete;
	SraFetchPool &operator=(const SraFetchPool &) = delete;

	// Blocks held now, fetched or queued, across every file.
	size_t CachedBlocks() const;

	// Successful fetches across every file, and how many of them fetched a block of an open file
	// that had been fetched before (dropped from the cache and needed again). Many refetches mean
	// the cache is too small for the scan's working set, and the scan downloads its runs several
	// times over without any error.
	struct FetchCounts {
		uint64_t fetches = 0;
		uint64_t refetches = 0;
	};
	FetchCounts Fetches() const;

	struct State;

private:
	std::shared_ptr<State> state_;
	std::vector<std::thread> workers_;
	friend class SraPrefetchingSource;
};

// One file read through a fetch pool.
class SraPrefetchingSource : public SraByteSource {
public:
	using Options = SraFetchPool::Options;

	// A file sharing `pool` with the scan's other files.
	SraPrefetchingSource(std::shared_ptr<SraFetchPool> pool, std::shared_ptr<const SraByteSource> backend);
	// A file with a pool of its own.
	SraPrefetchingSource(std::shared_ptr<const SraByteSource> backend, Options options);
	// Drops the file's blocks from the pool; a fetch of one already under way finishes unseen.
	~SraPrefetchingSource() override;

	uint64_t Size() const override;
	// Waits for the blocks covering the range; rethrows a fetch's exception, or the interrupt
	// check's.
	void ReadAt(uint64_t pos, uint8_t *buf, size_t n) const override;
	// Queues the blocks covering the range, as far as the cache has room.
	void Prefetch(uint64_t pos, uint64_t n) const override;
	// Blocks the pool holds now, across every file.
	size_t CachedBlocks() const;

private:
	using State = SraFetchPool::State;
	std::shared_ptr<SraFetchPool> pool_;
	uint32_t file_ = 0;
	uint64_t size_ = 0;
};

constexpr int BITS_PER_BYTE = 8;

// Little-endian loads. Every archive variant seen in public runs is little-endian, and a
// big-endian one is rejected when the archive is opened, so the format code reads LE only.
uint16_t LoadU16(const uint8_t *p);
uint32_t LoadU32(const uint8_t *p);
uint64_t LoadU64(const uint8_t *p);

} // namespace sra
} // namespace miint
