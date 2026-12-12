#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "sra_source.hpp"

#include <algorithm>
#include <atomic>
#include <cstring>
#include <chrono>
#include <condition_variable>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <stdexcept>
#include <thread>
#include <vector>

using namespace miint::sra;

// The prefetching source is what makes reading a run from S3 fast (many range requests in flight):
// it must return exactly the backend's bytes, keep several ranges in flight ahead of a reader,
// bound its memory, and surface a failed fetch to the reader that needed it.

namespace {
// A backend that records the ranges asked of it, optionally slowly, optionally failing.
class RecordingSource : public SraByteSource {
public:
	explicit RecordingSource(size_t size, std::chrono::milliseconds delay = std::chrono::milliseconds(0),
	                         uint8_t salt = 0)
	    : bytes_(size), delay_(delay) {
		for (size_t i = 0; i < size; i++) {
			bytes_[i] = uint8_t(i * 7 + (i >> 9) + salt);
		}
	}
	uint64_t Size() const override {
		return bytes_.size();
	}
	void ReadAt(uint64_t pos, uint8_t *buf, size_t n) const override {
		int now = ++in_flight_;
		int seen = max_in_flight_.load();
		while (now > seen && !max_in_flight_.compare_exchange_weak(seen, now)) {
		}
		{
			std::lock_guard<std::mutex> g(lock_);
			offsets_.insert(pos);
			fetches_[pos]++;
		}
		std::this_thread::sleep_for(delay_);
		--in_flight_;
		if (fail_at_ >= 0 && uint64_t(fail_at_) >= pos && uint64_t(fail_at_) < pos + n) {
			throw std::runtime_error("backend refused the range");
		}
		std::memcpy(buf, bytes_.data() + pos, n);
	}
	std::set<uint64_t> Offsets() const {
		std::lock_guard<std::mutex> g(lock_);
		return offsets_;
	}
	const std::vector<uint8_t> &Bytes() const {
		return bytes_;
	}
	int MaxInFlight() const {
		return max_in_flight_;
	}
	int FetchesOf(uint64_t pos) const {
		std::lock_guard<std::mutex> g(lock_);
		auto it = fetches_.find(pos);
		return it == fetches_.end() ? 0 : it->second;
	}
	int TotalFetches() const {
		std::lock_guard<std::mutex> g(lock_);
		int total = 0;
		for (auto &kv : fetches_) {
			total += kv.second;
		}
		return total;
	}
	int MostFetchesOfOneRange() const {
		std::lock_guard<std::mutex> g(lock_);
		int most = 0;
		for (auto &kv : fetches_) {
			most = std::max(most, kv.second);
		}
		return most;
	}
	std::atomic<int64_t> fail_at_ {-1};

private:
	std::vector<uint8_t> bytes_;
	std::chrono::milliseconds delay_;
	mutable std::mutex lock_;
	mutable std::set<uint64_t> offsets_;
	mutable std::map<uint64_t, int> fetches_;
	mutable std::atomic<int> in_flight_ {0};
	mutable std::atomic<int> max_in_flight_ {0};
};

SraPrefetchingSource::Options SmallBlocks(size_t max_cached = 64) {
	SraPrefetchingSource::Options o;
	o.block_size = 1000;
	o.max_cached_blocks = max_cached;
	o.fetch_threads = 8;
	o.read_ahead = 4;
	return o;
}
} // namespace

TEST_CASE("SraPrefetchingSource returns the backend's bytes for any range", "[sra]") {
	auto backend = std::make_shared<RecordingSource>(25'500);
	SraPrefetchingSource src(backend, SmallBlocks());
	CHECK(src.Size() == 25'500);
	// Ranges inside a block, across block boundaries, ending at the last partial block.
	for (auto [pos, n] : std::vector<std::pair<uint64_t, size_t>> {
	         {0, 10}, {995, 10}, {1999, 3002}, {25'000, 500}, {24'999, 1}, {7, 0}}) {
		std::vector<uint8_t> got(n);
		src.ReadAt(pos, got.data(), n);
		CHECK(std::equal(got.begin(), got.end(), backend->Bytes().begin() + pos));
	}
	std::vector<uint8_t> past(2);
	CHECK_THROWS_AS(src.ReadAt(25'499, past.data(), 2), SraFormatError);
}

TEST_CASE("SraPrefetchingSource is safe from many reading threads", "[sra]") {
	auto backend = std::make_shared<RecordingSource>(200'000);
	SraPrefetchingSource src(backend, SmallBlocks(16));
	std::atomic<int> wrong {0};
	std::vector<std::thread> readers;
	for (int t = 0; t < 8; t++) {
		readers.emplace_back([&, t] {
			std::vector<uint8_t> buf(1500);
			for (uint64_t pos = uint64_t(t) * 9000; pos + 1500 < 200'000; pos += 7300) {
				src.ReadAt(pos, buf.data(), buf.size());
				if (!std::equal(buf.begin(), buf.end(), backend->Bytes().begin() + pos)) {
					wrong++;
				}
			}
		});
	}
	for (auto &r : readers) {
		r.join();
	}
	CHECK(wrong == 0);
}

TEST_CASE("SraPrefetchingSource fetches ahead of a reader, several ranges at once", "[sra]") {
	// A slow backend, as S3 is per request: reading block 0 must queue the next blocks too, and
	// fetch them concurrently, so a reader walking forward finds them ready.
	auto backend = std::make_shared<RecordingSource>(20'000, std::chrono::milliseconds(50));
	SraPrefetchingSource src(backend, SmallBlocks());
	uint8_t b;
	src.ReadAt(0, &b, 1);
	auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
	while (backend->Offsets().size() < 5 && std::chrono::steady_clock::now() < deadline) {
		std::this_thread::sleep_for(std::chrono::milliseconds(5));
	}
	auto offsets = backend->Offsets();
	for (uint64_t block = 0; block <= 4; block++) {
		CHECK(offsets.count(block * 1000) == 1);
	}
	CHECK(backend->MaxInFlight() > 1);
}

TEST_CASE("SraPrefetchingSource keeps no more blocks than it may", "[sra]") {
	// Reading a whole 100-block file through a cache of 6 refetches nothing it still holds and
	// keeps at most 6 blocks: the bound is what keeps a multi-gigabyte run out of memory.
	auto backend = std::make_shared<RecordingSource>(100'000);
	auto o = SmallBlocks(6);
	o.read_ahead = 2;
	SraPrefetchingSource src(backend, o);
	std::vector<uint8_t> buf(1000);
	for (uint64_t pos = 0; pos < 100'000; pos += 1000) {
		src.ReadAt(pos, buf.data(), buf.size());
		REQUIRE(std::equal(buf.begin(), buf.end(), backend->Bytes().begin() + pos));
		REQUIRE(src.CachedBlocks() <= 6);
	}
	CHECK(backend->Offsets().size() == 100);
	CHECK(backend->MostFetchesOfOneRange() == 1);
}

TEST_CASE("SraPrefetchingSource keeps blocks fetched ahead until their readers arrive", "[sra]") {
	// Dropping a block fetched ahead before its reader arrives throws the transfer away and
	// fetches it again. With room for each reader's current and previous block and its read-ahead
	// (readers x (read_ahead + 2), how the scan sizes it), no block is fetched twice. Here 6 readers
	// walk separate regions, each with 4 blocks of read-ahead, through a cache of 48. The regions
	// are 80 blocks long and 100 apart, so no reader's read-ahead runs into another's region.
	auto backend = std::make_shared<RecordingSource>(600'000, std::chrono::milliseconds(2));
	auto o = SmallBlocks(48);
	o.read_ahead = 4;
	SraPrefetchingSource src(backend, o);
	std::vector<std::thread> readers;
	for (int t = 0; t < 6; t++) {
		readers.emplace_back([&, t] {
			std::vector<uint8_t> buf(500);
			for (uint64_t pos = uint64_t(t) * 100'000; pos < uint64_t(t) * 100'000 + 80'000; pos += 500) {
				src.ReadAt(pos, buf.data(), buf.size());
			}
		});
	}
	for (auto &r : readers) {
		r.join();
	}
	CHECK(backend->MostFetchesOfOneRange() == 1);
}

TEST_CASE("SraPrefetchingSource drops blocks already read before blocks fetched ahead", "[sra]") {
	// The scan hints each claimed unit's blobs (Prefetch) on top of every reader's own read-ahead,
	// so the cache can fill. Making room must drop a block a reader is done with, even one used
	// more recently, rather than a block fetched ahead that its reader has yet to arrive at: that
	// block would be fetched a second time. A cache of 10, no per-read read-ahead: 8 blocks hinted
	// and fetched, then blocks 0 and 1 read, then 2 more read.
	auto backend = std::make_shared<RecordingSource>(30'000);
	auto o = SmallBlocks(10);
	o.read_ahead = 0;
	SraPrefetchingSource src(backend, o);
	src.Prefetch(10'000, 8000);
	for (int i = 0; i < 400 && backend->Offsets().size() < 8; i++) {
		std::this_thread::sleep_for(std::chrono::milliseconds(5));
	}
	REQUIRE(backend->Offsets().size() == 8);
	std::vector<uint8_t> buf(1000);
	src.ReadAt(0, buf.data(), buf.size());
	src.ReadAt(1000, buf.data(), buf.size());
	REQUIRE(src.CachedBlocks() == 10);
	src.ReadAt(20'000, buf.data(), buf.size());
	src.ReadAt(21'000, buf.data(), buf.size());
	for (uint64_t pos = 10'000; pos < 18'000; pos += 1000) {
		src.ReadAt(pos, buf.data(), buf.size());
		REQUIRE(std::equal(buf.begin(), buf.end(), backend->Bytes().begin() + pos));
	}
	CHECK(backend->MostFetchesOfOneRange() == 1);
}

TEST_CASE("SraPrefetchingSource leaves part of its cache to blocks readers have read", "[sra]") {
	// A block every unit reads (a run's small columns) must survive read-ahead filling the cache:
	// dropped, it is fetched again for every unit, and a scan downloads its run many times over with
	// no error. Here one block is read between walks of 20 blocks, each with 6 blocks of read-ahead,
	// hinted 8 blocks further on, through a cache of 12.
	auto backend = std::make_shared<RecordingSource>(200'000);
	auto o = SmallBlocks(12);
	o.read_ahead = 6;
	SraPrefetchingSource src(backend, o);
	std::vector<uint8_t> buf(100);
	for (uint64_t walk = 1; walk + 30 < 200; walk += 20) {
		src.ReadAt(0, buf.data(), buf.size());
		src.Prefetch((walk + 20) * 1000, 8000);
		for (uint64_t b = walk; b < walk + 20; b++) {
			src.ReadAt(b * 1000, buf.data(), buf.size());
			src.ReadAt(0, buf.data(), buf.size());
		}
	}
	CHECK(backend->FetchesOf(0) == 1);
	CHECK(src.CachedBlocks() <= 12);
}

TEST_CASE("SraFetchPool counts fetches of blocks it had fetched before", "[sra]") {
	// A scan whose cache is too small re-fetches blocks with no error and no other sign than its
	// time; read_sra warns from these counts.
	auto backend = std::make_shared<RecordingSource>(20'000);
	SraFetchPool::Options o = SmallBlocks(4);
	o.read_ahead = 0;
	auto pool = std::make_shared<SraFetchPool>(o);
	SraPrefetchingSource src(pool, backend);
	std::vector<uint8_t> buf(100);
	for (uint64_t pos = 0; pos < 10'000; pos += 1000) {
		src.ReadAt(pos, buf.data(), buf.size());
	}
	CHECK(pool->Fetches().fetches == 10);
	CHECK(pool->Fetches().refetches == 0);
	src.ReadAt(0, buf.data(), buf.size());    // dropped long since
	src.ReadAt(9000, buf.data(), buf.size()); // still cached
	CHECK(pool->Fetches().fetches == 11);
	CHECK(pool->Fetches().refetches == 1);
}

TEST_CASE("SraPrefetchingSource keeps reading ahead when blocks are never read to the end", "[sra]") {
	// Column files end in bytes no decoder reads (an MD5 trailer, padding, columns that are not
	// read). Blocks holding them must still age out, or they fill the cache, read-ahead stops,
	// and a reader waits for every block in turn: on S3 that cut throughput by more than half.
	// One reader takes half of each of 100 slow blocks through a cache of 8.
	auto backend = std::make_shared<RecordingSource>(100'000, std::chrono::milliseconds(20));
	auto o = SmallBlocks(8);
	o.read_ahead = 4;
	SraPrefetchingSource src(backend, o);
	std::vector<uint8_t> buf(500);
	auto start = std::chrono::steady_clock::now();
	for (uint64_t pos = 0; pos < 100'000; pos += 1000) {
		src.ReadAt(pos, buf.data(), buf.size());
	}
	// Fetched one at a time this takes 100 x 20 ms; with read-ahead about a quarter of that.
	CHECK(std::chrono::steady_clock::now() - start < std::chrono::milliseconds(1200));
	CHECK(backend->MostFetchesOfOneRange() == 1);
}

TEST_CASE("SraPrefetchingSource keeps reading ahead past blocks fetched ahead and never read", "[sra]") {
	// Read-ahead runs past the end of every region a decoder reads (a column, an index) into bytes
	// it never reads (a column it skips, a trailer). Those blocks stay unread, and unread blocks
	// count against the share of the cache read-ahead may fill: if they never age out, a few
	// skipped regions fill that share, read-ahead stops for good, and the reader waits for every
	// block in turn. One reader takes 10 blocks of every 20 (4 more fetched ahead and never read)
	// of 400 slow blocks through a cache of 16.
	auto backend = std::make_shared<RecordingSource>(400'000, std::chrono::milliseconds(20));
	SraPrefetchingSource src(backend, SmallBlocks(16));
	std::vector<uint8_t> buf(100);
	auto start = std::chrono::steady_clock::now();
	for (uint64_t region = 0; region < 400; region += 20) {
		for (uint64_t b = region; b < region + 10; b++) {
			src.ReadAt(b * 1000, buf.data(), buf.size());
		}
	}
	// Fetched one at a time the 200 blocks read take 200 x 20 ms; with read-ahead about a quarter.
	CHECK(std::chrono::steady_clock::now() - start < std::chrono::milliseconds(2000));
	CHECK(backend->MostFetchesOfOneRange() == 1);
	CHECK(src.CachedBlocks() <= 16);
}

TEST_CASE("SraPrefetchingSource gives a failed fetch's error to the reader that needs the block", "[sra]") {
	auto backend = std::make_shared<RecordingSource>(10'000);
	backend->fail_at_ = 5500;
	SraPrefetchingSource src(backend, SmallBlocks());
	std::vector<uint8_t> buf(100);
	src.ReadAt(0, buf.data(), buf.size()); // block 0 fine; blocks 1-4 prefetched
	CHECK_THROWS_WITH(src.ReadAt(5400, buf.data(), buf.size()),
	                  Catch::Matchers::ContainsSubstring("backend refused the range"));
	// Other blocks are unaffected.
	src.ReadAt(7000, buf.data(), buf.size());
	CHECK(std::equal(buf.begin(), buf.end(), backend->Bytes().begin() + 7000));
}

TEST_CASE("SraPrefetchingSource fetches again a block whose read-ahead failed", "[sra]") {
	// A fetch made ahead of any reader can fail on a transient error long before the block is
	// needed; the reader that needs it must get a fresh fetch, not that old error.
	auto backend = std::make_shared<RecordingSource>(10'000);
	backend->fail_at_ = 3500;
	SraPrefetchingSource src(backend, SmallBlocks());
	std::vector<uint8_t> buf(100);
	src.ReadAt(0, buf.data(), buf.size()); // reads ahead into block 3, which fails
	for (int i = 0; i < 200 && !backend->Offsets().count(3000); i++) {
		std::this_thread::sleep_for(std::chrono::milliseconds(5));
	}
	REQUIRE(backend->Offsets().count(3000));
	std::this_thread::sleep_for(std::chrono::milliseconds(50)); // let the failure be recorded
	backend->fail_at_ = -1;
	src.ReadAt(3400, buf.data(), buf.size());
	CHECK(std::equal(buf.begin(), buf.end(), backend->Bytes().begin() + 3400));
	CHECK(backend->FetchesOf(3000) == 2); // the failed read-ahead, then the reader's own fetch
}

TEST_CASE("SraPrefetchingSource rethrows a failed fetch's own exception, not a copy of its message", "[sra]") {
	// read_sra tells a missing run (HTTP 404) from a transient failure (503) by the HTTPException httpfs throws
	// and the status_code it carries. A pool that re-wrapped a worker's exception (as a new exception holding
	// only its message) would lose both, so the reader must get the backend's exception itself: its type and
	// what it carries beyond the message, whether the block was demanded or fetched ahead first.
	struct StatusError : std::runtime_error {
		StatusError(const std::string &msg, int status) : std::runtime_error(msg), status(status) {
		}
		int status;
	};
	class StatusSource : public SraByteSource {
	public:
		uint64_t Size() const override {
			return 10'000;
		}
		void ReadAt(uint64_t pos, uint8_t *buf, size_t n) const override {
			std::this_thread::sleep_for(std::chrono::milliseconds(20));
			if (pos >= 3000) {
				throw StatusError("HTTP 503", 503);
			}
			std::memset(buf, 1, n);
		}
	};
	SraPrefetchingSource src(std::make_shared<StatusSource>(), SmallBlocks());
	std::vector<uint8_t> buf(100);
	auto status_of_read_at = [&](uint64_t pos) {
		try {
			src.ReadAt(pos, buf.data(), buf.size());
		} catch (const StatusError &e) {
			CHECK(std::string(e.what()) == "HTTP 503");
			return e.status;
		}
		return 0;
	};
	SECTION("a block read on demand") {
		CHECK(status_of_read_at(5400) == 503);
	}
	SECTION("a block fetched ahead, then read") {
		src.ReadAt(0, buf.data(), buf.size()); // queues blocks 1-4; 3 and 4 fail
		CHECK(status_of_read_at(3400) == 503); // while the read-ahead may still be in flight
		std::this_thread::sleep_for(std::chrono::milliseconds(100));
		CHECK(status_of_read_at(4400) == 503); // once its failure is recorded
	}
}

TEST_CASE("SraPrefetchingSource can be destroyed with fetches in flight", "[sra]") {
	// A LIMIT ends a scan while blocks are still being fetched; the source must stop its workers
	// without waiting for the whole read-ahead queue.
	auto backend = std::make_shared<RecordingSource>(100'000, std::chrono::milliseconds(20));
	auto o = SmallBlocks();
	o.fetch_threads = 2;
	o.read_ahead = 50;
	auto start = std::chrono::steady_clock::now();
	{
		SraPrefetchingSource src(backend, o);
		uint8_t b;
		src.ReadAt(0, &b, 1);
	}
	CHECK(std::chrono::steady_clock::now() - start < std::chrono::milliseconds(500));
}

namespace {
// A backend whose reads wait until released: a stalled transfer.
class StallingSource : public SraByteSource {
public:
	explicit StallingSource(size_t size) : size_(size) {
	}
	uint64_t Size() const override {
		return size_;
	}
	void ReadAt(uint64_t, uint8_t *buf, size_t n) const override {
		std::unique_lock<std::mutex> g(lock_);
		released_cv_.wait(g, [&] { return released_; });
		std::memset(buf, 0, n);
	}
	void Release() {
		std::lock_guard<std::mutex> g(lock_);
		released_ = true;
		released_cv_.notify_all();
	}

private:
	size_t size_;
	mutable std::mutex lock_;
	mutable std::condition_variable released_cv_;
	bool released_ = false;
};
} // namespace

namespace {
// Counts the reads in flight across every backend that shares it.
struct InFlight {
	std::atomic<int> now {0};
	std::atomic<int> most {0};
};
class SharedCountingSource : public SraByteSource {
public:
	SharedCountingSource(size_t size, std::shared_ptr<InFlight> counter) : size_(size), counter_(std::move(counter)) {
	}
	uint64_t Size() const override {
		return size_;
	}
	void ReadAt(uint64_t, uint8_t *buf, size_t n) const override {
		int now = ++counter_->now;
		int seen = counter_->most.load();
		while (now > seen && !counter_->most.compare_exchange_weak(seen, now)) {
		}
		std::this_thread::sleep_for(std::chrono::milliseconds(10));
		--counter_->now;
		std::memset(buf, 0, n);
	}

private:
	size_t size_;
	std::shared_ptr<InFlight> counter_;
};
} // namespace

TEST_CASE("SraFetchPool keeps every file's fetches within its threads", "[sra]") {
	// A scan of several runs shares one pool sized from DuckDB's threads setting, so the threads
	// and requests in flight do not multiply with the runs being read.
	SraFetchPool::Options o;
	o.block_size = 1000;
	o.max_cached_blocks = 64;
	o.fetch_threads = 2;
	o.read_ahead = 8;
	auto pool = std::make_shared<SraFetchPool>(o);
	auto counter = std::make_shared<InFlight>();
	auto a = std::make_shared<SharedCountingSource>(50'000, counter);
	auto b = std::make_shared<SharedCountingSource>(50'000, counter);
	SraPrefetchingSource fa(pool, a), fb(pool, b);
	std::vector<uint8_t> buf(100);
	std::thread ta([&] {
		for (uint64_t pos = 0; pos < 20'000; pos += 1000) {
			std::vector<uint8_t> local(100);
			fa.ReadAt(pos, local.data(), local.size());
		}
	});
	for (uint64_t pos = 0; pos < 20'000; pos += 1000) {
		fb.ReadAt(pos, buf.data(), buf.size());
	}
	ta.join();
	CHECK(counter->most == 2); // both threads were used, and never more
}

TEST_CASE("SraFetchPool lets an interrupt end a wait on a stalled fetch", "[sra]") {
	// A transfer that stalls must not hold a reader past Ctrl-C or max_execution_time: the wait
	// checks for an interrupt at least every INTERRUPT_POLL_INTERVAL.
	SraFetchPool::Options o;
	o.block_size = 1000;
	o.fetch_threads = 1;
	o.read_ahead = 0;
	auto start = std::chrono::steady_clock::now();
	o.interrupt_check = [&] {
		if (std::chrono::steady_clock::now() - start > std::chrono::milliseconds(200)) {
			throw std::runtime_error("interrupted");
		}
	};
	auto backend = std::make_shared<StallingSource>(10'000);
	{
		auto pool = std::make_shared<SraFetchPool>(o);
		SraPrefetchingSource src(pool, backend);
		uint8_t b;
		// The backend never returns until released, so only the check can have ended the wait.
		CHECK_THROWS_WITH(src.ReadAt(0, &b, 1), Catch::Matchers::ContainsSubstring("interrupted"));
		backend->Release(); // so the pool's worker can finish and be joined
	}
}

TEST_CASE("SraFetchPool drops a file's blocks when the file is closed", "[sra]") {
	// Runs end one after another within a scan; a finished run's blocks must not occupy the shared
	// cache, while the other files' blocks stay.
	SraFetchPool::Options o;
	o.block_size = 1000;
	o.max_cached_blocks = 64;
	o.fetch_threads = 2;
	o.read_ahead = 4;
	auto pool = std::make_shared<SraFetchPool>(o);
	// Different bytes in each file, so a block handed to the wrong file shows.
	auto a = std::make_shared<RecordingSource>(20'000, std::chrono::milliseconds(0), 1);
	auto b = std::make_shared<RecordingSource>(20'000, std::chrono::milliseconds(0), 2);
	SraPrefetchingSource fb(pool, b);
	uint8_t x;
	fb.ReadAt(0, &x, 1);
	{
		SraPrefetchingSource fa(pool, a);
		fa.ReadAt(10, &x, 1); // b's block 0 is cached: a must still get its own
		CHECK(x == a->Bytes()[10]);
		CHECK(pool->CachedBlocks() > 1);
	}
	const size_t after = pool->CachedBlocks();
	CHECK(after >= 1);
	CHECK(after <= 5); // only b's block and its read-ahead remain
	fb.ReadAt(500, &x, 1);
	CHECK(x == b->Bytes()[500]);
}

namespace {
// A scan of a large run, shaped after DRR658782 (2.1 GB, 20.7 million spots) in blocks: two small
// columns (READ_LEN, READ_START) whose many small blobs share the first few blocks, then three large
// columns (qualities, names, bases) read in step. As read_sra does, units are claimed in order; each
// claim hints its blobs and the next unit's (Prefetch) and reads the unit's small blobs to count its
// rows; each reader then reads its unit's blobs, a few at a time, from every column. A small
// column's block is read again for every unit it holds, so it must stay cached between units while
// the large columns stream past it.
struct ScanCounts {
	int fetches = 0;
	size_t blocks = 0;
	int most_of_one_block = 0;
	size_t most_cached = 0;
};

ScanCounts ScanLargeRunShape(const SraFetchPool::Options &options, size_t readers) {
	const uint64_t block = options.block_size;
	const int units = 40;
	const int steps = 8;            // blobs per unit in each column
	const uint64_t small_blob = 25; // bytes: 40 of a small column's blobs per 1000-byte block
	const uint64_t small_column = uint64_t(units) * steps * small_blob;
	struct Column {
		uint64_t at, per_unit;
	};
	std::vector<Column> large;
	uint64_t end = (2 * small_column + block - 1) / block * block;
	for (uint64_t per_unit : {1500, 2500, 5000}) {
		large.push_back({end, per_unit});
		end += per_unit * units;
	}
	auto backend = std::make_shared<RecordingSource>(end, std::chrono::milliseconds(1));
	SraPrefetchingSource src(backend, options);
	std::mutex claim_lock;
	int next_unit = 0;
	std::atomic<size_t> most_cached {0};
	auto note_cache = [&] {
		size_t now = src.CachedBlocks();
		size_t seen = most_cached.load();
		while (now > seen && !most_cached.compare_exchange_weak(seen, now)) {
		}
	};
	auto hint = [&](int u) {
		if (u < units) {
			src.Prefetch(uint64_t(u) * steps * small_blob, steps * small_blob);
			src.Prefetch(small_column + uint64_t(u) * steps * small_blob, steps * small_blob);
			for (auto &c : large) {
				src.Prefetch(c.at + uint64_t(u) * c.per_unit, c.per_unit);
			}
		}
	};
	auto claim = [&](int &u) {
		std::lock_guard<std::mutex> g(claim_lock);
		if (next_unit >= units) {
			return false;
		}
		u = next_unit++;
		hint(u);
		hint(u + 1);
		std::vector<uint8_t> buf(small_blob);
		for (int s = 0; s < steps; s++) {
			src.ReadAt(uint64_t(u * steps + s) * small_blob, buf.data(), buf.size());
		}
		return true;
	};
	std::vector<std::thread> threads;
	for (size_t t = 0; t < readers; t++) {
		threads.emplace_back([&] {
			std::vector<uint8_t> buf(5000);
			int u;
			while (claim(u)) {
				for (int s = 0; s < steps; s++) {
					src.ReadAt(uint64_t(u * steps + s) * small_blob, buf.data(), small_blob);
					src.ReadAt(small_column + uint64_t(u * steps + s) * small_blob, buf.data(), small_blob);
					for (auto &c : large) {
						uint64_t n = c.per_unit / steps;
						src.ReadAt(c.at + uint64_t(u) * c.per_unit + uint64_t(s) * n, buf.data(), n);
					}
					note_cache();
				}
			}
		});
	}
	for (auto &t : threads) {
		t.join();
	}
	return {backend->TotalFetches(), backend->Offsets().size(), backend->MostFetchesOfOneRange(), most_cached};
}
} // namespace

TEST_CASE("A scan's fetch pool on one or two threads fetches each block of a large run about once", "[sra]") {
	// Qiita reads each run at threads = 2. With the cache sized for two readers, a scan of
	// DRR658782 from S3 fetched a small column's block again for every unit (one 2 MiB block 331
	// times, about 16 times the run's bytes in all), and a read that takes 73 s at threads = 4 had
	// not finished after 45 minutes (docs/internals/sra-reader.md, "Measurements"). A scan's working
	// set does not shrink with its threads: whatever the threads, the small columns' blocks, the
	// large columns' read-ahead and the claimed units' hints must fit.
	for (size_t threads : {1, 2}) {
		INFO("threads = " << threads);
		auto options = SraFetchPool::Options::ForScan(threads, threads, 1000);
		auto counts = ScanLargeRunShape(options, threads);
		CHECK(counts.most_of_one_block <= 2);
		CHECK(counts.fetches <= int(counts.blocks * 6 / 5));
	}
}

TEST_CASE("A scan's fetch pool smaller than the scan's working set still fetches each block about once", "[sra]") {
	// The cache size alone does not keep a scan from re-fetching: a run with more or larger
	// streamed columns than DRR658782's needs more read-ahead, and once read-ahead filled the cache
	// the blocks every unit reads were dropped first. Read-ahead may fill only part of the cache, so
	// a scan through the cache sized before the floor (36 blocks at one thread, 72 at two), which
	// fetched one block 75 times, now fetches each block about once.
	for (size_t threads : {1, 2}) {
		INFO("threads = " << threads);
		auto options = SraFetchPool::Options::ForScan(threads, threads, 1000);
		options.max_cached_blocks = 2 * threads * (options.read_ahead + 2);
		auto counts = ScanLargeRunShape(options, threads);
		CHECK(counts.most_of_one_block <= 2);
		CHECK(counts.fetches <= int(counts.blocks * 6 / 5));
	}
}

TEST_CASE("A scan's fetch pool on four or more threads still fetches each block about once, within its bound",
          "[sra]") {
	// More threads read in more places at once: their cache must still hold what they read, and stay
	// within its bound, which is what keeps a scan of a multi-gigabyte run out of memory.
	for (size_t threads : {4, 8}) {
		INFO("threads = " << threads);
		auto options = SraFetchPool::Options::ForScan(threads, threads, 1000);
		auto counts = ScanLargeRunShape(options, threads);
		CHECK(counts.most_of_one_block <= 2);
		CHECK(counts.fetches <= int(counts.blocks * 6 / 5));
		CHECK(counts.most_cached <= options.max_cached_blocks);
	}
	// At the scan's most threads and 2 MiB blocks, the cache stays at 1 GiB.
	auto most = SraFetchPool::Options::ForScan(32, 16, 2 << 20);
	CHECK(most.max_cached_blocks * most.block_size <= (size_t(1) << 30));
}
