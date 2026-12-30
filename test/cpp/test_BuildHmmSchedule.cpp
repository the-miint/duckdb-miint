// Which alignment build_hmm's threads build next (build_hmm_schedule.hpp), driven without HMMER, threads or a query.
//
// One thread, the scan's, reads the alignments and schedules their builds, a bounded number at a time, and builds one
// itself when that many are waiting. Until it is back, nothing more is scheduled. If it took a large model, the other
// threads would build all that was waiting and then stand idle, while the rows still came out right: with Pfam's seed
// alignments, whose lengths range from about 20 columns to 3,500, build_hmm on 8 threads took 9% longer than hmmbuild
// that way. So the scan takes the model that is quickest to build, and no result shows it when it doesn't.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cstdint>
#include <string>
#include <vector>

#include "build_hmm_schedule.hpp"

using miint::hmmer::Alignment;
using miint::hmmer::AlignmentQueue;
using miint::hmmer::BuildCost;

namespace {

Alignment Make(size_t sequences, size_t columns) {
	Alignment alignment;
	alignment.name = std::to_string(sequences) + "x" + std::to_string(columns);
	alignment.sequences.assign(sequences, {"s", std::string(columns, 'A')});
	return alignment;
}

} // namespace

TEST_CASE("build_hmm schedule - while the scan builds, every other thread has a build at least as long",
          "[hmmer][build_hmm]") {
	const size_t threads = 8;
	// Two models a thread are scheduled; each other thread is building one, and the rest wait, a large one first.
	AlignmentQueue queue;
	std::vector<size_t> columns {3083, 137, 351, 60, 893, 137, 95, 210, 1526};
	REQUIRE(columns.size() == 2 * threads - (threads - 1));
	for (size_t i = 0; i < columns.size(); i++) {
		queue.Push(i, Make(20, columns[i]));
	}

	const auto scans = queue.TakeCheapest();
	REQUIRE(scans);
	const uint64_t scan_cost = BuildCost(scans->alignment);
	size_t left = 0;
	while (const auto entry = queue.TakeOldest()) {
		CHECK(BuildCost(entry->alignment) >= scan_cost);
		left++;
	}
	CHECK(left >= threads - 1);
	CHECK(scans->index == 3);
}

TEST_CASE("build_hmm schedule - a build's cost follows its columns, and its sequences once there are thousands",
          "[hmmer][build_hmm]") {
	// Measured with hmmbuild: a model's time follows its columns, whatever its few or hundreds of sequences.
	CHECK(BuildCost(Make(3, 1947)) > BuildCost(Make(300, 1000)));
	CHECK(BuildCost(Make(300, 200)) > BuildCost(Make(3, 137)));
	// Reading a deep alignment's sequences takes longer than the rest of its build.
	CHECK(BuildCost(Make(20000, 117)) > BuildCost(Make(20, 351)));
	CHECK(BuildCost(Make(20, 118)) > BuildCost(Make(20, 117)));
}

TEST_CASE("build_hmm schedule - the other threads build in the order read, and equals go in that order too",
          "[hmmer][build_hmm]") {
	AlignmentQueue queue;
	CHECK_FALSE(queue.TakeOldest());
	CHECK_FALSE(queue.TakeCheapest());
	queue.Push(0, Make(5, 300));
	queue.Push(1, Make(5, 100));
	queue.Push(2, Make(5, 200));
	queue.Push(3, Make(5, 100));

	// The entry taken is the one with its own alignment, and it is taken once.
	auto entry = queue.TakeCheapest();
	REQUIRE(entry);
	CHECK(entry->index == 1);
	CHECK(entry->alignment.name == "5x100");
	std::vector<size_t> order;
	while (const auto next = queue.TakeOldest()) {
		order.push_back(next->index);
	}
	CHECK(order == std::vector<size_t> {0, 2, 3});
}
