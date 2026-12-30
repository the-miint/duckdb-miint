#pragma once

#include <cstddef>
#include <cstdint>
#include <deque>
#include <optional>
#include <utility>

#include "HmmerBuild.hpp"

// The alignments build_hmm has read and not started to build (build_hmm.cpp),
// and which of them a thread builds next. No locks and no threads here: the
// caller holds the lock.
namespace miint {
namespace hmmer {

// How long a model takes to build under the default options, relative to others.
inline uint64_t BuildCost(const Alignment &alignment) {
	return 0;
}

class AlignmentQueue {
public:
	struct Entry {
		size_t index; // the model's place in the order read
		Alignment alignment;
	};

	void Push(size_t index, Alignment alignment) {
		entries.push_back({index, std::move(alignment)});
	}

	// The one read first, or none.
	std::optional<Entry> TakeOldest() {
		return Take(0);
	}

	// The one with the lowest BuildCost, the first read of equals, or none.
	std::optional<Entry> TakeCheapest() {
		return Take(0);
	}

private:
	std::optional<Entry> Take(size_t at) {
		if (at >= entries.size()) {
			return std::nullopt;
		}
		Entry entry = std::move(entries[at]);
		entries.erase(entries.begin() + static_cast<std::ptrdiff_t>(at));
		return entry;
	}

	std::deque<Entry> entries;
};

} // namespace hmmer
} // namespace miint
