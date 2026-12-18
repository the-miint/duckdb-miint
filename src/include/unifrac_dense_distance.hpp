#pragma once
//
// Pure (DuckDB-free) construction of a dense UniFrac-style distance matrix from
// a condensed COO distance table (the `sample_a, sample_b, distance` shape that
// `unifrac_distances` emits, or any precomputed Bray-Curtis/Jaccard relation).
//
// Kept header-only and dependency-free so the Catch2 unit-test target links it
// without the duckdb library — mirroring unifrac_condensed.hpp. The DuckDB-aware
// reader (ReadDistanceTable, unifrac_function_common.cpp) resolves ids to
// indices, then delegates the fill + validation here.

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "miint_parallel.hpp"

namespace miint::unifrac {

// A single off-diagonal distance, addressed by indices into a caller-owned,
// lexicographically-sorted `ids` vector. `distance` is carried as double (the
// SQL wire type) and narrowed to fp32 on storage to match libssu's matrices.
struct DistanceEntry {
	uint32_t i;
	uint32_t j;
	double distance;
};

// Incremental builder for a dense n×n symmetric row-major fp32 distance matrix
// (zero diagonal). Cells are written as entries arrive, so a streaming reader
// holds nothing per-row: the matrix and a fill flag per pair (FillBytes) are the
// only O(n²) state, and Finish frees the flags.
// `BuildDenseDistanceMatrix` below is a thin wrapper over this for callers that
// already hold every entry in a vector.
//
// `ids` (size == n) is used only for error messages, and is referenced (not
// copied) — it must outlive the builder.
//
// Throws std::invalid_argument from the constructor on:
//   - n < 2                    — no unordered pairs; ordination/PERMANOVA undefined
//   - ids.size() != n          — caller contract violation
//   - n too large for size_t   — n*n would overflow the allocation (32-bit size_t)
// ...from Add() on:
//   - an index >= n            — caller contract violation
//   - a non-finite distance    — NaN/Inf poisons the downstream fp32 routines
//   - distance < 0             — nonsensical distance
//   - a nonzero self-distance  — the diagonal is definitionally zero
// ...from CheckConflicts() (and Finish()) on:
//   - a duplicate unordered pair set to a different value — ambiguous input
//     (compared as floats, see NoteRepeat); names the conflicting pair
//     that comes first in row-major order
// ...and from Finish() on:
//   - an incomplete matrix     — names the first missing (ids[i], ids[j]) in
//                                row-major upper-triangle order
//
// Everything knowable from one entry fails on that entry, so a streaming caller
// can attribute it to the row in hand; such an error therefore comes before any
// conflict, which is only recorded where it is found (Add, Merge) and reported by
// CheckConflicts, once the caller has added every entry, as the lowest
// conflicting pair. A parallel fill finds a pair's repeats in an order that
// depends on timing (see below), and the error must not, so a serial fill reports
// the same pair. Completeness is only knowable once the stream ends.
//
// Several threads may fill one matrix at once through `AddShared`, each with its
// own `Shard`, provided `Add` is not called meanwhile; `Merge` each shard after
// they have all finished. A pair is claimed atomically, so exactly one write
// stores it; a later write of that pair is set aside in its shard and checked
// against the stored value at `Merge`.
//
// Self-pairs (i == j) with distance 0 are ignored: the diagonal is
// definitionally zero and does not count toward completeness.
class DenseDistanceMatrixBuilder {
public:
	DenseDistanceMatrixBuilder(uint32_t n, const std::vector<std::string> &ids) : n_(n), ids_(ids) {
		if (n < 2) {
			throw std::invalid_argument("a distance matrix requires at least 2 distinct samples (got " +
			                            std::to_string(n) + ")");
		}
		if (ids.size() != static_cast<size_t>(n)) {
			throw std::invalid_argument("id vector size (" + std::to_string(ids.size()) + ") does not match n (" +
			                            std::to_string(n) + ")");
		}
		// Guard n*n against wraparound on a 32-bit size_t (wasm32) before it
		// drives the allocation size and every cell index. On 64-bit this never
		// fires (uint32 squared fits in size_t); on 32-bit it turns a would-be
		// silent empty allocation + out-of-bounds write into a clean throw.
		const uint64_t nn64 = static_cast<uint64_t>(n) * static_cast<uint64_t>(n);
		if (nn64 > static_cast<uint64_t>(SIZE_MAX)) {
			throw std::invalid_argument("distance matrix too large: " + std::to_string(n) + " samples");
		}
		const size_t nn = static_cast<size_t>(nn64);
		matrix_.assign(nn, 0.0f);
		// Separate "filled" flags: a genuine off-diagonal distance of 0.0 is
		// indistinguishable from an unwritten cell in `matrix_` alone, so we
		// cannot use a value sentinel for the completeness / conflict checks.
		// One per unordered pair, packed (see Flag). Value-initialized: zero.
		filled_.reset(new std::atomic<uint8_t>[static_cast<size_t>(FillBytes(n))]());
	}

	// ReadDistanceTable's memory reservation counts FillBytes(n) bytes for FillBytes(n) flags.
	static_assert(sizeof(std::atomic<uint8_t>) == 1, "a fill flag must take one byte");
	//! The bytes of fill flags an n-sample builder holds until Finish: one per unordered pair.
	static uint64_t FillBytes(uint32_t n) {
		return static_cast<uint64_t>(n) * (n - 1) / 2;
	}

	//! One thread's part of a shared fill: see the class comment.
	struct Shard {
		uint64_t pairs = 0;
		//! (upper-triangle cell, value) of each write whose pair was already claimed
		std::vector<std::pair<size_t, float>> repeats;
	};

	void Add(uint32_t i, uint32_t j, double distance) {
		if (!Validate(i, j, distance)) {
			return;
		}
		const size_t cell = Cell(i, j);
		const float v = static_cast<float>(distance);
		auto &flag = filled_[Flag(i, j)];
		if (flag.load(std::memory_order_relaxed)) {
			NoteRepeat(cell, v);
			return;
		}
		flag.store(1, std::memory_order_relaxed);
		matrix_[cell] = v;
		++pairs_filled_;
	}

	//! `Add` for a shared fill: safe alongside other threads' AddShared calls.
	void AddShared(uint32_t i, uint32_t j, double distance, Shard &shard) {
		if (!Validate(i, j, distance)) {
			return;
		}
		const size_t cell = Cell(i, j);
		const float v = static_cast<float>(distance);
		if (filled_[Flag(i, j)].exchange(1, std::memory_order_relaxed)) {
			shard.repeats.emplace_back(cell, v);
			return;
		}
		matrix_[cell] = v;
		++shard.pairs;
	}

	//! Account for every shard once every AddShared has returned, and empty them.
	//! Conflicts are recorded, as Add records them, for CheckConflicts: which
	//! write of a pair claims it, and so which shard holds the repeat, depends on
	//! timing.
	void Merge(std::vector<Shard> &shards) {
		for (auto &shard : shards) {
			pairs_filled_ += shard.pairs;
			for (const auto &repeat : shard.repeats) {
				NoteRepeat(repeat.first, repeat.second);
			}
			shard = Shard();
		}
	}

	//! Throw if a pair was given two values, naming the lowest such pair in
	//! row-major order.
	void CheckConflicts() const {
		if (first_conflict_ != SIZE_MAX) {
			throw Conflict(first_conflict_);
		}
	}

	// Validates completeness and hands over the matrix. The fill flags are
	// released here, so the caller is left holding only the matrix itself.
	//! Mirrors the upper triangle into the lower on `pool`'s threads (null: this one).
	std::vector<float> Finish(miint::WorkerPool *pool = nullptr) {
		CheckConflicts();
		const uint64_t expected = static_cast<uint64_t>(n_) * static_cast<uint64_t>(n_ - 1) / 2;
		if (pairs_filled_ < expected) {
			for (uint32_t i = 0; i + 1 < n_; ++i) {
				for (uint32_t j = i + 1; j < n_; ++j) {
					if (!filled_[Flag(i, j)].load(std::memory_order_relaxed)) {
						throw std::invalid_argument("incomplete distance matrix: no distance provided for pair ('" +
						                            ids_[i] + "', '" + ids_[j] + "')");
					}
				}
			}
		}
		filled_.reset();
		// Pairs are written to their upper-triangle cell alone while streaming, so
		// threads filling neighbouring rows do not share the lower triangle's cache
		// lines. A task per band of kTile rows copies the band's upper cells into
		// the lower triangle's columns, a tile at a time so both sides stay in cache.
		const uint32_t bands = (n_ + kTile - 1) / kTile;
		const auto mirror = [this](int band) {
			const uint32_t i0 = static_cast<uint32_t>(band) * kTile;
			const uint32_t i1 = std::min(n_, i0 + kTile);
			float *m = matrix_.data();
			for (uint32_t j0 = i0; j0 < n_; j0 += kTile) {
				const uint32_t j1 = std::min(n_, j0 + kTile);
				for (uint32_t i = i0; i < i1; ++i) {
					for (uint32_t j = std::max(j0, i + 1); j < j1; ++j) {
						m[static_cast<size_t>(j) * n_ + i] = m[static_cast<size_t>(i) * n_ + j];
					}
				}
			}
		};
		if (pool == nullptr || pool->Threads() == 1) {
			for (uint32_t band = 0; band < bands; ++band) {
				mirror(static_cast<int>(band));
			}
		} else {
			pool->Dispatch(static_cast<int>(bands), mirror);
		}
		return std::move(matrix_);
	}

private:
	// Throws on an entry that is wrong on its own; false for a (zero) self-distance.
	bool Validate(uint32_t i, uint32_t j, double distance) const {
		if (i >= n_ || j >= n_) {
			throw std::invalid_argument("distance entry index out of range for n=" + std::to_string(n_));
		}
		if (!std::isfinite(distance)) {
			throw std::invalid_argument("non-finite distance between '" + ids_[i] + "' and '" + ids_[j] + "'");
		}
		if (distance < 0.0) {
			throw std::invalid_argument("negative distance " + std::to_string(distance) + " between '" + ids_[i] +
			                            "' and '" + ids_[j] + "'");
		}
		if (i == j) {
			// The diagonal is definitionally zero; a nonzero self-distance is a
			// contradiction (e.g. a botched join counting a sample against
			// itself) and must be surfaced, not silently dropped.
			if (distance != 0.0) {
				throw std::invalid_argument("nonzero self-distance " + std::to_string(distance) + " for sample '" +
				                            ids_[i] + "'");
			}
			return false;
		}
		return true;
	}

	// The pair's upper-triangle cell, where it is written until Finish mirrors it.
	size_t Cell(uint32_t i, uint32_t j) const {
		return i < j ? static_cast<size_t>(i) * n_ + j : static_cast<size_t>(j) * n_ + i;
	}

	// The pair's fill flag: the upper triangle's off-diagonal cells packed row by
	// row, so in row-major order as Cell is. Row lo starts after the n-1, n-2, ...,
	// n-lo flags of the rows above it, lo*n - lo*(lo+1)/2 in all.
	size_t Flag(uint32_t i, uint32_t j) const {
		const size_t lo = std::min(i, j), hi = std::max(i, j);
		return lo * n_ - lo * (lo + 1) / 2 + (hi - lo - 1);
	}

	// Checks a repeat of a stored pair, recording the pair if it conflicts: a repeat
	// must carry the stored value, compared as a float. Two distances a float rounds
	// together are one distance in the matrix, which cannot hold them apart.
	void NoteRepeat(size_t cell, float v) {
		if (matrix_[cell] != v) {
			first_conflict_ = std::min(first_conflict_, cell);
		}
	}

	// Names the pair in index order, whichever order its rows gave it.
	std::invalid_argument Conflict(size_t cell) const {
		return std::invalid_argument("conflicting distances for pair ('" + ids_[cell / n_] + "', '" + ids_[cell % n_] +
		                             "')");
	}
	static constexpr uint32_t kTile = 64;

	uint32_t n_;
	const std::vector<std::string> &ids_;
	std::vector<float> matrix_;
	std::unique_ptr<std::atomic<uint8_t>[]> filled_;
	uint64_t pairs_filled_ = 0;
	size_t first_conflict_ = SIZE_MAX; // the lowest conflicting pair's cell, SIZE_MAX for none
};

// Build a dense n×n symmetric row-major fp32 distance matrix (zero diagonal)
// from resolved off-diagonal entries. Every unordered pair must be provided
// exactly once; identical duplicates (including the reversed (b,a) orientation)
// are tolerated as no-ops. `ids` (size == n) is used only for error messages.
//
// A wrapper over DenseDistanceMatrixBuilder — see it for the full error
// contract. Prefer the builder when entries can be streamed: this form requires
// the caller to hold all of them, which is O(n²) heap on top of the matrix.
inline std::vector<float> BuildDenseDistanceMatrix(const std::vector<DistanceEntry> &entries, uint32_t n,
                                                   const std::vector<std::string> &ids) {
	DenseDistanceMatrixBuilder builder(n, ids);
	for (const auto &e : entries) {
		builder.Add(e.i, e.j, e.distance);
	}
	return builder.Finish();
}

} // namespace miint::unifrac
