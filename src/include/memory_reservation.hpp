#pragma once

#include "duckdb/main/client_context.hpp"
#include "duckdb/storage/buffer_manager.hpp"

namespace duckdb {

// Memory held outside DuckDB's buffer pool (extension heap) but counted against
// its memory_limit for as long as this lives. Taking it asks the buffer manager
// to make room first, evicting what it can (an in-memory table's pages go to
// temp_directory), and throws OutOfMemoryException if even that is not enough.
// For memory whose owner cannot take a buffer from DuckDB, as the distance matrix,
// a std::vector the DuckDB-free core builds and hands on. Move-only; released on
// destruction.
class MemoryReservation {
public:
	MemoryReservation() = default;
	MemoryReservation(ClientContext &context, idx_t bytes_p) {
		auto &manager = BufferManager::GetBufferManager(context);
		manager.ReserveMemory(bytes_p); // throws OutOfMemoryException if it cannot make room
		buffer_manager = &manager;
		bytes = bytes_p;
	}
	~MemoryReservation() {
		Release();
	}
	MemoryReservation(MemoryReservation &&other) noexcept : buffer_manager(other.buffer_manager), bytes(other.bytes) {
		other.buffer_manager = nullptr;
		other.bytes = 0;
	}
	MemoryReservation &operator=(MemoryReservation &&other) noexcept {
		if (this != &other) {
			Release();
			buffer_manager = other.buffer_manager;
			bytes = other.bytes;
			other.buffer_manager = nullptr;
			other.bytes = 0;
		}
		return *this;
	}
	MemoryReservation(const MemoryReservation &) = delete;
	MemoryReservation &operator=(const MemoryReservation &) = delete;

	//! Releases all but `bytes_p` of the reservation, once the memory past it is freed; a no-op when it holds
	//! no more than that.
	void ShrinkTo(idx_t bytes_p) {
		if (buffer_manager && bytes_p < bytes) {
			buffer_manager->FreeReservedMemory(bytes - bytes_p);
			bytes = bytes_p;
		}
	}

private:
	void Release() noexcept {
		if (buffer_manager && bytes) {
			buffer_manager->FreeReservedMemory(bytes);
		}
		buffer_manager = nullptr;
		bytes = 0;
	}
	BufferManager *buffer_manager = nullptr;
	idx_t bytes = 0;
};

} // namespace duckdb
