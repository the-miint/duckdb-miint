#pragma once

#include "SpectrumBatch.hpp"
#include "duckdb/common/file_system.hpp"
#include <cstdint>
#include <memory>
#include <string>

namespace miint {

class MzXMLReader {
public:
	explicit MzXMLReader(const std::string &path);
	MzXMLReader(duckdb::FileSystem &fs, const std::string &path);
	~MzXMLReader();

	// Non-copyable, moveable
	MzXMLReader(const MzXMLReader &) = delete;
	MzXMLReader &operator=(const MzXMLReader &) = delete;
	MzXMLReader(MzXMLReader &&) noexcept;
	MzXMLReader &operator=(MzXMLReader &&) noexcept;

	// Read up to n spectra. Returns batch with 0..n spectra (0 = end of file). The batch stops before the scan whose
	// arrays would take it past max_bytes (ArrayBytes), unless that scan is its first; the next call returns that one
	// first. The parse ahead stops there too, at the end of the parse step (XML_PARSE_STEP_BYTES) in which the batch
	// became complete. The scans nested in an open MS1 scan are returned only once it has closed, with its
	// spectrum_index, so they do not count toward a batch until then: the parse continues past them, holding them
	// whatever max_bytes, and a batch may end before them. The default max_bytes reads by count alone.
	[[nodiscard]] MzMLSpectrumBatch read_spectra(size_t n, uint64_t max_bytes = UINT64_MAX);

private:
	struct Impl;
	std::unique_ptr<Impl> impl_;
};

} // namespace miint
