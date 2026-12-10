#pragma once

#include "SpectrumBatch.hpp"
#include "duckdb/common/file_system.hpp"
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace miint {

// SOA batch for chromatogram data
struct MzMLChromatogramBatch {
	std::vector<int32_t> chromatogram_index;
	std::vector<std::string> chromatogram_id;
	std::vector<std::string> chromatogram_type; // "TIC" / "SIC" / "SRM" / "BPC" / ""
	std::vector<double> precursor_mz;
	std::vector<bool> precursor_mz_valid;
	std::vector<double> product_mz;
	std::vector<bool> product_mz_valid;
	std::vector<std::vector<double>> time_array;
	std::vector<std::vector<double>> intensity_array;

	[[nodiscard]] size_t size() const {
		return chromatogram_index.size();
	}
	[[nodiscard]] bool empty() const {
		return chromatogram_index.empty();
	}
};

class MzMLReader {
public:
	explicit MzMLReader(const std::string &path);
	MzMLReader(duckdb::FileSystem &fs, const std::string &path);
	~MzMLReader();

	// Non-copyable, moveable
	MzMLReader(const MzMLReader &) = delete;
	MzMLReader &operator=(const MzMLReader &) = delete;
	MzMLReader(MzMLReader &&) noexcept;
	MzMLReader &operator=(MzMLReader &&) noexcept;

	// Read up to n spectra. Returns batch with 0..n spectra (0 = end of spectra). The batch stops before the spectrum
	// whose arrays would take it past max_bytes (ArrayBytes), unless that spectrum is its first; the next call returns
	// that one first. The parse ahead stops there too, at the end of the parse step (XML_PARSE_STEP_BYTES) in which
	// the batch became complete, so beyond the batch only what that step decodes to is held. The default reads by
	// count alone.
	[[nodiscard]] MzMLSpectrumBatch read_spectra(size_t n, uint64_t max_bytes = UINT64_MAX);

	// Read up to n chromatograms, capped by max_bytes as read_spectra is. Returns batch with 0..n chromatograms (0 =
	// end). The first call skips the spectra not yet read, so read_spectra returns none after it.
	[[nodiscard]] MzMLChromatogramBatch read_chromatograms(size_t n, uint64_t max_bytes = UINT64_MAX);

	[[nodiscard]] bool has_spectra() const;
	[[nodiscard]] bool has_chromatograms() const;

private:
	struct Impl;
	std::unique_ptr<Impl> impl_;
};

} // namespace miint
