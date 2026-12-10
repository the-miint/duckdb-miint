#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace miint {

// SOA batch for spectrum data — all vectors are parallel (same index = same spectrum).
// Shared output type for MzMLReader and MzXMLReader.
struct SpectrumBatch {
	std::vector<int32_t> spectrum_index;
	std::vector<std::string> spectrum_id;
	std::vector<int32_t> scan_number;
	std::vector<bool> scan_number_valid;
	std::vector<int32_t> ms_level;
	std::vector<double> retention_time;
	std::vector<bool> retention_time_valid;
	std::vector<std::string> spectrum_type; // "centroid" / "profile" / ""
	std::vector<std::string> polarity;      // "positive" / "negative" / ""
	std::vector<double> base_peak_mz;
	std::vector<bool> base_peak_mz_valid;
	std::vector<double> base_peak_intensity;
	std::vector<bool> base_peak_intensity_valid;
	std::vector<double> total_ion_current;
	std::vector<bool> total_ion_current_valid;
	std::vector<double> lowest_mz;
	std::vector<bool> lowest_mz_valid;
	std::vector<double> highest_mz;
	std::vector<bool> highest_mz_valid;
	std::vector<int32_t> default_array_length;
	std::vector<double> precursor_mz;
	std::vector<bool> precursor_mz_valid;
	std::vector<int32_t> precursor_charge;
	std::vector<bool> precursor_charge_valid;
	std::vector<double> precursor_intensity;
	std::vector<bool> precursor_intensity_valid;
	std::vector<double> isolation_window_target;
	std::vector<bool> isolation_window_target_valid;
	std::vector<double> isolation_window_lower;
	std::vector<bool> isolation_window_lower_valid;
	std::vector<double> isolation_window_upper;
	std::vector<bool> isolation_window_upper_valid;
	std::vector<std::string> activation_method; // "CID" / "HCD" / "ETD" / ""
	std::vector<double> collision_energy;
	std::vector<bool> collision_energy_valid;
	std::vector<std::vector<double>> mz_array;
	std::vector<std::vector<double>> intensity_array;
	std::vector<std::string> filter_string;
	std::vector<double> scan_window_lower;
	std::vector<bool> scan_window_lower_valid;
	std::vector<double> scan_window_upper;
	std::vector<bool> scan_window_upper_valid;
	std::vector<int32_t> ms1_scan_index;
	std::vector<bool> ms1_scan_index_valid;

	[[nodiscard]] size_t size() const {
		return spectrum_index.size();
	}
	[[nodiscard]] bool empty() const {
		return spectrum_index.empty();
	}
};

// Backward compatibility
using MzMLSpectrumBatch = SpectrumBatch;

// The input the mzML and mzXML readers hand expat at a time. A read checks whether its batch is complete after each
// step, so its parse ahead stops at the end of the step in which the batch became complete.
constexpr size_t XML_PARSE_STEP_BYTES = 64 * 1024;

// The bytes a spectrum's or chromatogram's two arrays hold as DOUBLE: 16 a peak (m/z, intensity) or point (time,
// intensity). A batch's byte cap counts these.
inline uint64_t ArrayBytes(const std::vector<double> &a, const std::vector<double> &b) {
	return sizeof(double) * (a.size() + b.size());
}

// How many of the first `available` records of `queue` the next batch takes: up to `n`, stopping before the record
// whose arrays (`record_bytes`) would take the batch past `max_bytes`, which only a batch's first record may pass.
// `complete` is set when no record parsed later could join the batch: it holds `n` records, it stopped before one, or
// its first passes the cap. Until then, a reader parses on if its file has more. `available` must not exceed
// queue.size().
template <class Queue, class RecordBytes>
size_t RecordsForBatch(const Queue &queue, size_t available, size_t n, uint64_t max_bytes, RecordBytes record_bytes,
                       bool &complete) {
	size_t count = 0;
	uint64_t bytes = 0;
	while (count < available && count < n) {
		uint64_t next = record_bytes(queue[count]);
		if (count > 0 && bytes + next > max_bytes) {
			complete = true;
			return count;
		}
		bytes += next;
		count++;
	}
	complete = count == n || bytes > max_bytes;
	return count;
}

} // namespace miint
