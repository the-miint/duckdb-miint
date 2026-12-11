#include <MzXMLReader.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "temp_file_test_helpers.hpp"
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

using miint::MzXMLReader;

// ===== Constructor errors (Cycle 2.1) =====

TEST_CASE("MzXMLReader: nonexistent file throws", "[mzxml]") {
	CHECK_THROWS_WITH(MzXMLReader("nonexistent.mzXML"), Catch::Matchers::ContainsSubstring("cannot open"));
}

TEST_CASE("MzXMLReader: non-XML file triggers parse error on read", "[mzxml]") {
	MzXMLReader reader("data/fastq/small_a.fq");
	CHECK_THROWS_WITH(reader.read_spectra(1), Catch::Matchers::ContainsSubstring("parse error"));
}

// ===== Empty mzXML (Cycle 2.2) =====

TEST_CASE("MzXMLReader: empty file returns empty batch", "[mzxml]") {
	MzXMLReader reader("data/mzxml/empty.mzXML");
	auto batch = reader.read_spectra(10);
	CHECK(batch.empty());
}

// ===== MS1 scan attributes (Cycle 2.3) =====

TEST_CASE("MzXMLReader: MS1 metadata from basic_3spectra", "[mzxml]") {
	MzXMLReader reader("data/mzxml/basic_3spectra.mzXML");
	auto batch = reader.read_spectra(1);
	REQUIRE(batch.size() == 1);

	CHECK(batch.spectrum_index[0] == 0);
	CHECK(batch.spectrum_id[0] == "scan=1");
	CHECK(batch.scan_number[0] == 1);
	CHECK(batch.scan_number_valid[0]);
	CHECK(batch.ms_level[0] == 1);
	CHECK(batch.spectrum_type[0] == "centroid");
	CHECK(batch.polarity[0] == "positive");
	CHECK(batch.base_peak_mz[0] == 200.0);
	CHECK(batch.base_peak_intensity[0] == 5000.0);
	CHECK(batch.total_ion_current[0] == 8000.0);
	CHECK(batch.lowest_mz[0] == 100.0);
	CHECK(batch.highest_mz[0] == 300.0);
	CHECK(batch.default_array_length[0] == 3);
}

// ===== Retention time (Cycle 2.4) =====

TEST_CASE("MzXMLReader: retention time parsing", "[mzxml]") {
	SECTION("PT90S = 1.5 min") {
		MzXMLReader reader("data/mzxml/basic_3spectra.mzXML");
		auto batch = reader.read_spectra(1);
		REQUIRE(batch.size() == 1);
		CHECK(batch.retention_time_valid[0]);
		CHECK_THAT(batch.retention_time[0], Catch::Matchers::WithinRel(1.5, 1e-9));
	}

	SECTION("PT108S = 1.8 min") {
		MzXMLReader reader("data/mzxml/basic_3spectra.mzXML");
		auto batch = reader.read_spectra(3);
		REQUIRE(batch.size() == 3);
		CHECK(batch.retention_time_valid[2]);
		CHECK_THAT(batch.retention_time[2], Catch::Matchers::WithinRel(1.8, 1e-9));
	}

	SECTION("PT1M30S = 1.5 min") {
		MzXMLReader reader("data/mzxml/combined_rt.mzXML");
		auto batch = reader.read_spectra(1);
		REQUIRE(batch.size() == 1);
		CHECK(batch.retention_time_valid[0]);
		CHECK_THAT(batch.retention_time[0], Catch::Matchers::WithinRel(1.5, 1e-9));
	}

	SECTION("PT1H30M = 90 min") {
		MzXMLReader reader("data/mzxml/hours_rt.mzXML");
		auto batch = reader.read_spectra(1);
		REQUIRE(batch.size() == 1);
		CHECK(batch.retention_time_valid[0]);
		CHECK_THAT(batch.retention_time[0], Catch::Matchers::WithinRel(90.0, 1e-9));
	}
}

// ===== Binary peak data (Cycle 2.5) =====

TEST_CASE("MzXMLReader: binary peak arrays", "[mzxml]") {
	MzXMLReader reader("data/mzxml/basic_3spectra.mzXML");
	auto batch = reader.read_spectra(1);
	REQUIRE(batch.size() == 1);

	REQUIRE(batch.mz_array[0].size() == 3);
	CHECK(batch.mz_array[0][0] == 100.0);
	CHECK(batch.mz_array[0][1] == 200.0);
	CHECK(batch.mz_array[0][2] == 300.0);

	REQUIRE(batch.intensity_array[0].size() == 3);
	CHECK(batch.intensity_array[0][0] == 1000.0);
	CHECK(batch.intensity_array[0][1] == 5000.0);
	CHECK(batch.intensity_array[0][2] == 2000.0);
}

// ===== MS2 precursor info + isolation window (Cycle 2.6) =====

TEST_CASE("MzXMLReader: MS2 precursor info", "[mzxml]") {
	MzXMLReader reader("data/mzxml/basic_3spectra.mzXML");
	auto batch = reader.read_spectra(3);
	REQUIRE(batch.size() == 3);

	// Spectrum 1 (index 1): MS2, CID, precursor=200.0
	CHECK(batch.ms_level[1] == 2);
	CHECK(batch.precursor_mz_valid[1]);
	CHECK(batch.precursor_mz[1] == 200.0);
	CHECK(batch.precursor_charge_valid[1]);
	CHECK(batch.precursor_charge[1] == 2);
	CHECK(batch.precursor_intensity_valid[1]);
	CHECK(batch.precursor_intensity[1] == 5000.0);
	CHECK(batch.activation_method[1] == "CID");

	// Isolation window: target=200.0, lower=upper=1.5 (from windowWideness=3.0)
	CHECK(batch.isolation_window_target_valid[1]);
	CHECK(batch.isolation_window_target[1] == 200.0);
	CHECK(batch.isolation_window_lower_valid[1]);
	CHECK(batch.isolation_window_lower[1] == 1.5);
	CHECK(batch.isolation_window_upper_valid[1]);
	CHECK(batch.isolation_window_upper[1] == 1.5);
}

// ===== Filter string and scan window (Cycle 2.7) =====

TEST_CASE("MzXMLReader: filter string and scan window", "[mzxml]") {
	MzXMLReader reader("data/mzxml/basic_3spectra.mzXML");
	auto batch = reader.read_spectra(1);
	REQUIRE(batch.size() == 1);

	CHECK(batch.filter_string[0] == "FTMS + p NSI Full ms [100.00-500.00]");
	CHECK(batch.scan_window_lower_valid[0]);
	CHECK(batch.scan_window_lower[0] == 100.0);
	CHECK(batch.scan_window_upper_valid[0]);
	CHECK(batch.scan_window_upper[0] == 500.0);
}

// ===== ms1_scan_index flat layout (Cycle 2.8) =====

TEST_CASE("MzXMLReader: ms1_scan_index flat layout", "[mzxml]") {
	MzXMLReader reader("data/mzxml/basic_3spectra.mzXML");
	auto batch = reader.read_spectra(3);
	REQUIRE(batch.size() == 3);

	// MS1 at index 0: NULL ms1_scan_index
	CHECK_FALSE(batch.ms1_scan_index_valid[0]);

	// MS2 at index 1: ms1_scan_index = 0
	CHECK(batch.ms1_scan_index_valid[1]);
	CHECK(batch.ms1_scan_index[1] == 0);

	// MS2 at index 2: ms1_scan_index = 0
	CHECK(batch.ms1_scan_index_valid[2]);
	CHECK(batch.ms1_scan_index[2] == 0);
}

// ===== ms1_scan_index nested layout (Cycle 2.9) =====

TEST_CASE("MzXMLReader: ms1_scan_index nested scans", "[mzxml]") {
	MzXMLReader reader("data/mzxml/nested_scans.mzXML");
	auto batch = reader.read_spectra(10);
	REQUIRE(batch.size() == 3);

	// Emission order: child MS2s complete before parent MS1
	// scan 2 (MS2) -> spectrum_index 0
	// scan 3 (MS2) -> spectrum_index 1
	// scan 1 (MS1) -> spectrum_index 2

	CHECK(batch.spectrum_id[0] == "scan=2");
	CHECK(batch.ms_level[0] == 2);
	CHECK(batch.spectrum_index[0] == 0);

	CHECK(batch.spectrum_id[1] == "scan=3");
	CHECK(batch.ms_level[1] == 2);
	CHECK(batch.spectrum_index[1] == 1);

	CHECK(batch.spectrum_id[2] == "scan=1");
	CHECK(batch.ms_level[2] == 1);
	CHECK(batch.spectrum_index[2] == 2);

	// Both MS2s should have ms1_scan_index = 2 (parent MS1)
	CHECK(batch.ms1_scan_index_valid[0]);
	CHECK(batch.ms1_scan_index[0] == 2);
	CHECK(batch.ms1_scan_index_valid[1]);
	CHECK(batch.ms1_scan_index[1] == 2);

	// MS1 has no ms1_scan_index
	CHECK_FALSE(batch.ms1_scan_index_valid[2]);
}

// ===== ms1_scan_index of nested scans across read_spectra calls =====

// A nested MS2 scan learns its MS1 scan's spectrum_index only when that scan closes, after its own. The reader parses
// a step (XML_PARSE_STEP_BYTES) at a time, so a read_spectra call can return while an MS1 scan is still open: the
// reader must not hand out that scan's nested scans before it closes, and handing out the scans finished before it must
// not lose track of where its nested scans are. The file holds 1,200 MS1 scans with none nested (about 300 KB), then
// two groups, each an MS1 scan holding 600 MS2 scans (about 200 KB, so every step's end inside one falls inside an open
// MS1 scan, wherever exactly it falls). Read 7 at a time, calls end inside open MS1 scans and hand out earlier scans
// while one is open; read 1,000 at a time, the first call ends before the groups, so the first group's MS1 scan opens
// after more scans were handed out than are still queued.
TEST_CASE("MzXMLReader: nested scans get their MS1 scan's index across read_spectra calls", "[mzxml]") {
	const int plain = 1200;
	const int groups = 2;
	const int children = 600;
	const std::string ms1_peaks = "QFkAAAAAAABAj0AAAAAAAEBpAAAAAAAAQLOIAAAAAABAcsAAAAAAAECfQAAAAAAA";
	const std::string ms2_peaks = "QGhgAAAAAABAf0AAAAAAAEBpAAAAAAAAQKdwAAAAAABAaaAAAAAAAECJAAAAAAAA";
	auto peaks = [](const std::string &b64) {
		return "    <peaks precision=\"64\" byteOrder=\"network\" contentType=\"m/z-int\" "
		       "compressionType=\"none\">" +
		       b64 + "</peaks>\n";
	};
	std::string xml = "<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>\n"
	                  "<mzXML xmlns=\"http://sashimi.sourceforge.net/schema_revision/mzXML_3.2\">\n <msRun>\n";
	int num = 1;
	for (int p = 0; p < plain; p++) {
		xml +=
		    "  <scan num=\"" + std::to_string(num++) + "\" msLevel=\"1\" peaksCount=\"3\" retentionTime=\"PT90S\">\n";
		xml += peaks(ms1_peaks);
		xml += "  </scan>\n";
	}
	const size_t plain_bytes = xml.size();
	for (int g = 0; g < groups; g++) {
		xml +=
		    "  <scan num=\"" + std::to_string(num++) + "\" msLevel=\"1\" peaksCount=\"3\" retentionTime=\"PT90S\">\n";
		xml += peaks(ms1_peaks);
		for (int c = 0; c < children; c++) {
			xml += "   <scan num=\"" + std::to_string(num++) +
			       "\" msLevel=\"2\" peaksCount=\"3\" retentionTime=\"PT95S\">\n";
			xml += "    <precursorMz precursorIntensity=\"5000.0\" precursorCharge=\"2\">200.0</precursorMz>\n";
			xml += peaks(ms2_peaks);
			xml += "   </scan>\n";
		}
		xml += "  </scan>\n";
	}
	xml += " </msRun>\n</mzXML>\n";
	// The plain scans, and each group, span more than two parse steps.
	REQUIRE(plain_bytes > 2 * miint::XML_PARSE_STEP_BYTES);
	REQUIRE((xml.size() - plain_bytes) / groups > 2 * miint::XML_PARSE_STEP_BYTES);

	const miint_test::TempFile file(xml, "miint_mzxml_nested_groups", ".mzXML");

	for (size_t n : {size_t(7), size_t(1000)}) {
		INFO("read " << n << " at a time");
		std::vector<int32_t> index, level, ms1;
		std::vector<bool> ms1_valid;
		MzXMLReader reader(file.path);
		while (true) {
			auto batch = reader.read_spectra(n);
			if (batch.empty()) {
				break;
			}
			REQUIRE(batch.size() <= n);
			for (size_t i = 0; i < batch.size(); i++) {
				index.push_back(batch.spectrum_index[i]);
				level.push_back(batch.ms_level[i]);
				ms1.push_back(batch.ms1_scan_index[i]);
				ms1_valid.push_back(batch.ms1_scan_index_valid[i]);
			}
		}

		// The plain scans, then each group's nested scans, in order, then its MS1 scan, whose spectrum_index they all
		// carry.
		const int group_size = children + 1;
		const int total = plain + groups * group_size;
		REQUIRE(index.size() == static_cast<size_t>(total));
		int wrong_order = 0;
		int wrong_ms1 = 0;
		int first_wrong_ms1 = -1;
		for (int i = 0; i < total; i++) {
			int in_groups = i - plain;
			bool is_ms1 = in_groups < 0 || in_groups % group_size == children;
			if (index[i] != i || level[i] != (is_ms1 ? 1 : 2)) {
				wrong_order++;
			}
			if (is_ms1 ? ms1_valid[i]
			           : !ms1_valid[i] || ms1[i] != plain + in_groups / group_size * group_size + children) {
				wrong_ms1++;
				if (first_wrong_ms1 < 0) {
					first_wrong_ms1 = i;
				}
			}
		}
		REQUIRE(wrong_order == 0);
		INFO("first spectrum with a wrong ms1_scan_index: " << first_wrong_ms1);
		REQUIRE(wrong_ms1 == 0);
	}
}

// ===== ms1_scan_index via precursorScanNum (Cycle 2.10) =====

TEST_CASE("MzXMLReader: ms1_scan_index via precursorScanNum", "[mzxml]") {
	MzXMLReader reader("data/mzxml/precursorscannum.mzXML");
	auto batch = reader.read_spectra(10);
	REQUIRE(batch.size() == 2);

	// Flat: MS1 (scan 1, index 0), MS2 (scan 2, index 1, precursorScanNum=1)
	CHECK(batch.ms_level[0] == 1);
	CHECK_FALSE(batch.ms1_scan_index_valid[0]);

	CHECK(batch.ms_level[1] == 2);
	CHECK(batch.ms1_scan_index_valid[1]);
	CHECK(batch.ms1_scan_index[1] == 0);
}

// ===== Orphan MS2 (Cycle 2.11) =====

TEST_CASE("MzXMLReader: orphan MS2 has NULL ms1_scan_index", "[mzxml]") {
	MzXMLReader reader("data/mzxml/orphan_ms2.mzXML");
	auto batch = reader.read_spectra(10);
	REQUIRE(batch.size() == 2);

	CHECK(batch.ms_level[0] == 2);
	CHECK_FALSE(batch.ms1_scan_index_valid[0]);

	CHECK(batch.ms_level[1] == 2);
	CHECK_FALSE(batch.ms1_scan_index_valid[1]);
}

// ===== Missing optional metadata (Cycle 2.12) =====

TEST_CASE("MzXMLReader: missing optional metadata", "[mzxml]") {
	MzXMLReader reader("data/mzxml/missing_optional.mzXML");
	auto batch = reader.read_spectra(1);
	REQUIRE(batch.size() == 1);

	CHECK(batch.spectrum_type[0].empty());
	CHECK(batch.polarity[0].empty());
	CHECK_FALSE(batch.base_peak_mz_valid[0]);
	CHECK_FALSE(batch.base_peak_intensity_valid[0]);
	CHECK_FALSE(batch.total_ion_current_valid[0]);
	CHECK_FALSE(batch.lowest_mz_valid[0]);
	CHECK_FALSE(batch.highest_mz_valid[0]);
	CHECK_FALSE(batch.retention_time_valid[0]);
	CHECK(batch.filter_string[0].empty());
	CHECK_FALSE(batch.scan_window_lower_valid[0]);
	CHECK_FALSE(batch.scan_window_upper_valid[0]);
	CHECK_FALSE(batch.precursor_mz_valid[0]);

	// This file also omits compressionType on <peaks> — verify peaks still decode
	REQUIRE(batch.mz_array[0].size() == 1);
	CHECK(batch.mz_array[0][0] == 150.0);
	CHECK(batch.intensity_array[0][0] == 999.0);
}

// ===== Zero peaks (Cycle 2.13) =====

TEST_CASE("MzXMLReader: zero peaks", "[mzxml]") {
	MzXMLReader reader("data/mzxml/zero_peaks.mzXML");
	auto batch = reader.read_spectra(1);
	REQUIRE(batch.size() == 1);

	CHECK(batch.mz_array[0].empty());
	CHECK(batch.intensity_array[0].empty());
	CHECK(batch.default_array_length[0] == 0);
}

// ===== Format variants (Cycle 2.14) =====

TEST_CASE("MzXMLReader: format variants", "[mzxml]") {
	SECTION("compressed") {
		MzXMLReader reader("data/mzxml/compressed.mzXML");
		auto batch = reader.read_spectra(1);
		REQUIRE(batch.size() == 1);
		REQUIRE(batch.mz_array[0].size() == 3);
		CHECK(batch.mz_array[0][0] == 100.0);
		CHECK(batch.mz_array[0][1] == 200.0);
		CHECK(batch.mz_array[0][2] == 300.0);
		CHECK(batch.intensity_array[0][0] == 1000.0);
		CHECK(batch.intensity_array[0][1] == 5000.0);
		CHECK(batch.intensity_array[0][2] == 2000.0);
	}

	SECTION("float32") {
		MzXMLReader reader("data/mzxml/float32.mzXML");
		auto batch = reader.read_spectra(1);
		REQUIRE(batch.size() == 1);
		REQUIRE(batch.mz_array[0].size() == 3);
		CHECK_THAT(batch.mz_array[0][0], Catch::Matchers::WithinRel(100.0, 1e-5));
		CHECK_THAT(batch.mz_array[0][1], Catch::Matchers::WithinRel(200.0, 1e-5));
		CHECK_THAT(batch.mz_array[0][2], Catch::Matchers::WithinRel(300.0, 1e-5));
		CHECK_THAT(batch.intensity_array[0][0], Catch::Matchers::WithinRel(1000.0, 1e-5));
		CHECK_THAT(batch.intensity_array[0][1], Catch::Matchers::WithinRel(5000.0, 1e-5));
		CHECK_THAT(batch.intensity_array[0][2], Catch::Matchers::WithinRel(2000.0, 1e-5));
	}

	SECTION("profile, negative, HCD") {
		MzXMLReader reader("data/mzxml/basic_3spectra.mzXML");
		auto batch = reader.read_spectra(3);
		REQUIRE(batch.size() == 3);
		CHECK(batch.spectrum_type[2] == "profile");
		CHECK(batch.polarity[2] == "negative");
		CHECK(batch.activation_method[2] == "HCD");
	}
}

// ===== Batch reading (Cycle 2.15) =====

TEST_CASE("MzXMLReader: batch reading", "[mzxml]") {
	SECTION("batches of 2") {
		MzXMLReader reader("data/mzxml/basic_3spectra.mzXML");
		auto b1 = reader.read_spectra(2);
		CHECK(b1.size() == 2);
		auto b2 = reader.read_spectra(2);
		CHECK(b2.size() == 1);
		auto b3 = reader.read_spectra(2);
		CHECK(b3.size() == 0);
	}

	SECTION("ms1_scan_index persists across batches") {
		MzXMLReader reader("data/mzxml/basic_3spectra.mzXML");
		auto b1 = reader.read_spectra(1);
		REQUIRE(b1.size() == 1);
		CHECK(b1.ms_level[0] == 1);
		CHECK_FALSE(b1.ms1_scan_index_valid[0]);

		auto b2 = reader.read_spectra(1);
		REQUIRE(b2.size() == 1);
		CHECK(b2.ms_level[0] == 2);
		CHECK(b2.ms1_scan_index_valid[0]);
		CHECK(b2.ms1_scan_index[0] == 0);
	}
}

// ===== Real data validation (MassIVE MSV000080179) =====
// Ground truth extracted independently via Python xml.etree + struct.unpack:
//   total=5027, ms1=1010, ms2=4017
//   scan 32: first MS1 with peaks, 1 peak, mz[0]=322.4377136230, int[0]=89.0, RT=PT11.232S
//   scan 93: first MS2 with peaks, 304 peaks, precursor_mz=349.18398482, mz[0]=79.0552

TEST_CASE("MzXMLReader: real MassIVE data validation", "[mzxml][real]") {
	const char *path = std::getenv("MZXML_REAL_DATA");
	if (!path) {
		SKIP("MZXML_REAL_DATA not set (run via run_tests.sh to download)");
	}
	if (!std::ifstream(path).good()) {
		SKIP("MZXML_REAL_DATA file not found");
	}

	MzXMLReader reader(path);

	int total = 0, ms1_count = 0, ms2_count = 0, ms2_with_ms1 = 0;
	bool found_scan32 = false, found_scan93 = false;

	while (true) {
		auto batch = reader.read_spectra(2048);
		if (batch.empty()) {
			break;
		}

		for (size_t i = 0; i < batch.size(); i++) {
			total++;
			if (batch.ms_level[i] == 1) {
				ms1_count++;
			}
			if (batch.ms_level[i] == 2) {
				ms2_count++;
				ms2_with_ms1 += batch.ms1_scan_index_valid[i] ? 1 : 0;
			}

			if (batch.scan_number[i] == 32 && batch.scan_number_valid[i]) {
				found_scan32 = true;
				CHECK(batch.ms_level[i] == 1);
				CHECK(batch.default_array_length[i] == 1);
				CHECK(batch.retention_time_valid[i]);
				CHECK_THAT(batch.retention_time[i], Catch::Matchers::WithinRel(11.232 / 60.0, 1e-6));
				REQUIRE(batch.mz_array[i].size() == 1);
				CHECK_THAT(batch.mz_array[i][0], Catch::Matchers::WithinRel(322.4377136230469, 1e-5));
				CHECK_THAT(batch.intensity_array[i][0], Catch::Matchers::WithinRel(89.0, 1e-5));
			}

			if (batch.scan_number[i] == 93 && batch.scan_number_valid[i]) {
				found_scan93 = true;
				CHECK(batch.ms_level[i] == 2);
				CHECK(batch.default_array_length[i] == 304);
				CHECK(batch.precursor_mz_valid[i]);
				CHECK_THAT(batch.precursor_mz[i], Catch::Matchers::WithinRel(349.18398482, 1e-6));
				CHECK(batch.precursor_intensity_valid[i]);
				CHECK_THAT(batch.precursor_intensity[i], Catch::Matchers::WithinRel(8924.0, 1e-5));
				REQUIRE(batch.mz_array[i].size() == 304);
				CHECK_THAT(batch.mz_array[i][0], Catch::Matchers::WithinRel(79.0551757812, 1e-4));
				CHECK_THAT(batch.intensity_array[i][0], Catch::Matchers::WithinRel(33.0, 1e-5));
			}
		}
	}

	CHECK(total == 5027);
	CHECK(ms1_count == 1010);
	CHECK(ms2_count == 4017);
	// Every MS2 scan has its MS1 scan's index, also the ten (spectrum_index 2051-2055 and 4101-4105) whose MS1 scan is
	// still open where a batch of 2,048 ends.
	CHECK(ms2_with_ms1 == ms2_count);
	CHECK(found_scan32);
	CHECK(found_scan93);
}

// ===== The byte cap bounds the parse ahead =====

// Each scan holds 48 bytes of arrays (3 peaks, 16 bytes each) and the cap is 48, so the first call has its batch, one
// scan, once it has the second; the file turns malformed past two parse steps (XML_PARSE_STEP_BYTES), which the reader
// reaches only if it parses on toward n scans. Later calls do reach it.
TEST_CASE("MzXMLReader parses scans ahead only until the byte cap closes the batch", "[mzxml]") {
	const int scans = 1000;
	std::string xml = "<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>\n"
	                  "<mzXML xmlns=\"http://sashimi.sourceforge.net/schema_revision/mzXML_3.2\">\n <msRun>\n";
	for (int i = 0; i < scans; i++) {
		xml += "  <scan num=\"" + std::to_string(i + 1) +
		       "\" msLevel=\"1\" peaksCount=\"3\" retentionTime=\"PT90S\">\n    <peaks precision=\"64\" "
		       "byteOrder=\"network\" contentType=\"m/z-int\" compressionType=\"none\">"
		       "QFkAAAAAAABAj0AAAAAAAEBpAAAAAAAAQLOIAAAAAABAcsAAAAAAAECfQAAAAAAA</peaks>\n  </scan>\n";
	}
	REQUIRE(xml.size() > 2 * miint::XML_PARSE_STEP_BYTES);
	xml += "  <scan num=\"0\"></scanx>\n </msRun>\n</mzXML>\n";

	const miint_test::TempFile file(xml, "miint_mzxml_parse_ahead", ".mzXML");

	const uint64_t cap = 48;
	MzXMLReader reader(file.path);
	miint::MzMLSpectrumBatch first;
	REQUIRE_NOTHROW(first = reader.read_spectra(2048, cap));
	REQUIRE(first.size() == 1);
	CHECK_THROWS_WITH(
	    [&] {
		    while (!reader.read_spectra(2048, cap).empty()) {
		    }
	    }(),
	    Catch::Matchers::ContainsSubstring("parse error"));
}
