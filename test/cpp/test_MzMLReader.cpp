#include <MzMLReader.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "temp_file_test_helpers.hpp"
#include <string>
#include <vector>

using miint::MzMLReader;

static const std::string DATA_DIR = "data/mzml/";

// ===== Error handling =====

TEST_CASE("MzMLReader rejects nonexistent file", "[mzml][reader]") {
	CHECK_THROWS_WITH(MzMLReader("nonexistent.mzML"), Catch::Matchers::ContainsSubstring("cannot open"));
}

TEST_CASE("MzMLReader rejects non-XML file", "[mzml][reader]") {
	// FASTQ file: constructor succeeds (lazy parsing), but read_spectra triggers XML parse error
	MzMLReader reader("data/fastq/small_a.fq");
	CHECK_THROWS_WITH(reader.read_spectra(1), Catch::Matchers::ContainsSubstring("parse error"));
}

// ===== Spectrum metadata (basic_3spectra.mzML) =====

TEST_CASE("MzMLReader parses MS1 spectrum metadata", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "basic_3spectra.mzML");
	auto batch = reader.read_spectra(1);

	REQUIRE(batch.size() == 1);
	CHECK(batch.spectrum_index[0] == 0);
	CHECK(batch.spectrum_id[0] == "scan=1");
	CHECK(batch.ms_level[0] == 1);
	CHECK(batch.retention_time_valid[0]);
	CHECK_THAT(batch.retention_time[0], Catch::Matchers::WithinRel(1.5, 1e-9));
	CHECK(batch.spectrum_type[0] == "centroid");
	CHECK(batch.polarity[0] == "positive");
	CHECK(batch.base_peak_mz_valid[0]);
	CHECK(batch.base_peak_mz[0] == 200.0);
	CHECK(batch.base_peak_intensity_valid[0]);
	CHECK(batch.base_peak_intensity[0] == 5000.0);
	CHECK(batch.total_ion_current_valid[0]);
	CHECK(batch.total_ion_current[0] == 8000.0);
	CHECK(batch.lowest_mz_valid[0]);
	CHECK(batch.lowest_mz[0] == 100.0);
	CHECK(batch.highest_mz_valid[0]);
	CHECK(batch.highest_mz[0] == 300.0);
	CHECK(batch.default_array_length[0] == 3);
	CHECK(batch.filter_string[0] == "FTMS + p NSI Full ms [100.00-500.00]");
	CHECK(batch.scan_window_lower_valid[0]);
	CHECK(batch.scan_window_lower[0] == 100.0);
	CHECK(batch.scan_window_upper_valid[0]);
	CHECK(batch.scan_window_upper[0] == 500.0);

	// MS1 has no precursor info
	CHECK_FALSE(batch.precursor_mz_valid[0]);
	// ms1_scan_index is NULL for MS1
	CHECK_FALSE(batch.ms1_scan_index_valid[0]);
}

TEST_CASE("MzMLReader parses MS2 precursor info", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "basic_3spectra.mzML");
	auto batch = reader.read_spectra(3);

	REQUIRE(batch.size() == 3);

	// Second spectrum (index 1): MS2 with CID
	CHECK(batch.ms_level[1] == 2);
	CHECK(batch.precursor_mz_valid[1]);
	CHECK(batch.precursor_mz[1] == 200.0);
	CHECK(batch.precursor_charge_valid[1]);
	CHECK(batch.precursor_charge[1] == 2);
	CHECK(batch.precursor_intensity_valid[1]);
	CHECK(batch.precursor_intensity[1] == 5000.0);
	CHECK(batch.isolation_window_target_valid[1]);
	CHECK(batch.isolation_window_target[1] == 200.0);
	CHECK(batch.isolation_window_lower_valid[1]);
	CHECK(batch.isolation_window_lower[1] == 1.5);
	CHECK(batch.isolation_window_upper_valid[1]);
	CHECK(batch.isolation_window_upper[1] == 1.5);
	CHECK(batch.activation_method[1] == "CID");
	CHECK(batch.collision_energy_valid[1]);
	CHECK(batch.collision_energy[1] == 35.0);
}

TEST_CASE("MzMLReader converts RT seconds to minutes", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "basic_3spectra.mzML");
	auto batch = reader.read_spectra(3);

	REQUIRE(batch.size() == 3);
	// Spectrum 2: RT=108 seconds = 1.8 minutes
	CHECK(batch.retention_time_valid[2]);
	CHECK_THAT(batch.retention_time[2], Catch::Matchers::WithinRel(1.8, 1e-9));
}

TEST_CASE("MzMLReader handles negative polarity and profile type", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "basic_3spectra.mzML");
	auto batch = reader.read_spectra(3);

	REQUIRE(batch.size() == 3);
	CHECK(batch.spectrum_type[2] == "profile");
	CHECK(batch.polarity[2] == "negative");
	CHECK(batch.activation_method[2] == "HCD");
}

// ===== Binary array decoding =====

TEST_CASE("MzMLReader decodes mz and intensity arrays", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "basic_3spectra.mzML");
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

// ===== ms1_scan_index tracking =====

TEST_CASE("MzMLReader tracks ms1_scan_index", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "basic_3spectra.mzML");
	auto batch = reader.read_spectra(3);

	REQUIRE(batch.size() == 3);

	// MS1 at index 0: ms1_scan_index is NULL
	CHECK_FALSE(batch.ms1_scan_index_valid[0]);

	// MS2 at index 1: ms1_scan_index = 0 (preceding MS1)
	CHECK(batch.ms1_scan_index_valid[1]);
	CHECK(batch.ms1_scan_index[1] == 0);

	// MS2 at index 2: ms1_scan_index = 0 (same preceding MS1)
	CHECK(batch.ms1_scan_index_valid[2]);
	CHECK(batch.ms1_scan_index[2] == 0);
}

// ===== Missing optional metadata =====

TEST_CASE("MzMLReader handles missing optional metadata", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "missing_optional.mzML");
	auto batch = reader.read_spectra(1);

	REQUIRE(batch.size() == 1);
	CHECK(batch.ms_level[0] == 1);
	CHECK(batch.spectrum_type[0].empty());
	CHECK(batch.polarity[0].empty());
	CHECK_FALSE(batch.base_peak_mz_valid[0]);
	CHECK_FALSE(batch.base_peak_intensity_valid[0]);
	CHECK_FALSE(batch.total_ion_current_valid[0]);
	CHECK_FALSE(batch.retention_time_valid[0]);
	CHECK_FALSE(batch.precursor_mz_valid[0]);
	CHECK(batch.filter_string[0].empty());
}

// ===== Zlib compressed data =====

TEST_CASE("MzMLReader decodes zlib compressed data", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "compressed.mzML");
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

// ===== 32-bit float data =====

TEST_CASE("MzMLReader decodes 32-bit float data", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "float32.mzML");
	auto batch = reader.read_spectra(1);

	REQUIRE(batch.size() == 1);
	REQUIRE(batch.mz_array[0].size() == 3);
	CHECK_THAT(batch.mz_array[0][0], Catch::Matchers::WithinRel(100.0, 1e-5));
	CHECK_THAT(batch.mz_array[0][1], Catch::Matchers::WithinRel(200.0, 1e-5));
	CHECK_THAT(batch.mz_array[0][2], Catch::Matchers::WithinRel(300.0, 1e-5));
}

// ===== Referenceable param group resolution =====

TEST_CASE("MzMLReader resolves referenceableParamGroupRef", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "param_groups.mzML");
	auto batch = reader.read_spectra(1);

	REQUIRE(batch.size() == 1);
	REQUIRE(batch.mz_array[0].size() == 3);
	CHECK(batch.mz_array[0][0] == 100.0);
	CHECK(batch.mz_array[0][1] == 200.0);
	CHECK(batch.mz_array[0][2] == 300.0);
	REQUIRE(batch.intensity_array[0].size() == 3);
	CHECK(batch.intensity_array[0][0] == 1000.0);
}

// ===== Empty spectrumList =====

TEST_CASE("MzMLReader handles empty spectrumList", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "empty_spectra.mzML");
	auto batch = reader.read_spectra(10);
	CHECK(batch.empty());
}

// ===== Sequential batch reading =====

TEST_CASE("MzMLReader supports sequential batch reading", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "basic_3spectra.mzML");

	auto batch1 = reader.read_spectra(2);
	REQUIRE(batch1.size() == 2);
	CHECK(batch1.spectrum_index[0] == 0);
	CHECK(batch1.spectrum_index[1] == 1);

	auto batch2 = reader.read_spectra(2);
	REQUIRE(batch2.size() == 1);
	CHECK(batch2.spectrum_index[0] == 2);

	auto batch3 = reader.read_spectra(2);
	CHECK(batch3.empty());
}

// ===== Chromatogram reading =====

TEST_CASE("MzMLReader reads chromatograms", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "with_chromatograms.mzML");

	auto chrom_batch = reader.read_chromatograms(10);
	REQUIRE(chrom_batch.size() == 3);

	// TIC
	CHECK(chrom_batch.chromatogram_index[0] == 0);
	CHECK(chrom_batch.chromatogram_id[0] == "TIC");
	CHECK(chrom_batch.chromatogram_type[0] == "TIC");
	CHECK_FALSE(chrom_batch.precursor_mz_valid[0]);
	CHECK_FALSE(chrom_batch.product_mz_valid[0]);
	REQUIRE(chrom_batch.time_array[0].size() == 4);
	CHECK(chrom_batch.time_array[0][0] == 0.5);
	CHECK(chrom_batch.time_array[0][3] == 2.0);
	REQUIRE(chrom_batch.intensity_array[0].size() == 4);
	CHECK(chrom_batch.intensity_array[0][0] == 10000.0);

	// SRM with precursor and product
	CHECK(chrom_batch.chromatogram_type[1] == "SRM");
	CHECK(chrom_batch.precursor_mz_valid[1]);
	CHECK(chrom_batch.precursor_mz[1] == 500.0);
	CHECK(chrom_batch.product_mz_valid[1]);
	CHECK(chrom_batch.product_mz[1] == 250.0);

	// BPC
	CHECK(chrom_batch.chromatogram_type[2] == "BPC");
}

TEST_CASE("MzMLReader returns empty chromatograms for spectrum-only file", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "basic_3spectra.mzML");
	auto chrom_batch = reader.read_chromatograms(10);
	CHECK(chrom_batch.empty());
}

// ===== Orphan MS2 (no preceding MS1) =====

TEST_CASE("MzMLReader handles orphan MS2 with no preceding MS1", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "orphan_ms2.mzML");
	auto batch = reader.read_spectra(10);

	REQUIRE(batch.size() == 2);

	// Both are MS2 with no preceding MS1 — ms1_scan_index should be NULL
	CHECK(batch.ms_level[0] == 2);
	CHECK_FALSE(batch.ms1_scan_index_valid[0]);

	CHECK(batch.ms_level[1] == 2);
	CHECK_FALSE(batch.ms1_scan_index_valid[1]);
}

// ===== ms1_scan_index across batch boundaries =====

TEST_CASE("MzMLReader tracks ms1_scan_index across batch boundaries", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "basic_3spectra.mzML");

	// Read MS1 (index 0) in first batch
	auto batch1 = reader.read_spectra(1);
	REQUIRE(batch1.size() == 1);
	CHECK(batch1.ms_level[0] == 1);
	CHECK_FALSE(batch1.ms1_scan_index_valid[0]); // MS1 has no ms1_scan_index

	// Read MS2 (index 1) in second batch — should reference MS1 at index 0
	auto batch2 = reader.read_spectra(1);
	REQUIRE(batch2.size() == 1);
	CHECK(batch2.ms_level[0] == 2);
	CHECK(batch2.ms1_scan_index_valid[0]);
	CHECK(batch2.ms1_scan_index[0] == 0);

	// Read MS2 (index 2) in third batch — should still reference MS1 at index 0
	auto batch3 = reader.read_spectra(1);
	REQUIRE(batch3.size() == 1);
	CHECK(batch3.ms_level[0] == 2);
	CHECK(batch3.ms1_scan_index_valid[0]);
	CHECK(batch3.ms1_scan_index[0] == 0);
}

// ===== Bare mzML root (no indexedmzML wrapper) =====

TEST_CASE("MzMLReader reads bare mzML without indexedmzML wrapper", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "no_index.mzML");
	auto batch = reader.read_spectra(10);

	REQUIRE(batch.size() == 1);
	CHECK(batch.spectrum_index[0] == 0);
	CHECK(batch.ms_level[0] == 1);
	REQUIRE(batch.mz_array[0].size() == 3);
	CHECK(batch.mz_array[0][0] == 100.0);
	CHECK(batch.mz_array[0][1] == 200.0);
	CHECK(batch.mz_array[0][2] == 300.0);
}

// ===== Mixed precision (32-bit mz + 64-bit intensity) =====

TEST_CASE("MzMLReader handles mixed precision arrays", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "mixed_precision.mzML");
	auto batch = reader.read_spectra(10);

	REQUIRE(batch.size() == 1);
	REQUIRE(batch.mz_array[0].size() == 3);
	// 32-bit floats have ~6 decimal digits of precision
	CHECK_THAT(batch.mz_array[0][0], Catch::Matchers::WithinRel(100.0, 1e-5));
	CHECK_THAT(batch.mz_array[0][1], Catch::Matchers::WithinRel(200.0, 1e-5));
	CHECK_THAT(batch.mz_array[0][2], Catch::Matchers::WithinRel(300.0, 1e-5));

	// 64-bit intensity should be exact
	REQUIRE(batch.intensity_array[0].size() == 3);
	CHECK(batch.intensity_array[0][0] == 1000.0);
	CHECK(batch.intensity_array[0][1] == 5000.0);
	CHECK(batch.intensity_array[0][2] == 2000.0);
}

// ===== Large spectrum (10K data points) =====

TEST_CASE("MzMLReader handles large spectrum with 10K data points", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "large_spectrum.mzML");
	auto batch = reader.read_spectra(10);

	REQUIRE(batch.size() == 1);
	REQUIRE(batch.mz_array[0].size() == 10000);
	REQUIRE(batch.intensity_array[0].size() == 10000);

	// First mz value: 100.0
	CHECK_THAT(batch.mz_array[0][0], Catch::Matchers::WithinRel(100.0, 1e-9));
	// Last mz value: 100.0 + 9999 * 0.1 = 1099.9
	CHECK_THAT(batch.mz_array[0][9999], Catch::Matchers::WithinRel(1099.9, 1e-9));
}

// ===== Zero intensity spectrum =====

TEST_CASE("MzMLReader handles zero intensity spectrum", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "zero_intensity.mzML");
	auto batch = reader.read_spectra(10);

	REQUIRE(batch.size() == 1);
	REQUIRE(batch.intensity_array[0].size() == 3);
	CHECK(batch.intensity_array[0][0] == 0.0);
	CHECK(batch.intensity_array[0][1] == 0.0);
	CHECK(batch.intensity_array[0][2] == 0.0);
	CHECK(batch.base_peak_intensity_valid[0]);
	CHECK(batch.base_peak_intensity[0] == 0.0);
	CHECK(batch.total_ion_current_valid[0]);
	CHECK(batch.total_ion_current[0] == 0.0);
}

// ===== Total count =====

TEST_CASE("MzMLReader reads all 3 spectra from basic file", "[mzml][reader]") {
	MzMLReader reader(DATA_DIR + "basic_3spectra.mzML");
	auto batch = reader.read_spectra(100);
	CHECK(batch.size() == 3);
}

// ===== The byte cap bounds the parse ahead =====

// The byte cap bounds what the reader holds, not only what it returns: it parses ahead only until the next record would
// pass the cap, not on toward n records. Each record here holds 48 bytes of arrays (3 points, 16 bytes each) and the
// cap is 48, so the first call has its batch, one record, once it has the second; the file turns malformed past two
// parse steps (XML_PARSE_STEP_BYTES), which the reader reaches only if it parses on. Later calls do reach it, which
// shows the file is malformed there.
namespace {

// An uncompressed 64-bit binaryDataArray of the values `b64` encodes.
std::string BinaryArray(const std::string &accession, const std::string &name, const std::string &b64) {
	return "<binaryDataArray encodedLength=\"" + std::to_string(b64.size()) +
	       "\"><cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no "
	       "compression\"/>"
	       "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/><cvParam cvRef=\"MS\" accession=\"" +
	       accession + "\" name=\"" + name + "\"/><binary>" + b64 + "</binary></binaryDataArray>\n";
}

const std::string VALUES_100_200_300 = "AAAAAAAAWUAAAAAAAABpQAAAAAAAwHJA";
const std::string VALUES_1000_5000_2000 = "AAAAAABAj0AAAAAAAIizQAAAAAAAQJ9A";
const std::string MZML_HEAD =
    "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n<mzML xmlns=\"http://psi.hupo.org/ms/mzml\">\n<run id=\"run\">\n";
constexpr int CAP_RECORDS = 400;
constexpr uint64_t CAP_BYTES = 48;

} // namespace

TEST_CASE("MzMLReader parses spectra ahead only until the byte cap closes the batch", "[mzml][reader]") {
	std::string xml = MZML_HEAD + "<spectrumList count=\"" + std::to_string(CAP_RECORDS + 1) + "\">\n";
	for (int i = 0; i < CAP_RECORDS; i++) {
		xml += "<spectrum index=\"" + std::to_string(i) + "\" id=\"scan=" + std::to_string(i + 1) +
		       "\" defaultArrayLength=\"3\">\n<cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" "
		       "value=\"1\"/>\n<binaryDataArrayList count=\"2\">\n" +
		       BinaryArray("MS:1000514", "m/z array", VALUES_100_200_300) +
		       BinaryArray("MS:1000515", "intensity array", VALUES_1000_5000_2000) +
		       "</binaryDataArrayList>\n</spectrum>\n";
	}
	REQUIRE(xml.size() > 2 * miint::XML_PARSE_STEP_BYTES);
	const miint_test::TempFile file(
	    xml + "<spectrum index=\"400\" id=\"bad\"></spectrumx>\n</spectrumList>\n</run>\n</mzML>\n",
	    "miint_mzml_parse_ahead", ".mzML");

	MzMLReader reader(file.path);
	miint::MzMLSpectrumBatch first;
	REQUIRE_NOTHROW(first = reader.read_spectra(2048, CAP_BYTES));
	REQUIRE(first.size() == 1);
	CHECK_THROWS_WITH(
	    [&] {
		    while (!reader.read_spectra(2048, CAP_BYTES).empty()) {
		    }
	    }(),
	    Catch::Matchers::ContainsSubstring("parse error"));
}

TEST_CASE("MzMLReader parses chromatograms ahead only until the byte cap closes the batch", "[mzml][reader]") {
	std::string xml = MZML_HEAD + "<chromatogramList count=\"" + std::to_string(CAP_RECORDS + 1) + "\">\n";
	for (int i = 0; i < CAP_RECORDS; i++) {
		xml += "<chromatogram index=\"" + std::to_string(i) + "\" id=\"c" + std::to_string(i) +
		       "\" defaultArrayLength=\"3\">\n<binaryDataArrayList count=\"2\">\n" +
		       BinaryArray("MS:1000595", "time array", VALUES_100_200_300) +
		       BinaryArray("MS:1000515", "intensity array", VALUES_1000_5000_2000) +
		       "</binaryDataArrayList>\n</chromatogram>\n";
	}
	REQUIRE(xml.size() > 2 * miint::XML_PARSE_STEP_BYTES);
	const miint_test::TempFile file(
	    xml + "<chromatogram index=\"400\" id=\"bad\"></chromatogramx>\n</chromatogramList>\n</run>\n</mzML>\n",
	    "miint_mzml_parse_ahead", ".mzML");

	MzMLReader reader(file.path);
	miint::MzMLChromatogramBatch first;
	REQUIRE_NOTHROW(first = reader.read_chromatograms(2048, CAP_BYTES));
	REQUIRE(first.size() == 1);
	CHECK_THROWS_WITH(
	    [&] {
		    while (!reader.read_chromatograms(2048, CAP_BYTES).empty()) {
		    }
	    }(),
	    Catch::Matchers::ContainsSubstring("parse error"));
}

// ===== Chromatograms after spectra =====

// read_chromatograms skips the spectra first, dropping them after each parse step that completes one. Spectra that span
// many steps, the last longer than a step on its own, must cost no chromatogram after them, and the skip must end.
TEST_CASE("MzMLReader reads every chromatogram after spectra that span many parse steps", "[mzml][reader]") {
	const int spectra = 40;
	const int peaks_last = 12000; // 3 values per base64 unit; its two arrays take 256,000 characters
	const int peaks_other = 900;
	std::string xml = MZML_HEAD + "<spectrumList count=\"" + std::to_string(spectra) + "\">\n";
	for (int i = 0; i < spectra; i++) {
		const int peaks = i == spectra - 1 ? peaks_last : peaks_other;
		std::string mz, intensity;
		for (int unit = 0; unit < peaks / 3; unit++) {
			mz += VALUES_100_200_300;
			intensity += VALUES_1000_5000_2000;
		}
		xml += "<spectrum index=\"" + std::to_string(i) + "\" id=\"scan=" + std::to_string(i + 1) +
		       "\" defaultArrayLength=\"" + std::to_string(peaks) +
		       "\">\n<cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"1\"/>\n"
		       "<binaryDataArrayList count=\"2\">\n" +
		       BinaryArray("MS:1000514", "m/z array", mz) + BinaryArray("MS:1000515", "intensity array", intensity) +
		       "</binaryDataArrayList>\n</spectrum>\n";
	}
	REQUIRE(xml.size() > 8 * miint::XML_PARSE_STEP_BYTES);
	xml += "</spectrumList>\n<chromatogramList count=\"3\">\n";
	for (int i = 0; i < 3; i++) {
		xml += "<chromatogram index=\"" + std::to_string(i) + "\" id=\"c" + std::to_string(i) +
		       "\" defaultArrayLength=\"3\">\n<binaryDataArrayList count=\"2\">\n" +
		       BinaryArray("MS:1000595", "time array", VALUES_100_200_300) +
		       BinaryArray("MS:1000515", "intensity array", VALUES_1000_5000_2000) +
		       "</binaryDataArrayList>\n</chromatogram>\n";
	}
	const miint_test::TempFile file(xml + "</chromatogramList>\n</run>\n</mzML>\n",
	                                "miint_mzml_spectra_then_chromatograms", ".mzML");

	MzMLReader reader(file.path);
	auto batch = reader.read_chromatograms(2048);
	REQUIRE(batch.size() == 3);
	for (size_t i = 0; i < 3; i++) {
		CHECK(batch.chromatogram_index[i] == static_cast<int32_t>(i));
		CHECK(batch.chromatogram_id[i] == "c" + std::to_string(i));
		CHECK(batch.time_array[i] == std::vector<double> {100.0, 200.0, 300.0});
		CHECK(batch.intensity_array[i] == std::vector<double> {1000.0, 5000.0, 2000.0});
	}
	CHECK(reader.read_chromatograms(2048).empty());

	// The spectra the skip dropped are in the file: a reader of their own returns every one.
	MzMLReader spectra_reader(file.path);
	size_t count = 0, peaks = 0;
	while (true) {
		auto spectra_batch = spectra_reader.read_spectra(2048);
		if (spectra_batch.empty()) {
			break;
		}
		count += spectra_batch.size();
		for (const auto &mz : spectra_batch.mz_array) {
			peaks += mz.size();
		}
	}
	CHECK(count == spectra);
	CHECK(peaks == (spectra - 1) * peaks_other + peaks_last);
}
