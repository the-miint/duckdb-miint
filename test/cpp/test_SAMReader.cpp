#include "htslib-1.22.1/htslib/hts_log.h"
#define CATCH_CONFIG_MAIN
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <string>
#include <fstream>
#include <filesystem>
#include <iostream>
#include <unordered_map>
#include "SAMReader.hpp"

// Test fixture for RAII-based temp file management
class TempFileFixture {
public:
	~TempFileFixture() {
		for (const auto &path : temp_files_) {
			std::filesystem::remove(path);
		}
	}

	void track_file(const std::string &path) {
		temp_files_.push_back(path);
	}

	void write_temp_sam(const std::string &path, const std::vector<std::string> &records) {
		std::ofstream out(path);
		if (!out) {
			throw std::runtime_error("Failed to create temp file: " + path);
		}
		for (const auto &r : records) {
			out << r;
		}
		out.close();
		temp_files_.push_back(path);
	}

private:
	std::vector<std::string> temp_files_;
};

// Helper functions for generating SAM content
std::string header_reference_line(const std::string &id, const std::string &length) {
	return "@SQ\tSN:" + id + "\tLN:" + length + "\n";
}

std::string unpaired_record(const std::string &id, const std::string &ref, const std::string &flags,
                            const std::string &cigar, const std::string &fields = "") {
	return id + "\t" + flags + "\t" + ref + "\t" + "1\t0\t" + cigar + "\t*\t0\t0\tATGC\tIIII\n";
}

TEST_CASE("SAMReader with header unpaired no flags", "[SAMReader]") {
	TempFileFixture fixture;
	auto path = "test_header.sam";
	fixture.write_temp_sam(path, {header_reference_line("g1", "1000"), unpaired_record("r1", "g1", "0", "4M"),
	                              unpaired_record("r2", "g1", "256", "4M")});

	miint::SAMReader reader(path);
	auto batch = reader.read(5);

	REQUIRE((batch.size() == 2));
	REQUIRE((batch.read_ids[0] == "r1"));
	REQUIRE((batch.flags[0] == 0));
	REQUIRE((batch.references[0] == "g1"));
	REQUIRE((batch.positions[0] == 1));
	REQUIRE((batch.mapqs[0] == 0));
	REQUIRE((batch.cigars[0] == "4M"));
	REQUIRE((batch.mate_references[0] == "*"));
	REQUIRE((batch.mate_positions[0] == 0));
	REQUIRE((batch.template_lengths[0] == 0));
	// Missing integer tags should have valid=false (value is undefined)
	REQUIRE((batch.tag_as_valid[0] == false));
	REQUIRE((batch.tag_xs_valid[0] == false));
	REQUIRE((batch.tag_ys_valid[0] == false));
	REQUIRE((batch.tag_xn_valid[0] == false));
	REQUIRE((batch.tag_xm_valid[0] == false));
	REQUIRE((batch.tag_xo_valid[0] == false));
	REQUIRE((batch.tag_xg_valid[0] == false));
	REQUIRE((batch.tag_nm_valid[0] == false));
	REQUIRE((batch.tag_yt_values[0] == ""));
	REQUIRE((batch.tag_md_values[0] == ""));
	REQUIRE((batch.tag_sa_values[0] == ""));

	REQUIRE((batch.read_ids[1] == "r2"));
	REQUIRE((batch.flags[1] == 256));
	REQUIRE((batch.references[1] == "g1"));
	REQUIRE((batch.positions[1] == 1));
	REQUIRE((batch.mapqs[1] == 0));
	REQUIRE((batch.cigars[1] == "4M"));
	REQUIRE((batch.mate_references[1] == "*"));
	REQUIRE((batch.mate_positions[1] == 0));
	REQUIRE((batch.template_lengths[1] == 0));
	REQUIRE((batch.tag_as_valid[1] == false));
	REQUIRE((batch.tag_xs_valid[1] == false));
	REQUIRE((batch.tag_ys_valid[1] == false));
	REQUIRE((batch.tag_xn_valid[1] == false));
	REQUIRE((batch.tag_xm_valid[1] == false));
	REQUIRE((batch.tag_xo_valid[1] == false));
	REQUIRE((batch.tag_xg_valid[1] == false));
	REQUIRE((batch.tag_nm_valid[1] == false));
	REQUIRE((batch.tag_yt_values[1] == ""));
	REQUIRE((batch.tag_md_values[1] == ""));
	REQUIRE((batch.tag_sa_values[1] == ""));
}

TEST_CASE("SAMReader negative tag values not confused with NULL", "[SAMReader]") {
	// This test verifies the fix for the sentinel bug:
	// Negative alignment scores (AS=-1, XS=-5) are valid values per Bowtie2 spec
	// and should not be confused with missing tags
	TempFileFixture fixture;
	auto path = "test_negative_tags.sam";
	fixture.write_temp_sam(
	    path, {"@SQ\tSN:ref1\tLN:1000\n",
	           "negative_score\t0\tref1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tAS:i:-1\tXS:i:-5\n",
	           "zero_score\t0\tref1\t200\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tAS:i:0\n",
	           "no_as_tag\t0\tref1\t300\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
	           "positive_score\t0\tref1\t400\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tAS:i:100\n"});

	miint::SAMReader reader(path);
	auto batch = reader.read(10);

	REQUIRE((batch.size() == 4));

	// Record 0: negative_score - AS=-1 should be valid with value -1
	REQUIRE((batch.read_ids[0] == "negative_score"));
	REQUIRE((batch.tag_as_valid[0] == true));
	REQUIRE((batch.tag_as_values[0] == -1));
	REQUIRE((batch.tag_xs_valid[0] == true));
	REQUIRE((batch.tag_xs_values[0] == -5));

	// Record 1: zero_score - AS=0 should be valid
	REQUIRE((batch.read_ids[1] == "zero_score"));
	REQUIRE((batch.tag_as_valid[1] == true));
	REQUIRE((batch.tag_as_values[1] == 0));
	REQUIRE((batch.tag_xs_valid[1] == false)); // XS not present

	// Record 2: no_as_tag - AS tag not present, should be invalid
	REQUIRE((batch.read_ids[2] == "no_as_tag"));
	REQUIRE((batch.tag_as_valid[2] == false));

	// Record 3: positive_score - AS=100 should be valid
	REQUIRE((batch.read_ids[3] == "positive_score"));
	REQUIRE((batch.tag_as_valid[3] == true));
	REQUIRE((batch.tag_as_values[3] == 100));
}

TEST_CASE("Headerless constructor with single reference", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_headerless_single.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"ref1", 1000}};
	miint::SAMReader reader(path, refs);
	auto batch = reader.read(1);

	REQUIRE((batch.size() == 1));
	REQUIRE((batch.read_ids[0] == "r1"));
	REQUIRE((batch.references[0] == "ref1"));
}

TEST_CASE("Headerless constructor with multiple references", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_headerless_multi.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "chr1", "0", "4M"), unpaired_record("r2", "chr2", "0", "4M"),
	                              unpaired_record("r3", "chr3", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"chr1", 1000}, {"chr2", 2000}, {"chr3", 3000}};
	miint::SAMReader reader(path, refs);
	auto batch = reader.read(5);

	REQUIRE((batch.size() == 3));
	REQUIRE((batch.references[0] == "chr1"));
	REQUIRE((batch.references[1] == "chr2"));
	REQUIRE((batch.references[2] == "chr3"));
}

TEST_CASE("Headerless constructor reads records correctly", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_headerless_integrity.sam";
	fixture.write_temp_sam(
	    path, {unpaired_record("read1", "genome1", "0", "4M"), unpaired_record("read2", "genome1", "256", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"genome1", 5000}};
	miint::SAMReader reader(path, refs);
	auto batch = reader.read(5);

	REQUIRE((batch.size() == 2));
	REQUIRE((batch.read_ids[0] == "read1"));
	REQUIRE((batch.flags[0] == 0));
	REQUIRE((batch.references[0] == "genome1"));
	REQUIRE((batch.cigars[0] == "4M"));

	REQUIRE((batch.read_ids[1] == "read2"));
	REQUIRE((batch.flags[1] == 256));
	REQUIRE((batch.references[1] == "genome1"));
}

TEST_CASE("Headerless constructor with large reference length", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_headerless_large.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "longref", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"longref", 18446744073709551615ULL}};
	miint::SAMReader reader(path, refs);
	auto batch = reader.read(1);

	REQUIRE((batch.size() == 1));
	REQUIRE((batch.references[0] == "longref"));
}

// Note: We cannot reliably detect if a SAM file has a header without consuming the file position,
// which breaks stdin support. Users must use the correct constructor for their file type.
// The header-based constructor will fail appropriately if the file lacks a header.
//
// TEST_CASE("Headerless constructor throws on file with header", "[SAMReader][headerless]") {
// 	TempFileFixture fixture;
// 	auto path = "test_has_header.sam";
// 	fixture.write_temp_sam(path, {header_reference_line("ref1", "1000"), unpaired_record("r1", "ref1", "0", "4M")});
//
// 	std::unordered_map<std::string, uint64_t> refs = {{"ref1", 1000}};
// 	REQUIRE_THROWS_WITH(miint::SAMReader(path, refs), "File contains header but headerless mode was requested");
// }

TEST_CASE("Headerless constructor throws on empty reference map", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_empty_refs.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs;
	REQUIRE_THROWS_WITH(miint::SAMReader(path, refs), "Reference map cannot be empty");
}

TEST_CASE("Headerless constructor throws on empty reference name", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_empty_name.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"", 1000}};
	REQUIRE_THROWS_WITH(miint::SAMReader(path, refs), "Reference name cannot be empty");
}

TEST_CASE("Headerless constructor throws on zero length reference", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_zero_length.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"ref1", 0}};
	REQUIRE_THROWS_WITH(miint::SAMReader(path, refs), "Reference length cannot be zero");
}

TEST_CASE("Headerless constructor throws on nonexistent file", "[SAMReader][headerless]") {
	std::unordered_map<std::string, uint64_t> refs = {{"ref1", 1000}};
	hts_set_log_level(HTS_LOG_OFF);
	REQUIRE_THROWS_AS(miint::SAMReader("nonexistent_file.sam", refs), std::runtime_error);
}

TEST_CASE("Header constructor throws on headerless file", "[SAMReader][header]") {
	TempFileFixture fixture;
	auto path = "test_no_header.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	REQUIRE_THROWS_WITH(miint::SAMReader(path), "SAM file missing required header");
}

TEST_CASE("Header constructor throws on nonexistent file", "[SAMReader][header]") {
	hts_set_log_level(HTS_LOG_OFF);
	REQUIRE_THROWS_AS(miint::SAMReader("nonexistent_file.sam"), std::runtime_error);
}

// A malformed record must fail the read, not vanish from it. sam_read1 returns -1 at end of
// stream but < -1 on a read error, and both read paths tested only `>= 0`. That ended the batch
// early on a bad record; because the table functions call read() again for the next batch, the
// scan RESUMED past it -- so good1/bad/good2 returned good1 and good2 and reported success, with
// nothing to indicate a record had been dropped. samtools exits 1 on the same input.
//
// An empty CIGAR field is the malformation used here: sam_parse1 rejects it and sam_read1
// returns -2.
static const char *MALFORMED_CIGAR_RECORD = "bad\t0\tg1\t1\t0\t\t*\t0\t0\tATGC\tIIII\n";

TEST_CASE("read throws on a malformed record instead of skipping it", "[SAMReader]") {
	TempFileFixture fixture;
	auto path = "test_malformed_record.sam";
	fixture.write_temp_sam(path, {header_reference_line("g1", "1000"), unpaired_record("good1", "g1", "0", "4M"),
	                              MALFORMED_CIGAR_RECORD, unpaired_record("good2", "g1", "0", "4M")});

	hts_set_log_level(HTS_LOG_OFF);
	miint::SAMReader reader(path);
	REQUIRE_THROWS_WITH(reader.read(10), Catch::Matchers::ContainsSubstring("truncated or malformed"));
}

TEST_CASE("read_raw throws on a malformed record instead of skipping it", "[SAMReader]") {
	TempFileFixture fixture;
	auto path = "test_malformed_record_raw.sam";
	fixture.write_temp_sam(path, {header_reference_line("g1", "1000"), unpaired_record("good1", "g1", "0", "4M"),
	                              MALFORMED_CIGAR_RECORD, unpaired_record("good2", "g1", "0", "4M")});

	hts_set_log_level(HTS_LOG_OFF);
	miint::SAMReader reader(path);
	REQUIRE(reader.read_raw() != nullptr); // good1
	REQUIRE_THROWS_WITH(reader.read_raw(), Catch::Matchers::ContainsSubstring("truncated or malformed"));
}

// The complement: end of stream (-1) must NOT become an error. Without this, tightening the
// check would turn every complete read into a failure.
TEST_CASE("read and read_raw reach end of stream without throwing", "[SAMReader]") {
	TempFileFixture fixture;
	auto path = "test_clean_eof.sam";
	fixture.write_temp_sam(path, {header_reference_line("g1", "1000"), unpaired_record("r1", "g1", "0", "4M")});

	miint::SAMReader reader(path);
	REQUIRE((reader.read(10).size() == 1));
	REQUIRE((reader.read(10).size() == 0));

	miint::SAMReader raw_reader(path);
	REQUIRE(raw_reader.read_raw() != nullptr);
	REQUIRE(raw_reader.read_raw() == nullptr);
}

TEST_CASE("Headerless constructor with unknown reference in data", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_unknown_ref.sam";
	hts_set_log_level(HTS_LOG_OFF);
	fixture.write_temp_sam(path, {unpaired_record("r1", "unknown_ref", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"ref1", 1000}};
	miint::SAMReader reader(path, refs);

	// LIMITATION: htslib automatically sets the unmapped flag (0x4) when it can't find
	// a reference in the header. This means we cannot distinguish between genuinely
	// unmapped reads and reads with unknown references. The record will appear as
	// unmapped with reference="*".
	// To catch unknown references, users must ensure their reference_lengths table
	// includes all references present in the data files.
	auto batch = reader.read(1);
	REQUIRE((batch.size() == 1));
	REQUIRE((batch.references[0] == "*")); // Treated as unmapped by htslib
	REQUIRE((batch.flags[0] & 0x4) != 0);  // Unmapped flag is set by htslib
}

TEST_CASE("Headerless constructor with empty file", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_empty.sam";
	fixture.write_temp_sam(path, {});

	std::unordered_map<std::string, uint64_t> refs = {{"ref1", 1000}};
	miint::SAMReader reader(path, refs);
	auto batch = reader.read(1);
	REQUIRE((batch.size() == 0));
}

TEST_CASE("Headerless constructor with whitespace only file", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_whitespace.sam";
	fixture.write_temp_sam(path, {"\n\n  \n\t\n"});

	std::unordered_map<std::string, uint64_t> refs = {{"ref1", 1000}};
	miint::SAMReader reader(path, refs);
	auto batch = reader.read(1);
	REQUIRE((batch.size() == 0));
}

TEST_CASE("Headerless constructor multiple sequential reads", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_sequential.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M"), unpaired_record("r2", "ref1", "0", "4M"),
	                              unpaired_record("r3", "ref1", "0", "4M"), unpaired_record("r4", "ref1", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"ref1", 1000}};
	miint::SAMReader reader(path, refs);

	auto batch1 = reader.read(2);
	REQUIRE((batch1.size() == 2));
	REQUIRE((batch1.read_ids[0] == "r1"));
	REQUIRE((batch1.read_ids[1] == "r2"));

	auto batch2 = reader.read(2);
	REQUIRE((batch2.size() == 2));
	REQUIRE((batch2.read_ids[0] == "r3"));
	REQUIRE((batch2.read_ids[1] == "r4"));

	auto batch3 = reader.read(2);
	REQUIRE((batch3.size() == 0));
}

TEST_CASE("Header constructor multiple sequential reads", "[SAMReader][header]") {
	TempFileFixture fixture;
	auto path = "test_header_sequential.sam";
	fixture.write_temp_sam(path, {header_reference_line("ref1", "1000"), unpaired_record("r1", "ref1", "0", "4M"),
	                              unpaired_record("r2", "ref1", "0", "4M"), unpaired_record("r3", "ref1", "0", "4M")});

	miint::SAMReader reader(path);

	auto batch1 = reader.read(2);
	REQUIRE((batch1.size() == 2));
	REQUIRE((batch1.read_ids[0] == "r1"));
	REQUIRE((batch1.read_ids[1] == "r2"));

	auto batch2 = reader.read(2);
	REQUIRE((batch2.size() == 1));
	REQUIRE((batch2.read_ids[0] == "r3"));
}

TEST_CASE("Headerless constructor throws on reference name with tab", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_tab_in_name.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"ref\t1", 1000}};
	REQUIRE_THROWS_WITH(miint::SAMReader(path, refs), "Reference name contains invalid characters");
}

TEST_CASE("Headerless constructor throws on reference name with newline", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_newline_in_name.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"ref\n1", 1000}};
	REQUIRE_THROWS_WITH(miint::SAMReader(path, refs), "Reference name contains invalid characters");
}

TEST_CASE("Headerless constructor with reference map superset", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_superset.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"ref1", 1000}, {"ref2", 2000}, {"ref3", 3000}};
	miint::SAMReader reader(path, refs);
	auto batch = reader.read(1);

	REQUIRE((batch.size() == 1));
	REQUIRE((batch.references[0] == "ref1"));
}

TEST_CASE("Headerless constructor with existing test data", "[SAMReader][headerless]") {
	std::unordered_map<std::string, uint64_t> refs = {{"G1234", 20}, {"G000144735", 90}};
	miint::SAMReader reader("data/sam/foo_no_header.sam", refs);
	auto batch = reader.read(10);

	REQUIRE((batch.size() == 4));
	REQUIRE((batch.read_ids[0] == "foo-1"));
	REQUIRE((batch.references[0] == "G1234"));
	REQUIRE((batch.read_ids[2] == "foo-3"));
	REQUIRE((batch.references[2] == "G000144735"));
}

TEST_CASE("Header constructor with existing test data", "[SAMReader][header]") {
	miint::SAMReader reader("data/sam/foo_has_header.sam");
	auto batch = reader.read(10);

	REQUIRE((batch.size() == 4));
	REQUIRE((batch.read_ids[0] == "foo-1"));
	REQUIRE((batch.references[0] == "G1234"));
	REQUIRE((batch.read_ids[2] == "foo-3"));
	REQUIRE((batch.references[2] == "G000144735"));
}

TEST_CASE("Headerless constructor throws on reference name starting with asterisk", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_asterisk_start.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"*ref1", 1000}};
	REQUIRE_THROWS_WITH(miint::SAMReader(path, refs), "Reference name cannot start with '*' or '='");
}

TEST_CASE("Headerless constructor throws on reference name starting with equals", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_equals_start.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	std::unordered_map<std::string, uint64_t> refs = {{"=ref1", 1000}};
	REQUIRE_THROWS_WITH(miint::SAMReader(path, refs), "Reference name cannot start with '*' or '='");
}

TEST_CASE("Headerless constructor throws on reference name exceeding max length", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_long_name.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	std::string long_name(1025, 'A');
	std::unordered_map<std::string, uint64_t> refs = {{long_name, 1000}};
	REQUIRE_THROWS_WITH(miint::SAMReader(path, refs), "Reference name exceeds maximum length of 1024 characters");
}

TEST_CASE("Headerless constructor throws on reference name with position-like pattern", "[SAMReader][headerless]") {
	TempFileFixture fixture;
	auto path = "test_position_pattern.sam";
	fixture.write_temp_sam(path, {unpaired_record("r1", "ref1", "0", "4M")});

	SECTION("Pattern with single position") {
		std::unordered_map<std::string, uint64_t> refs = {{"HLA-A:01", 1000}};
		REQUIRE_THROWS_WITH(miint::SAMReader(path, refs),
		                    "Reference name ends with position-like pattern (:<digits> or :<digits>-<digits>)");
	}

	SECTION("Pattern with range") {
		std::unordered_map<std::string, uint64_t> refs = {{"chr1:100-200", 1000}};
		REQUIRE_THROWS_WITH(miint::SAMReader(path, refs),
		                    "Reference name ends with position-like pattern (:<digits> or :<digits>-<digits>)");
	}

	SECTION("Pattern with multiple colons") {
		std::unordered_map<std::string, uint64_t> refs = {{"HLA-A*01:01:01:01", 1000}};
		REQUIRE_THROWS_WITH(miint::SAMReader(path, refs),
		                    "Reference name ends with position-like pattern (:<digits> or :<digits>-<digits>)");
	}

	SECTION("Valid name with colon not at end") {
		std::unordered_map<std::string, uint64_t> refs = {{"prefix:123suffix", 1000}};
		miint::SAMReader reader(path, refs);
		REQUIRE_NOTHROW(reader.read(1));
	}
}

TEST_CASE("BAM binary quality scores round-trip correctly", "[SAMReader][header]") {
	// Create a BAM file with known quality scores using HTSlib directly
	TempFileFixture fixture;
	auto bam_path = "test_bam_qual.bam";

	// Write BAM using HTSlib
	{
		samFile *out = sam_open(bam_path, "wb");
		REQUIRE(out);

		sam_hdr_t *hdr = sam_hdr_init();
		sam_hdr_add_line(hdr, "SQ", "SN", "chr1", "LN", "1000", NULL);
		REQUIRE(sam_hdr_write(out, hdr) == 0);

		bam1_t *rec = bam_init1();

		// Build a record: read_id="bamread1", ref=chr1, pos=10, cigar=5M, seq=ACGTN, qual=[0,10,20,30,40]
		const char *qname = "bamread1";
		uint32_t cigar = bam_cigar_gen(5, BAM_CMATCH); // 5M
		// bam_set1 expects plain text sequence (it encodes internally)
		const char *seq_str = "ACGTN";
		// bam_set1 expects raw Phred scores without ASCII offset
		char qual_arr[] = {0, 10, 20, 30, 40};
		int l_seq = 5;

		bam_set1(rec, strlen(qname), qname, 0 /*flag*/, 0 /*tid*/, 9 /*pos 0-based*/, 60 /*mapq*/, 1 /*n_cigar*/,
		         &cigar, -1 /*mtid*/, -1 /*mpos*/, 0 /*isize*/, l_seq, seq_str, qual_arr, 0 /*l_aux*/);

		REQUIRE(sam_write1(out, hdr, rec) >= 0);

		bam_destroy1(rec);
		sam_hdr_destroy(hdr);
		sam_close(out);
	}

	fixture.track_file(bam_path);

	// Read BAM back with SAMReader
	miint::SAMReader reader(bam_path, /*include_seq_qual=*/true);
	auto batch = reader.read(10);

	REQUIRE((batch.size() == 1));
	REQUIRE((batch.read_ids[0] == "bamread1"));
	REQUIRE((batch.sequences[0] == "ACGTN"));

	// Quality should be stored as Phred33 ASCII internally
	// Raw Phred [0,10,20,30,40] → ASCII [33,43,53,63,73] → chars ['!','+','5','?','I']
	auto qual_vec = batch.quals[0].as_vec(33);
	REQUIRE((qual_vec.size() == 5));
	REQUIRE((qual_vec[0] == 0));
	REQUIRE((qual_vec[1] == 10));
	REQUIRE((qual_vec[2] == 20));
	REQUIRE((qual_vec[3] == 30));
	REQUIRE((qual_vec[4] == 40));
}

TEST_CASE("Header constructor with require_references=false accepts uBAM", "[SAMReader][header]") {
	// uBAM files have valid headers (@HD, @RG, @PG) but no @SQ lines
	miint::SAMReader reader("data/sam/ubam_no_sq.sam", /*include_seq_qual=*/true, /*require_references=*/false);
	auto batch = reader.read(10);

	REQUIRE((batch.size() == 3));
	REQUIRE((batch.read_ids[0] == "read1"));
	REQUIRE((batch.read_ids[1] == "read2"));
	REQUIRE((batch.read_ids[2] == "read3"));

	// All reads should be unmapped (flag 4)
	REQUIRE((batch.flags[0] == 4));
	REQUIRE((batch.references[0] == "*"));

	// Verify sequences are extracted
	REQUIRE((batch.sequences[0] == "ACGTACGTACGTACGT"));
	REQUIRE((batch.sequences[1] == "TGCATGCATGCA"));
	REQUIRE((batch.sequences[2] == "NNNNNN"));

	// Verify quality scores are extracted (Phred33 ASCII)
	REQUIRE((!batch.quals[0].as_string().empty()));
	REQUIRE((!batch.quals[1].as_string().empty()));
}

TEST_CASE("Header constructor with require_references=true still rejects uBAM", "[SAMReader][header]") {
	// Default behavior: require_references=true rejects headers with no @SQ lines
	REQUIRE_THROWS_WITH(miint::SAMReader("data/sam/ubam_no_sq.sam"), "SAM file missing required header");
}

TEST_CASE("Header constructor with require_references=false works on aligned files", "[SAMReader][header]") {
	// Aligned files with @SQ lines should still work with require_references=false
	miint::SAMReader reader("data/sam/foo_has_header.sam", /*include_seq_qual=*/false, /*require_references=*/false);
	auto batch = reader.read(10);

	REQUIRE((batch.size() == 4));
	REQUIRE((batch.read_ids[0] == "foo-1"));
	REQUIRE((batch.references[0] == "G1234"));
}

// read(n, max_bytes) bounds a chunk's bytes, which an order-keeping sink holds whole once the chunk is a batch. A
// record counts as SAMReader.hpp says at read(n, max_bytes). The record that would take a chunk past max_bytes is held
// back and starts the next chunk: dropping it would lose a record and keeping it would pass the limit, so the whole
// file is checked for both.
namespace {
// Records q0 to q9 of the given lengths, with qualities, one CIGAR operation and no tags: each counts 8 bytes (its
// 3-byte name padded to 4, and the operation) plus two a base.
std::vector<std::string> sized_records(const std::vector<int> &lengths) {
	std::vector<std::string> lines {header_reference_line("g1", "100000")};
	for (size_t i = 0; i < lengths.size(); i++) {
		const auto n = std::to_string(lengths[i]);
		lines.push_back("q" + std::to_string(i) + "\t0\tg1\t1\t60\t" + n + "M\t*\t0\t0\t" +
		                std::string(lengths[i], 'A') + "\t" + std::string(lengths[i], 'I') + "\n");
	}
	return lines;
}

const std::vector<int> SIZED_LENGTHS {1000, 1000, 1000, 3000, 500, 500, 500, 500, 6000, 100};
} // namespace

TEST_CASE("read with max_bytes closes a chunk before the record that would pass it", "[SAMReader][max_bytes]") {
	TempFileFixture fixture;
	auto path = "test_max_bytes.sam";
	fixture.write_temp_sam(path, sized_records(SIZED_LENGTHS));

	// Under 4,500 bytes: q0 and q1 (4,016 bytes; q2 would make 6,024); q2 alone (q3 would make 8,016); q3 alone, past
	// the limit as a chunk's only record may be; q4 to q7 (4,032; q8 would make 16,040); q8 alone; q9 at the end.
	miint::SAMReader reader(path, /*include_seq_qual=*/true);
	std::vector<size_t> chunk_sizes;
	std::vector<std::string> read_ids;
	std::vector<std::string> sequences;
	while (true) {
		auto batch = reader.read(2048, 4500);
		if (batch.size() == 0) {
			break;
		}
		chunk_sizes.push_back(batch.size());
		read_ids.insert(read_ids.end(), batch.read_ids.begin(), batch.read_ids.end());
		sequences.insert(sequences.end(), batch.sequences.begin(), batch.sequences.end());
	}
	REQUIRE((chunk_sizes == std::vector<size_t> {2, 1, 1, 4, 1, 1}));

	// Every record once, in order, each with its own bases: a held record is parsed from itself, not from the one
	// read after it.
	REQUIRE((read_ids == std::vector<std::string> {"q0", "q1", "q2", "q3", "q4", "q5", "q6", "q7", "q8", "q9"}));
	REQUIRE((sequences.size() == SIZED_LENGTHS.size()));
	for (size_t i = 0; i < SIZED_LENGTHS.size(); i++) {
		INFO("record " << i);
		REQUIRE((sequences[i] == std::string(SIZED_LENGTHS[i], 'A')));
	}
}

TEST_CASE("read with max_bytes counts no bases or qualities when they are not read out", "[SAMReader][max_bytes]") {
	TempFileFixture fixture;
	auto path = "test_max_bytes_noseq.sam";
	fixture.write_temp_sam(path, sized_records(SIZED_LENGTHS));

	// Each record counts 8 bytes, so all ten fit under 4,500.
	miint::SAMReader reader(path, /*include_seq_qual=*/false);
	REQUIRE((reader.read(2048, 4500).size() == 10));
	REQUIRE((reader.read(2048, 4500).size() == 0));
}

TEST_CASE("read without a limit returns the record a limited read held back first", "[SAMReader][max_bytes]") {
	TempFileFixture fixture;
	auto path = "test_max_bytes_then_read.sam";
	fixture.write_temp_sam(path, sized_records(SIZED_LENGTHS));

	miint::SAMReader reader(path, /*include_seq_qual=*/true);
	auto first = reader.read(2048, 4500);
	REQUIRE((first.read_ids == std::vector<std::string> {"q0", "q1"}));

	auto rest = reader.read(2048);
	REQUIRE((rest.read_ids == std::vector<std::string> {"q2", "q3", "q4", "q5", "q6", "q7", "q8", "q9"}));
	REQUIRE((rest.sequences.size() == 8));
	REQUIRE((rest.sequences[0] == std::string(SIZED_LENGTHS[2], 'A')));
	REQUIRE((reader.read(2048).size() == 0));
}

TEST_CASE("read_raw returns the record a limited read held back first", "[SAMReader][max_bytes]") {
	TempFileFixture fixture;
	auto path = "test_max_bytes_then_read_raw.sam";
	fixture.write_temp_sam(path, sized_records(SIZED_LENGTHS));

	miint::SAMReader reader(path, /*include_seq_qual=*/true);
	auto first = reader.read(2048, 4500);
	REQUIRE((first.read_ids == std::vector<std::string> {"q0", "q1"}));

	// read_raw overwrites the record buffer that holds q2, so it must hand q2 out before reading on.
	std::vector<std::string> rest;
	while (const bam1_t *aln = reader.read_raw()) {
		rest.emplace_back(bam_get_qname(aln));
	}
	INFO("read_raw returned " << rest.size() << " records, the first " << (rest.empty() ? "none" : rest.front()));
	REQUIRE((rest == std::vector<std::string> {"q2", "q3", "q4", "q5", "q6", "q7", "q8", "q9"}));
}

// Records with no CIGAR, bases, qualities or tags count their names alone. A 4-character name counts 8 bytes (with its
// NUL, 5, padded to 8), so under 8 bytes each is a chunk of its own; counting the name without its NUL would put the
// two in one chunk. A 2-character name counts 4 (with its NUL, 3, padded to 4): two fit under 8 bytes but not under 7,
// where counting the name without its padding (3 + 3) would put them in one chunk.
TEST_CASE("read with max_bytes counts a name with its NUL, padded to 4 bytes", "[SAMReader][max_bytes]") {
	TempFileFixture fixture;
	auto four_path = "test_max_bytes_name4.sam";
	fixture.write_temp_sam(four_path, {header_reference_line("g1", "1000"), "abcd\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n",
	                                   "efgh\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n"});
	auto two_path = "test_max_bytes_name2.sam";
	fixture.write_temp_sam(two_path, {header_reference_line("g1", "1000"), "ab\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n",
	                                  "cd\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n"});

	miint::SAMReader four(four_path);
	REQUIRE((four.read(2048, 8).size() == 1));
	REQUIRE((four.read(2048, 8).size() == 1));
	REQUIRE((four.read(2048, 8).size() == 0));

	miint::SAMReader two(two_path);
	REQUIRE((two.read(2048, 8).size() == 2));

	miint::SAMReader two_under_7(two_path);
	REQUIRE((two_under_7.read(2048, 7).size() == 1));
	REQUIRE((two_under_7.read(2048, 7).size() == 1));
}

// Two records whose only tag, XB, is an array of 1,000 bytes that read_alignments returns as no column. Each counts
// 1,016 bytes: 4 for its name, 4 for its CIGAR operation and 1,008 for the tag (2 for its name, 1 for its type, 1 for
// the element type, 4 for the count and 1,000 values). Under 2,000 bytes they are two chunks of one even without
// include_seq_qual; counting only the tags read_alignments returns would put both in one chunk.
TEST_CASE("read with max_bytes counts every tag, returned as a column or not", "[SAMReader][max_bytes]") {
	std::string values;
	for (int i = 0; i < 1000; i++) {
		values += ",7";
	}
	TempFileFixture fixture;
	auto path = "test_max_bytes_array_tag.sam";
	fixture.write_temp_sam(path, {header_reference_line("g1", "1000"),
	                              "q0\t0\tg1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tXB:B:C" + values + "\n",
	                              "q1\t0\tg1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tXB:B:C" + values + "\n"});

	miint::SAMReader reader(path, /*include_seq_qual=*/false);
	REQUIRE((reader.read(2048, 2000).size() == 1));
	REQUIRE((reader.read(2048, 2000).size() == 1));
	REQUIRE((reader.read(2048, 2000).size() == 0));
}

// Two records of 1,000 bases with no qualities (QUAL '*'), which read_alignments returns with an empty qual. Each
// counts 1,008 bytes: 4 for its name, 4 for its CIGAR operation and a byte a base, and nothing for the qualities it
// does not have. Under 2,100 bytes both fit one chunk, where counting a byte a base for the missing qualities (2,008
// each) would give chunks of one; under 1,500 each is a chunk of its own, where counting no bytes for the bases would
// put both in one.
TEST_CASE("read with max_bytes counts the bases of a record without qualities, and no qualities",
          "[SAMReader][max_bytes]") {
	const std::string bases(1000, 'A');
	TempFileFixture fixture;
	auto path = "test_max_bytes_no_qual.sam";
	fixture.write_temp_sam(path, {header_reference_line("g1", "100000"),
	                              "q0\t0\tg1\t1\t60\t1000M\t*\t0\t0\t" + bases + "\t*\n",
	                              "q1\t0\tg1\t1\t60\t1000M\t*\t0\t0\t" + bases + "\t*\n"});

	miint::SAMReader both(path, /*include_seq_qual=*/true);
	REQUIRE((both.read(2048, 2100).size() == 2));

	miint::SAMReader one_each(path, /*include_seq_qual=*/true);
	REQUIRE((one_each.read(2048, 1500).size() == 1));
	REQUIRE((one_each.read(2048, 1500).size() == 1));
	REQUIRE((one_each.read(2048, 1500).size() == 0));
}

// A caller of read_raw() that stops before a record it read, as read_sequences_sam does at its own byte limit, hands
// the record back so that the reader returns it next, from read_raw() or read(), and every record is read once.
TEST_CASE("hold_back hands the record read_raw returned to the next read_raw or read", "[SAMReader][max_bytes]") {
	TempFileFixture fixture;
	auto path = "test_hold_back.sam";
	fixture.write_temp_sam(path, sized_records(SIZED_LENGTHS));

	miint::SAMReader reader(path, /*include_seq_qual=*/true);
	REQUIRE((std::string(bam_get_qname(reader.read_raw())) == "q0"));
	reader.hold_back();
	REQUIRE((std::string(bam_get_qname(reader.read_raw())) == "q0"));
	REQUIRE((std::string(bam_get_qname(reader.read_raw())) == "q1"));
	reader.hold_back();

	auto rest = reader.read(2048);
	REQUIRE((rest.read_ids == std::vector<std::string> {"q1", "q2", "q3", "q4", "q5", "q6", "q7", "q8", "q9"}));
	REQUIRE((rest.sequences.size() == 9));
	REQUIRE((rest.sequences[0] == std::string(SIZED_LENGTHS[1], 'A')));
	REQUIRE((reader.read_raw() == nullptr));
}
