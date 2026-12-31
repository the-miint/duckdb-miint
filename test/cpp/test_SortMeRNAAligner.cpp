#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "Minimap2Aligner.hpp"
#include "SequenceReader.hpp"
#include "SortMeRNAAligner.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unistd.h>

// Test-local constants and helpers. All golden values below come from the
// native sortmerna CLI via tools/sortmerna_oracle.sh, not from the code under
// test; rerun the script if test inputs or the embedded sortmerna version
// change. Identity/coverage match native exactly at CLI's 1-decimal
// display precision; e_value is the only field we expect to differ (documented
// per-query Karlin-Altschul divergence in smr_api.h).
namespace {

// Path relative to the repo root (where tests are executed from). Same
// approach used by test_Minimap2Aligner.cpp.
const std::string kTestRef = "ext/sortmerna/test_data/test_ref.fasta";

// BLAST reports identity/coverage at 1-decimal precision. The library emits
// full precision from the same computation, so rounding the library value
// to one decimal must yield exactly the CLI value.
int64_t round_1dp(double v) {
	return static_cast<int64_t>(std::llround(v * 10.0));
}

// The one record of a FASTA file, read as read_fastx reads it.
miint::AlignmentSubject ReadSingleFasta(const std::string &path) {
	miint::SequenceReader reader(path);
	auto batch = reader.read(2);
	REQUIRE(batch.size() == 1);
	miint::AlignmentSubject subject;
	subject.read_id = batch.read_ids[0];
	subject.sequence = batch.sequences1[0];
	return subject;
}

// AB271211 16S rRNA read from ext/sortmerna/test_data/test_read.fasta (1487 nt).
constexpr const char *kAB271211 = "TCCAACGCGTTGGGAGCTCTCCCATATGGTCGACCTGCAGGCGGCCGCACTAGTGATTAGAGTTTGATCCTGGCTCAG"
                                  "GATGAACGCTGGCGGCGTGCCTAACACATGCAAGTCGAACGGGAATCTTCGGATTCTAGTGGCGGACGGGTGAGTAAC"
                                  "GCGTAAGAATCTAACTTCAGGACGGGGACAACAGTGGGAAACGACTGCTAATACCCGATGTGCCGCGAGGTGAAACCT"
                                  "AATTGGCCTGAAGAGGAGCTTGCGTCTGATTAGCTAGTTGGTGGGGTAAGAGCCTACCAAGGCGACGATCAGTAGCTG"
                                  "GTCTGAGAGGATGAGCAGCCACACTGGGACTGAGACACGGCCCAGACTCCTACGGGAGGCAGCAGTGGGGAATTTTCC"
                                  "GCAATGGGCGAAAGCCTGACGGAGCAACGCCGCGTGAGGGAGGAAGGTCTTTGGATTGTAAACCTCTTTTCTCAAGGA"
                                  "AGAAGTTCTGACGGTACTTGAGGAATCAGCCTCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGGGGAGGCAAGC"
                                  "GTTATCCGGAATTATTGGGCGTAAAGCGTCCGCAGGTGGTCAGCCAAGTCTGCCGTCAAATCAGGTTGCTTAACGACC"
                                  "TAAAGGCGGTGGAAACTGGCAGACTAGAGAGCAGTAGGGGTAGCAGGAATTCCCAGTGTAGCGGTGAAATGCGTAGAG"
                                  "ATTGGGAAGAACATCGGTGGCGAAAGCGTGCTACTGGGCTGTATCTGACACTCAGGGACGAAAGCTAGGGGAGCGAAA"
                                  "GGGATTAGATACCCCTGTAGTCCTAGCCGTAAACGATGGATACTAGGCGTGGCTTGTATCGACCCGAGCCGTGCCGAA"
                                  "GCTAACGCGTTAAGTATCCCGCCTGGGGAGTACGCACGCAAGTGTGAAACTCAAAGGAATTGACGGGGGCCCGCACAA"
                                  "GCGGTGGAGTATGTGGTTTAATTCGATGCAACGCGAAGAACCTTACCAAGACTTGACATGTCGCGAACCCTGGTGAAA"
                                  "GCTGGGGGTGCCTTCGGGAGCGCGAACACAGGTGGTGCATGGCTGTCGTCAGCTCGTGTCGTGAGATGTTGGGTTAAG"
                                  "TCCCGCAACGAGCGCAACCCTCGTTCTTAGTTGCCAGCATTAAGTTGGGGACTCTAAGGAGACTGCCGGTGACAAACC"
                                  "GGAGGAAGGTGGGGATGACGTCAAGTCAGCATGCCCCTTACGTCTTGGGCGACACACGTACTACAATGGTCGGGACAA"
                                  "AGGGCAGCGAACTTGCGAGAGCCAGCGAATCCCAGCAAACCCGGCCTCAGTTCAGATTGCAGGCTGCAACTCGCCTGC"
                                  "ATGAAGGAGGAATCGCTAGTAATCGCCGGTCAGCATACGGCGGTGAATTCGTTCCCGGGCCTTGTACACACCGCCCGT"
                                  "CACACCATGGAAGCTGGTCACGCCCGAAGTCATTACCTCAACCGCAAGGAGGGGGATGCCTAAGGCAGGGCTAGTGAC"
                                  "TGGGG";

constexpr const char *kAB271211_CIGAR = "57S57M2I12M2D4M2I29M1D11M2I3M2D11M1I7M1D13M5D4M3D9M2D3M7D1260M";

// Reverse-complement of kAB271211, generated with `tr ACGT TGCA | rev`.
constexpr const char *kAB271211_RC = "CCCCAGTCACTAGCCCTGCCTTAGGCATCCCCCTCCTTGCGGTTGAGGTAATGACTTCGGGCGTGACCAGCTTCCATG"
                                     "GTGTGACGGGCGGTGTGTACAAGGCCCGGGAACGAATTCACCGCCGTATGCTGACCGGCGATTACTAGCGATTCCTCC"
                                     "TTCATGCAGGCGAGTTGCAGCCTGCAATCTGAACTGAGGCCGGGTTTGCTGGGATTCGCTGGCTCTCGCAAGTTCGCT"
                                     "GCCCTTTGTCCCGACCATTGTAGTACGTGTGTCGCCCAAGACGTAAGGGGCATGCTGACTTGACGTCATCCCCACCTT"
                                     "CCTCCGGTTTGTCACCGGCAGTCTCCTTAGAGTCCCCAACTTAATGCTGGCAACTAAGAACGAGGGTTGCGCTCGTTG"
                                     "CGGGACTTAACCCAACATCTCACGACACGAGCTGACGACAGCCATGCACCACCTGTGTTCGCGCTCCCGAAGGCACCC"
                                     "CCAGCTTTCACCAGGGTTCGCGACATGTCAAGTCTTGGTAAGGTTCTTCGCGTTGCATCGAATTAAACCACATACTCC"
                                     "ACCGCTTGTGCGGGCCCCCGTCAATTCCTTTGAGTTTCACACTTGCGTGCGTACTCCCCAGGCGGGATACTTAACGCG"
                                     "TTAGCTTCGGCACGGCTCGGGTCGATACAAGCCACGCCTAGTATCCATCGTTTACGGCTAGGACTACAGGGGTATCTA"
                                     "ATCCCTTTCGCTCCCCTAGCTTTCGTCCCTGAGTGTCAGATACAGCCCAGTAGCACGCTTTCGCCACCGATGTTCTTC"
                                     "CCAATCTCTACGCATTTCACCGCTACACTGGGAATTCCTGCTACCCCTACTGCTCTCTAGTCTGCCAGTTTCCACCGC"
                                     "CTTTAGGTCGTTAAGCAACCTGATTTGACGGCAGACTTGGCTGACCACCTGCGGACGCTTTACGCCCAATAATTCCGG"
                                     "ATAACGCTTGCCTCCCCCGTATTACCGCGGCTGCTGGCACGGAGTTAGCCGAGGCTGATTCCTCAAGTACCGTCAGAA"
                                     "CTTCTTCCTTGAGAAAAGAGGTTTACAATCCAAAGACCTTCCTCCCTCACGCGGCGTTGCTCCGTCAGGCTTTCGCCC"
                                     "ATTGCGGAAAATTCCCCACTGCTGCCTCCCGTAGGAGTCTGGGCCGTGTCTCAGTCCCAGTGTGGCTGCTCATCCTCT"
                                     "CAGACCAGCTACTGATCGTCGCCTTGGTAGGCTCTTACCCCACCAACTAGCTAATCAGACGCAAGCTCCTCTTCAGGC"
                                     "CAATTAGGTTTCACCTCGCGGCACATCGGGTATTAGCAGTCGTTTCCCACTGTTGTCCCCGTCCTGAAGTTAGATTCT"
                                     "TACGCGTTACTCACCCGTCCGCCACTAGAATCCGAAGATTCCCGTTCGACTTGCATGTGTTAGGCACGCCGCCAGCGT"
                                     "TCATCCTGAGCCAGGATCAAACTCTAATCACTAGTGCGGCCGCCTGCAGGTCGACCATATGGGAGAGCTCCCAACGCG"
                                     "TTGGA";

} // namespace

TEST_CASE("SortMeRNAAligner constructs with a valid reference", "[sortmerna][wrapper]") {
	REQUIRE(std::filesystem::exists(kTestRef));
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	miint::SortMeRNAAligner aligner(cfg, {kTestRef});
	SUCCEED();
}

TEST_CASE("SortMeRNAAligner throws on missing reference", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	REQUIRE_THROWS_AS(miint::SortMeRNAAligner(cfg, {"/nonexistent/reference.fasta"}), std::runtime_error);
}

TEST_CASE("SortMeRNAAligner throws on empty ref_paths", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	REQUIRE_THROWS_AS(miint::SortMeRNAAligner(cfg, std::vector<std::string> {}), std::invalid_argument);
}

// The library holds one index per handle, built from one file. A second path
// must be refused: ignoring it would leave reads that match only it unaligned,
// with no error.
TEST_CASE("SortMeRNAAligner refuses more than one reference file", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	REQUIRE_THROWS_AS(miint::SortMeRNAAligner(cfg, std::vector<std::string> {kTestRef, kTestRef}), std::runtime_error);
}

// References given in memory (align_sortmerna's subject_table) must align
// exactly as the same sequences do from a FASTA file: every field, including
// e_value, which depends on the index's reference statistics.
TEST_CASE("SortMeRNAAligner in-memory references match the FASTA file", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	miint::SortMeRNAAligner from_file(cfg, {kTestRef});
	miint::SortMeRNAAligner from_memory(cfg, std::vector<miint::AlignmentSubject> {ReadSingleFasta(kTestRef)});

	miint::SortMeRNAQueryBatch queries;
	queries.read_ids = {"fwd", "rc"};
	queries.sequences = {kAB271211, kAB271211_RC};

	miint::SortMeRNAResultBatch a;
	miint::SortMeRNAResultBatch b;
	from_file.align(queries, a);
	from_memory.align(queries, b);

	REQUIRE(a.size() == 2);
	REQUIRE(b.size() == 2);
	for (size_t i = 0; i < 2; ++i) {
		REQUIRE(a.aligned[i] == 1); // not vacuous: both reads hit
		REQUIRE(a.read_ids[i] == b.read_ids[i]);
		REQUIRE(a.aligned[i] == b.aligned[i]);
		REQUIRE(a.strands[i] == b.strands[i]);
		REQUIRE(a.ref_names[i] == b.ref_names[i]);
		REQUIRE(a.ref_starts[i] == b.ref_starts[i]);
		REQUIRE(a.ref_ends[i] == b.ref_ends[i]);
		REQUIRE(a.cigars[i] == b.cigars[i]);
		REQUIRE(a.scores[i] == b.scores[i]);
		REQUIRE(a.edit_distances[i] == b.edit_distances[i]);
		REQUIRE(a.identities[i] == b.identities[i]);
		REQUIRE(a.coverages[i] == b.coverages[i]);
		REQUIRE(a.e_values[i] == b.e_values[i]);
	}
}

TEST_CASE("SortMeRNAAligner throws on empty in-memory references", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	REQUIRE_THROWS_AS(miint::SortMeRNAAligner(cfg, std::vector<miint::AlignmentSubject> {}), std::invalid_argument);
}

// The id becomes a FASTA header in the library's copy, where whitespace would
// cut it short and ref_name would no longer match the caller's id.
TEST_CASE("SortMeRNAAligner surfaces the library's reason for refusing a reference", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	auto ref = ReadSingleFasta(kTestRef);
	ref.read_id = "Unc 49508";
	REQUIRE_THROWS_WITH(miint::SortMeRNAAligner(cfg, std::vector<miint::AlignmentSubject> {ref}),
	                    Catch::Matchers::ContainsSubstring("whitespace"));
}

TEST_CASE("SortMeRNAAligner reports library version", "[sortmerna][wrapper]") {
	REQUIRE(miint::SortMeRNAAligner::version() == "8.0.1");
}

TEST_CASE("SortMeRNAAligner aligns single-end forward-strand read", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	miint::SortMeRNAAligner aligner(cfg, {kTestRef});

	miint::SortMeRNAQueryBatch queries;
	queries.read_ids.emplace_back("AB271211");
	queries.sequences.emplace_back(kAB271211);

	miint::SortMeRNAResultBatch out;
	aligner.align(queries, out);

	REQUIRE(out.size() == 1);
	REQUIRE(out.read_ids[0] == "AB271211");
	REQUIRE(out.aligned[0] == 1);
	REQUIRE(out.strands[0] == 1); // forward (SAM FLAG=0 → no 0x10 bit)
	REQUIRE(out.ref_names[0] == "Unc49508");
	REQUIRE(out.ref_starts[0] == 1);
	REQUIRE(out.ref_ends[0] == 1446);
	REQUIRE(out.cigars[0] == kAB271211_CIGAR);
	REQUIRE(out.scores[0] == 2430);       // SAM AS tag
	REQUIRE(out.edit_distances[0] == 94); // SAM NM tag
	REQUIRE(round_1dp(out.identities[0]) == 935);
	REQUIRE(round_1dp(out.coverages[0]) == 962);
	REQUIRE(out.segment_indices[0] == 0);
}

TEST_CASE("SortMeRNAAligner paired-end emits two rows per input with segment_idx 0/1", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	cfg.paired = true;
	miint::SortMeRNAAligner aligner(cfg, {kTestRef});

	miint::SortMeRNAQueryBatch queries;
	queries.read_ids.emplace_back("AB271211");
	queries.sequences.emplace_back(kAB271211);
	queries.sequences2.emplace_back(kAB271211_RC);

	miint::SortMeRNAResultBatch out;
	aligner.align(queries, out);

	REQUIRE(out.size() == 2);

	// Forward segment
	REQUIRE(out.read_ids[0] == "AB271211");
	REQUIRE(out.segment_indices[0] == 0);
	REQUIRE(out.aligned[0] == 1);
	REQUIRE(out.strands[0] == 1);
	REQUIRE(out.ref_names[0] == "Unc49508");
	REQUIRE(out.ref_starts[0] == 1);
	REQUIRE(out.ref_ends[0] == 1446);
	REQUIRE(out.cigars[0] == kAB271211_CIGAR);
	REQUIRE(out.scores[0] == 2430);
	REQUIRE(out.edit_distances[0] == 94);
	REQUIRE(round_1dp(out.identities[0]) == 935);
	REQUIRE(round_1dp(out.coverages[0]) == 962);

	// Reverse segment maps to same input row
	REQUIRE(out.read_ids[1] == "AB271211");
	REQUIRE(out.segment_indices[1] == 1);
	REQUIRE(out.aligned[1] == 1);
	REQUIRE(out.strands[1] == 0);
	REQUIRE(out.ref_names[1] == "Unc49508");
	REQUIRE(out.ref_starts[1] == 1);
	REQUIRE(out.ref_ends[1] == 1446);
	REQUIRE(out.cigars[1] == kAB271211_CIGAR);
	REQUIRE(out.scores[1] == 2430);
	REQUIRE(out.edit_distances[1] == 94);
	REQUIRE(round_1dp(out.identities[1]) == 935);
	REQUIRE(round_1dp(out.coverages[1]) == 962);
}

TEST_CASE("SortMeRNAAligner rejects malformed query batch shapes", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	miint::SortMeRNAAligner aligner(cfg, {kTestRef});
	miint::SortMeRNAResultBatch out;

	// read_ids / sequences size mismatch.
	{
		miint::SortMeRNAQueryBatch q;
		q.read_ids = {"a", "b"};
		q.sequences = {kAB271211};
		REQUIRE_THROWS_AS(aligner.align(q, out), std::invalid_argument);
	}
	// sequences2 present but different size from sequences.
	{
		miint::SortMeRNAQueryBatch q;
		q.read_ids = {"a"};
		q.sequences = {kAB271211};
		q.sequences2 = {kAB271211_RC, kAB271211_RC};
		REQUIRE_THROWS_AS(aligner.align(q, out), std::invalid_argument);
	}
}

TEST_CASE("SortMeRNAAligner rejects single-end batch on paired aligner", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	cfg.paired = true;
	miint::SortMeRNAAligner aligner(cfg, {kTestRef});

	miint::SortMeRNAQueryBatch queries;
	queries.read_ids.emplace_back("AB271211");
	queries.sequences.emplace_back(kAB271211);
	// No sequences2 — queries.is_paired() == false, mismatches aligner config.
	miint::SortMeRNAResultBatch out;
	REQUIRE_THROWS_AS(aligner.align(queries, out), std::invalid_argument);
}

TEST_CASE("SortMeRNAAligner rejects paired batch on single-end aligner", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	cfg.paired = false;
	miint::SortMeRNAAligner aligner(cfg, {kTestRef});

	miint::SortMeRNAQueryBatch queries;
	queries.read_ids.emplace_back("AB271211");
	queries.sequences.emplace_back(kAB271211);
	queries.sequences2.emplace_back(kAB271211_RC);
	miint::SortMeRNAResultBatch out;
	REQUIRE_THROWS_AS(aligner.align(queries, out), std::invalid_argument);
}

TEST_CASE("SortMeRNAAligner aligns reverse-complement read as strand=0", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	miint::SortMeRNAAligner aligner(cfg, {kTestRef});

	miint::SortMeRNAQueryBatch queries;
	queries.read_ids.emplace_back("AB271211_rc");
	queries.sequences.emplace_back(kAB271211_RC);

	miint::SortMeRNAResultBatch out;
	aligner.align(queries, out);

	REQUIRE(out.size() == 1);
	REQUIRE(out.aligned[0] == 1);
	REQUIRE(out.strands[0] == 0); // reverse-complement (SAM FLAG=16 → 0x10 bit set)
	REQUIRE(out.ref_names[0] == "Unc49508");
	REQUIRE(out.ref_starts[0] == 1);
	REQUIRE(out.ref_ends[0] == 1446);
	REQUIRE(out.cigars[0] == kAB271211_CIGAR);
	REQUIRE(out.scores[0] == 2430);
	REQUIRE(out.edit_distances[0] == 94);
	REQUIRE(round_1dp(out.identities[0]) == 935);
	REQUIRE(round_1dp(out.coverages[0]) == 962);
}

TEST_CASE("SortMeRNAAligner empty query batch is rejected", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	miint::SortMeRNAAligner aligner(cfg, {kTestRef});

	miint::SortMeRNAQueryBatch queries;
	miint::SortMeRNAResultBatch out;
	REQUIRE_THROWS_AS(aligner.align(queries, out), std::invalid_argument);
}

TEST_CASE("SortMeRNAAligner batch-split invariance: 1x6 == 3x2", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	miint::SortMeRNAAligner aligner(cfg, {kTestRef});

	// 6 copies of AB271211 — all strong hits, no threshold ambiguity.
	std::vector<std::string> ids = {"r0", "r1", "r2", "r3", "r4", "r5"};
	std::vector<std::string> seqs(6, kAB271211);

	// Monolithic: one batch of 6.
	miint::SortMeRNAResultBatch mono;
	{
		miint::SortMeRNAQueryBatch q;
		q.read_ids = ids;
		q.sequences = seqs;
		aligner.align(q, mono);
	}

	// Split: three batches of 2.
	miint::SortMeRNAResultBatch split;
	for (int i = 0; i < 3; ++i) {
		miint::SortMeRNAQueryBatch q;
		q.read_ids = {ids[2 * i], ids[2 * i + 1]};
		q.sequences = {seqs[2 * i], seqs[2 * i + 1]};
		aligner.align(q, split);
	}

	REQUIRE(mono.size() == 6);
	REQUIRE(split.size() == 6);

	// Every field byte-identical across monolithic vs split. The streaming
	// API is documented to guarantee batch-split invariance for identity,
	// coverage, score, edit_distance, CIGAR, ref coords — and by extension
	// for e_value (per-query Karlin-Altschul, n_read-local).
	for (size_t i = 0; i < 6; ++i) {
		REQUIRE(mono.read_ids[i] == split.read_ids[i]);
		REQUIRE(mono.aligned[i] == split.aligned[i]);
		REQUIRE(mono.strands[i] == split.strands[i]);
		REQUIRE(mono.ref_names[i] == split.ref_names[i]);
		REQUIRE(mono.ref_starts[i] == split.ref_starts[i]);
		REQUIRE(mono.ref_ends[i] == split.ref_ends[i]);
		REQUIRE(mono.cigars[i] == split.cigars[i]);
		REQUIRE(mono.scores[i] == split.scores[i]);
		REQUIRE(mono.edit_distances[i] == split.edit_distances[i]);
		REQUIRE(mono.identities[i] == split.identities[i]);
		REQUIRE(mono.coverages[i] == split.coverages[i]);
		REQUIRE(mono.e_values[i] == split.e_values[i]);
	}
}

TEST_CASE("SortMeRNAAligner produces identical results at num_threads 1 and 8", "[sortmerna][wrapper]") {
	// 12 AB271211 copies — enough work to exercise sortmerna's internal pool.
	std::vector<std::string> ids;
	std::vector<std::string> seqs;
	for (int i = 0; i < 12; ++i) {
		ids.push_back("r" + std::to_string(i));
		seqs.push_back(kAB271211);
	}

	auto run = [&](int32_t nthreads) {
		miint::SortMeRNAConfig cfg;
		cfg.num_threads = nthreads;
		miint::SortMeRNAAligner aligner(cfg, {kTestRef});
		miint::SortMeRNAQueryBatch q;
		q.read_ids = ids;
		q.sequences = seqs;
		miint::SortMeRNAResultBatch out;
		aligner.align(q, out);
		return out;
	};

	auto t1 = run(1);
	auto t8 = run(8);

	REQUIRE(t1.size() == 12);
	REQUIRE(t8.size() == 12);
	for (size_t i = 0; i < 12; ++i) {
		REQUIRE(t1.read_ids[i] == t8.read_ids[i]);
		REQUIRE(t1.aligned[i] == t8.aligned[i]);
		REQUIRE(t1.strands[i] == t8.strands[i]);
		REQUIRE(t1.ref_names[i] == t8.ref_names[i]);
		REQUIRE(t1.ref_starts[i] == t8.ref_starts[i]);
		REQUIRE(t1.ref_ends[i] == t8.ref_ends[i]);
		REQUIRE(t1.cigars[i] == t8.cigars[i]);
		REQUIRE(t1.scores[i] == t8.scores[i]);
		REQUIRE(t1.edit_distances[i] == t8.edit_distances[i]);
		REQUIRE(t1.identities[i] == t8.identities[i]);
		REQUIRE(t1.coverages[i] == t8.coverages[i]);
		// Per-query Karlin-Altschul form is deterministic at read level;
		// thread count must not perturb it.
		REQUIRE(t1.e_values[i] == t8.e_values[i]);
	}
}

TEST_CASE("SortMeRNAAligner appends to existing output batch", "[sortmerna][wrapper]") {
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	miint::SortMeRNAAligner aligner(cfg, {kTestRef});

	miint::SortMeRNAResultBatch out;
	for (int i = 0; i < 3; ++i) {
		miint::SortMeRNAQueryBatch q;
		q.read_ids.emplace_back("AB271211_" + std::to_string(i));
		q.sequences.emplace_back(kAB271211);
		aligner.align(q, out);
	}
	REQUIRE(out.size() == 3);
	REQUIRE(out.read_ids[0] == "AB271211_0");
	REQUIRE(out.read_ids[1] == "AB271211_1");
	REQUIRE(out.read_ids[2] == "AB271211_2");
}

// The library's in-memory path reports every hit and leaves the e-value
// threshold to its caller. A hit above the threshold must come back exactly as
// a read with no hit does, or filtered reads would look like partial hits.
TEST_CASE("SortMeRNAAligner evalue reports hits above it as unaligned", "[sortmerna][wrapper]") {
	// Shorter pieces of AB271211 score lower, so their e-values are larger.
	const std::string ab(kAB271211);
	miint::SortMeRNAQueryBatch q;
	for (size_t len : {200, 40, 32}) {
		q.read_ids.push_back("len" + std::to_string(len));
		q.sequences.push_back(ab.substr(299, len));
	}
	q.read_ids.emplace_back("polyA");
	q.sequences.emplace_back(60, 'A');

	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	miint::SortMeRNAResultBatch all;
	miint::SortMeRNAAligner(cfg, {kTestRef}).align(q, all);
	REQUIRE(all.aligned == std::vector<int32_t> {1, 1, 1, 0});
	REQUIRE(all.e_values[0] < all.e_values[1]);
	REQUIRE(all.e_values[1] < all.e_values[2]);

	// Inclusive: len40's own e-value keeps it.
	cfg.evalue = all.e_values[1];
	miint::SortMeRNAResultBatch kept;
	miint::SortMeRNAAligner(cfg, {kTestRef}).align(q, kept);
	REQUIRE(kept.aligned == std::vector<int32_t> {1, 1, 0, 0});
	for (size_t i = 0; i < 2; ++i) {
		REQUIRE(kept.cigars[i] == all.cigars[i]);
		REQUIRE(kept.scores[i] == all.scores[i]);
		REQUIRE(kept.e_values[i] == all.e_values[i]);
	}
	auto row = [&kept](size_t i) {
		return std::make_tuple(kept.aligned[i], kept.strands[i], kept.ref_names[i], kept.ref_starts[i],
		                       kept.ref_ends[i], kept.cigars[i], kept.scores[i], kept.e_values[i], kept.identities[i],
		                       kept.coverages[i], kept.edit_distances[i], kept.segment_indices[i]);
	};
	REQUIRE(row(2) == row(3)); // len32 reads as polyA, which has no hit
}

// --- A prebuilt index, loaded read-only (SortMeRNAConfig::index_dir) ---

namespace {

namespace fs = std::filesystem;

const std::string kGgRef = "ext/sortmerna/test_data/gg_13_8_ref_set.fasta";
const std::string kGgReads = "ext/sortmerna/test_data/set2_environmental_study_550_amplicon.fasta";

// A fresh empty directory, removed with its contents on destruction. Its
// permissions are restored first, so a test may make it read-only.
struct ScratchDir {
	fs::path path;
	explicit ScratchDir(const std::string &tag) {
		path = fs::temp_directory_path() / ("miint-smr-" + tag + "-" + std::to_string(::getpid()));
		fs::remove_all(path);
		fs::create_directories(path);
	}
	~ScratchDir() {
		std::error_code ec;
		fs::permissions(path, fs::perms::owner_all, fs::perm_options::add, ec);
		for (auto &e : fs::recursive_directory_iterator(path, ec)) {
			fs::permissions(e.path(), fs::perms::owner_all, fs::perm_options::add, ec);
		}
		fs::remove_all(path, ec);
	}
};

// Every entry under dir with its size and modification time.
std::vector<std::tuple<std::string, uintmax_t, fs::file_time_type>> Snapshot(const fs::path &dir) {
	std::vector<std::tuple<std::string, uintmax_t, fs::file_time_type>> out;
	for (auto &e : fs::recursive_directory_iterator(dir)) {
		out.emplace_back(e.path().string(), e.is_regular_file() ? e.file_size() : 0, e.last_write_time());
	}
	std::sort(out.begin(), out.end());
	return out;
}

// The one file in an index directory whose name ends with suffix.
fs::path IndexFile(const fs::path &dir, const std::string &suffix) {
	std::vector<fs::path> found;
	for (auto &e : fs::directory_iterator(dir)) {
		const auto name = e.path().filename().string();
		if (name.size() > suffix.size() && name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0) {
			found.push_back(e.path());
		}
	}
	REQUIRE(found.size() == 1);
	return found[0];
}

miint::SortMeRNAQueryBatch ReadQueries(const std::string &path, size_t n) {
	miint::SequenceReader reader(path);
	auto batch = reader.read(n);
	miint::SortMeRNAQueryBatch q;
	for (size_t i = 0; i < batch.size(); ++i) {
		q.read_ids.push_back(batch.read_ids[i]);
		q.sequences.push_back(batch.sequences1[i]);
	}
	return q;
}

void RequireSameResults(const miint::SortMeRNAResultBatch &a, const miint::SortMeRNAResultBatch &b) {
	REQUIRE(a.size() == b.size());
	REQUIRE(a.read_ids == b.read_ids);
	REQUIRE(a.aligned == b.aligned);
	REQUIRE(a.strands == b.strands);
	REQUIRE(a.ref_names == b.ref_names);
	REQUIRE(a.ref_starts == b.ref_starts);
	REQUIRE(a.ref_ends == b.ref_ends);
	REQUIRE(a.cigars == b.cigars);
	REQUIRE(a.scores == b.scores);
	REQUIRE(a.e_values == b.e_values);
	REQUIRE(a.identities == b.identities);
	REQUIRE(a.coverages == b.coverages);
	REQUIRE(a.edit_distances == b.edit_distances);
	REQUIRE(a.segment_indices == b.segment_indices);
}

// Sets an environment variable for the scope, restoring it after.
struct ScopedEnv {
	std::string name;
	std::string old;
	bool had;
	ScopedEnv(const char *n, const std::string &value) : name(n) {
		const char *v = std::getenv(n);
		had = v != nullptr;
		old = had ? v : "";
		::setenv(n, value.c_str(), 1);
	}
	~ScopedEnv() {
		if (had) {
			::setenv(name.c_str(), old.c_str(), 1);
		} else {
			::unsetenv(name.c_str());
		}
	}
};

} // namespace

// An index built once and shared, possibly on a read-only filesystem, by many
// concurrent calls: a call must align exactly as one that builds its own
// index, and write nothing at all — not in the index directory, not in TMPDIR,
// not in the working directory.
TEST_CASE("SortMeRNAAligner with a prebuilt index aligns identically and writes nothing",
          "[sortmerna][wrapper][index]") {
	const auto ref = fs::absolute(kGgRef).string();
	auto queries = ReadQueries(kGgReads, 3000);
	REQUIRE(queries.size() == 3000);

	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 4;
	miint::SortMeRNAResultBatch built_per_call;
	{
		miint::SortMeRNAAligner aligner(cfg, {ref});
		aligner.align(queries, built_per_call);
	}

	ScratchDir index("index");
	miint::SortMeRNAAligner::build_index(cfg, ref, index.path.string());
	for (const char *sfx : {".kmer_0.dat", ".bursttrie_0.dat", ".pos_0.dat", ".stats", ".idx_stats.yaml"}) {
		REQUIRE(fs::is_regular_file(IndexFile(index.path, sfx)));
	}
	// The directory holds its own copy of the reference.
	const auto copy = index.path / miint::SortMeRNAAligner::kIndexReferenceName;
	REQUIRE(miint::SortMeRNAAligner::index_reference(index.path.string()) == copy.generic_string());
	REQUIRE(fs::file_size(copy) == fs::file_size(ref));
	const auto before = Snapshot(index.path);
	REQUIRE(before.size() == 6);

	ScratchDir tmp("tmp");
	ScratchDir cwd("cwd");
	const auto old_cwd = fs::current_path();
	fs::permissions(index.path, fs::perms::owner_read | fs::perms::owner_exec, fs::perm_options::replace);

	miint::SortMeRNAResultBatch from_index;
	{
		ScopedEnv tmpdir("TMPDIR", tmp.path.string());
		fs::current_path(cwd.path);
		cfg.index_dir = index.path.string();
		try {
			miint::SortMeRNAAligner aligner(cfg);
			// Two batches: results of one must not carry over to the next.
			aligner.align(queries, from_index);
			miint::SortMeRNAResultBatch again;
			aligner.align(queries, again);
			RequireSameResults(from_index, again);
		} catch (...) {
			fs::current_path(old_cwd);
			throw;
		}
		fs::current_path(old_cwd);
	}

	RequireSameResults(built_per_call, from_index);
	REQUIRE(std::count(from_index.aligned.begin(), from_index.aligned.end(), 1) > 0);
	REQUIRE(Snapshot(index.path) == before);
	REQUIRE(fs::is_empty(tmp.path));
	REQUIRE(fs::is_empty(cwd.path));
}

TEST_CASE("SortMeRNAAligner index directory can be copied, and a rebuild writes the same bytes",
          "[sortmerna][wrapper][index]") {
	auto queries = ReadQueries(kGgReads, 500);
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;
	ScratchDir root("copy");
	const auto built = root.path / "built";
	miint::SortMeRNAAligner::build_index(cfg, fs::absolute(kGgRef).string(), built.string());

	auto contents = [](const fs::path &dir) {
		std::map<std::string, std::string> out;
		for (const auto &e : fs::directory_iterator(dir)) {
			std::ifstream in(e.path(), std::ios::binary);
			out[e.path().filename().string()] = std::string(std::istreambuf_iterator<char>(in), {});
		}
		return out;
	};
	const auto first = contents(built);

	const auto copied = root.path / "elsewhere" / "copied";
	fs::create_directories(copied.parent_path());
	fs::copy(built, copied, fs::copy_options::recursive);
	miint::SortMeRNAResultBatch from_built;
	miint::SortMeRNAResultBatch from_copy;
	cfg.index_dir = built.string();
	miint::SortMeRNAAligner(cfg).align(queries, from_built);
	cfg.index_dir = copied.string();
	miint::SortMeRNAAligner(cfg).align(queries, from_copy);
	RequireSameResults(from_built, from_copy);
	REQUIRE(std::count(from_copy.aligned.begin(), from_copy.aligned.end(), 1) > 0);

	cfg.index_dir.clear();
	fs::remove_all(built);
	miint::SortMeRNAAligner::build_index(cfg, fs::absolute(kGgRef).string(), built.string());
	REQUIRE(contents(built) == first);

	// The copy has a fixed name, so the source file's name does not reach the index.
	const auto renamed = root.path / "renamed.fa";
	fs::copy_file(kGgRef, renamed);
	fs::remove_all(built);
	miint::SortMeRNAAligner::build_index(cfg, renamed.string(), built.string());
	REQUIRE(contents(built) == first);
}

TEST_CASE("SortMeRNAAligner refuses a missing, incomplete or mismatched prebuilt index",
          "[sortmerna][wrapper][index]") {
	ScratchDir index("bad-index");
	miint::SortMeRNAConfig cfg;
	cfg.num_threads = 1;

	SECTION("an empty directory") {
		cfg.index_dir = index.path.string();
		REQUIRE_THROWS_WITH(miint::SortMeRNAAligner(cfg),
		                    Catch::Matchers::ContainsSubstring("holds no reference.fasta"));
		REQUIRE(fs::is_empty(index.path));
	}

	SECTION("not a directory") {
		cfg.index_dir = (index.path / "nope").string();
		REQUIRE_THROWS_WITH(miint::SortMeRNAAligner(cfg), Catch::Matchers::ContainsSubstring("is not a directory"));
	}

	SECTION("the reference missing") {
		miint::SortMeRNAAligner::build_index(cfg, kTestRef, index.path.string());
		fs::rename(index.path / miint::SortMeRNAAligner::kIndexReferenceName, index.path / "test_ref.fasta");
		cfg.index_dir = index.path.string();
		REQUIRE_THROWS_WITH(miint::SortMeRNAAligner(cfg),
		                    Catch::Matchers::ContainsSubstring("holds no reference.fasta"));
	}

	SECTION("an index file missing") {
		miint::SortMeRNAAligner::build_index(cfg, kTestRef, index.path.string());
		fs::remove(IndexFile(index.path, ".pos_0.dat"));
		cfg.index_dir = index.path.string();
		REQUIRE_THROWS_WITH(miint::SortMeRNAAligner(cfg), Catch::Matchers::ContainsSubstring("is missing or empty"));
	}

	// The .stats check guards against a reference changed in place.
	SECTION("a reference of another size") {
		miint::SortMeRNAAligner::build_index(cfg, kTestRef, index.path.string());
		std::ofstream(index.path / miint::SortMeRNAAligner::kIndexReferenceName, std::ios::app) << "acgt\n";
		cfg.index_dir = index.path.string();
		REQUIRE_THROWS_WITH(miint::SortMeRNAAligner(cfg),
		                    Catch::Matchers::ContainsSubstring("was built from a 1585-byte reference"));
	}

	SECTION("another seed_win_len") {
		cfg.seed_win_len = 16;
		miint::SortMeRNAAligner::build_index(cfg, kTestRef, index.path.string());
		cfg.seed_win_len = 18;
		cfg.index_dir = index.path.string();
		REQUIRE_THROWS_WITH(miint::SortMeRNAAligner(cfg),
		                    Catch::Matchers::ContainsSubstring("seed_win_len 16, not 18"));
	}

	SECTION("a directory that is not empty is not built into") {
		miint::SortMeRNAAligner::build_index(cfg, kTestRef, index.path.string());
		const auto before = Snapshot(index.path);
		REQUIRE_THROWS_WITH(miint::SortMeRNAAligner::build_index(cfg, kTestRef, index.path.string()),
		                    Catch::Matchers::ContainsSubstring("is not empty"));
		REQUIRE_THROWS_WITH(miint::SortMeRNAAligner::build_index(cfg, kGgRef, index.path.string()),
		                    Catch::Matchers::ContainsSubstring("is not empty"));
		REQUIRE(Snapshot(index.path) == before);
	}

	// Only reference.fasta is the reference: a second FASTA, a hidden file or a
	// subdirectory beside it is ignored, so the directory loads as built.
	SECTION("other files in the directory are ignored") {
		miint::SortMeRNAAligner::build_index(cfg, kTestRef, index.path.string());
		fs::copy_file(kGgRef, index.path / "other.fasta");
		std::ofstream(index.path / ".DS_Store") << "x";
		fs::create_directory(index.path / "lost+found");
		REQUIRE(miint::SortMeRNAAligner::index_reference(index.path.string()) ==
		        (index.path / miint::SortMeRNAAligner::kIndexReferenceName).generic_string());
		cfg.index_dir = index.path.string();
		miint::SortMeRNAAligner aligner(cfg);
	}

	SECTION("a failed build removes the directory it created") {
		const auto empty_ref = index.path / "empty.fasta";
		std::ofstream(empty_ref).close();
		const auto target = index.path / "new";
		REQUIRE_THROWS(miint::SortMeRNAAligner::build_index(cfg, empty_ref.string(), target.string()));
		REQUIRE_FALSE(fs::exists(target));
	}

	SECTION("ref_paths and an index are exclusive") {
		miint::SortMeRNAAligner::build_index(cfg, kTestRef, index.path.string());
		cfg.index_dir = index.path.string();
		REQUIRE_THROWS_WITH(miint::SortMeRNAAligner(cfg, std::vector<std::string> {kTestRef}),
		                    Catch::Matchers::ContainsSubstring("holds its own reference"));
	}

	SECTION("in-memory references cannot use an index") {
		cfg.index_dir = index.path.string();
		REQUIRE_THROWS_WITH(
		    miint::SortMeRNAAligner(cfg, std::vector<miint::AlignmentSubject> {ReadSingleFasta(kTestRef)}),
		    Catch::Matchers::ContainsSubstring("does not take index_dir"));
	}
}
