#include "../../src/include/deblur.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <fstream>
#include <random>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// Helper: parse FASTA with ;size=N; annotation into DeblurSequence vector
// ---------------------------------------------------------------------------
static std::vector<miint::DeblurSequence> load_test_fasta(const std::string &path) {
	std::ifstream in(path);
	REQUIRE(in.good());

	std::vector<miint::DeblurSequence> seqs;
	std::string label;
	std::string seq_buf;

	auto flush = [&]() {
		if (label.empty()) {
			return;
		}
		// Parse size=N from label
		std::regex size_re(R"(size=(\d+))");
		std::smatch m;
		REQUIRE(std::regex_search(label, m, size_re));
		double freq = std::stod(m[1].str());

		// Strip label to just the ID part (before first ;)
		std::string id = label.substr(0, label.find(';'));

		seqs.push_back({id, seq_buf, freq});
		label.clear();
		seq_buf.clear();
	};

	std::string line;
	while (std::getline(in, line)) {
		if (line.empty()) {
			continue;
		}
		if (line[0] == '>') {
			flush();
			label = line.substr(1); // strip '>'
		} else {
			seq_buf += line;
		}
	}
	flush();
	return seqs;
}

// ---------------------------------------------------------------------------
// Cycle 1: compute_distance_hamming
// ---------------------------------------------------------------------------

TEST_CASE("compute_distance_hamming - identical sequences", "[deblur]") {
	std::string a = "ACGTACGT";
	auto result = miint::compute_distance_hamming(a.c_str(), a.c_str(), a.size());
	REQUIRE(result.hamming_distance == 0);
	REQUIRE(result.num_indels == 0);
	REQUIRE(result.num_substitutions == 0);
}

TEST_CASE("compute_distance_hamming - one substitution", "[deblur]") {
	std::string a = "ACGTACGT";
	std::string b = "ACGAACGT";
	auto result = miint::compute_distance_hamming(a.c_str(), b.c_str(), a.size());
	REQUIRE(result.hamming_distance == 1);
	REQUIRE(result.num_indels == 0);
	REQUIRE(result.num_substitutions == 1);
}

TEST_CASE("compute_distance_hamming - multiple substitutions", "[deblur]") {
	std::string a = "ACGTACGT";
	std::string b = "TCGAACGA";
	// diffs at pos 0 (A/T), 3 (T/A), 7 (T/A) = 3
	auto result = miint::compute_distance_hamming(a.c_str(), b.c_str(), a.size());
	REQUIRE(result.hamming_distance == 3);
	REQUIRE(result.num_indels == 0);
	REQUIRE(result.num_substitutions == 3);
}

TEST_CASE("compute_distance_hamming - internal gap (indel)", "[deblur]") {
	// seq_a has a gap at position 3, seq_b has a base there
	std::string a = "ACG-ACGT";
	std::string b = "ACGTACGT";
	// Full hamming: pos 3 differs ('-' vs 'T') = 1
	auto result = miint::compute_distance_hamming(a.c_str(), b.c_str(), a.size());
	REQUIRE(result.hamming_distance == 1);
	REQUIRE(result.num_indels == 1);
	REQUIRE(result.num_substitutions == 0);
}

TEST_CASE("compute_distance_hamming - trailing gap trimming", "[deblur]") {
	// seq_a is shorter (unaligned 4bp), seq_b is full 8bp
	// Trailing gaps in seq_a should be trimmed for indel/sub counting
	std::string a = "ACGT----";
	std::string b = "ACGTACGT";
	// Full hamming: positions 4-7 differ = 4
	// Trimmed region (min(4,8)=4): "ACGT" vs "ACGT" = 0 diffs, 0 indels
	// Since num_indels==0, Python uses full hamming: num_substitutions = 4 - 0 = 4
	// (In practice this case is prevented by deblur's equal-unaligned-length validation)
	auto result = miint::compute_distance_hamming(a.c_str(), b.c_str(), a.size());
	REQUIRE(result.hamming_distance == 4);
	REQUIRE(result.num_indels == 0);
	REQUIRE(result.num_substitutions == 4);
}

TEST_CASE("compute_distance_hamming - gap + substitution", "[deblur]") {
	std::string a = "AC-TACGT";
	std::string b = "ACGTACGA";
	// Full hamming: pos 2 ('-' vs 'G'), pos 7 ('T' vs 'A') = 2
	// Both have no trailing gaps, trim_len = 8
	// Indels: pos 2 (one is gap) = 1
	// num_subs = 2 - 1 = 1
	auto result = miint::compute_distance_hamming(a.c_str(), b.c_str(), a.size());
	REQUIRE(result.hamming_distance == 2);
	REQUIRE(result.num_indels == 1);
	REQUIRE(result.num_substitutions == 1);
}

TEST_CASE("compute_distance_hamming - both have trailing gaps", "[deblur]") {
	std::string a = "ACGT----";
	std::string b = "ACGA----";
	// Full hamming: pos 3 (T vs A) = 1
	// Trimmed to min(4,4) = 4: "ACGT" vs "ACGA" = 1 diff, no gaps
	auto result = miint::compute_distance_hamming(a.c_str(), b.c_str(), a.size());
	REQUIRE(result.hamming_distance == 1);
	REQUIRE(result.num_indels == 0);
	REQUIRE(result.num_substitutions == 1);
}

TEST_CASE("compute_distance_hamming - TEST_SEQS_1 E.Coli vs Error", "[deblur]") {
	// These are uppercased 149bp sequences from TEST_SEQS_1, differing at pos 0 (T vs A)
	std::string ecoli = "TACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGT"
	                    "TAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTT"
	                    "GAGTCTCGTAGAGGGGGGCAGAATTCCAG";
	std::string error_seq = "AACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGT"
	                        "TAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTT"
	                        "GAGTCTCGTAGAGGGGGGCAGAATTCCAG";
	REQUIRE(ecoli.size() == 149);
	REQUIRE(error_seq.size() == 149);
	auto result = miint::compute_distance_hamming(ecoli.c_str(), error_seq.c_str(), ecoli.size());
	REQUIRE(result.hamming_distance == 1);
	REQUIRE(result.num_indels == 0);
	REQUIRE(result.num_substitutions == 1);
}

// ---------------------------------------------------------------------------
// Cycle 2: get_default_error_profile + deblur core
// ---------------------------------------------------------------------------

TEST_CASE("get_default_error_profile", "[deblur]") {
	auto profile = miint::get_default_error_profile();
	REQUIRE(profile.size() == 12);
	REQUIRE(profile[0] == 1.0);
	REQUIRE(profile[1] == 0.06);
	REQUIRE(profile[2] == 0.02);
	REQUIRE(profile[11] == 0.0005);
}

TEST_CASE("deblur - empty input", "[deblur]") {
	auto results = miint::deblur({});
	REQUIRE(results.empty());
}

TEST_CASE("deblur - single sequence passes through", "[deblur]") {
	std::vector<miint::DeblurSequence> seqs = {
	    {"only", "ACGTACGT", 100.0},
	};
	auto results = miint::deblur(std::move(seqs));
	REQUIRE(results.size() == 1);
	REQUIRE(results[0].label == "only");
	REQUIRE(results[0].abundance == 100);
	REQUIRE(results[0].sequence == "ACGTACGT");
}

TEST_CASE("deblur - TEST_SEQS_1 toy example", "[deblur]") {
	// E.Coli (size=1000) + Error (size=3), 149bp no gaps
	// Python deblur returns only E.Coli with abundance 1000
	std::vector<miint::DeblurSequence> seqs = {
	    {"E.Coli",
	     "TACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGT"
	     "TAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTT"
	     "GAGTCTCGTAGAGGGGGGCAGAATTCCAG",
	     1000.0},
	    {"Error",
	     "AACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGT"
	     "TAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTT"
	     "GAGTCTCGTAGAGGGGGGCAGAATTCCAG",
	     3.0},
	};
	auto results = miint::deblur(std::move(seqs));
	REQUIRE(results.size() == 1);
	REQUIRE(results[0].label == "E.Coli");
	REQUIRE(results[0].abundance == 1000);
	// Output should have no gaps
	REQUIRE(results[0].sequence.find('-') == std::string::npos);
}

TEST_CASE("deblur - uppercases input (TEST_SEQS_1 lowercase)", "[deblur]") {
	// Same as TEST_SEQS_1 but lowercase, matching the original FASTA
	std::vector<miint::DeblurSequence> seqs = {
	    {"E.Coli",
	     "tacggagggtgcaagcgttaatcggaattactgggcgtaaagcgcacgcaggcggtttgt"
	     "taagtcagatgtgaaatccccgggctcaacctgggaactgcatctgatactggcaagctt"
	     "gagtctcgtagaggggggcagaattccag",
	     1000.0},
	    {"Error",
	     "aacggagggtgcaagcgttaatcggaattactgggcgtaaagcgcacgcaggcggtttgt"
	     "taagtcagatgtgaaatccccgggctcaacctgggaactgcatctgatactggcaagctt"
	     "gagtctcgtagaggggggcagaattccag",
	     3.0},
	};
	auto results = miint::deblur(std::move(seqs));
	REQUIRE(results.size() == 1);
	REQUIRE(results[0].label == "E.Coli");
	REQUIRE(results[0].abundance == 1000);
	// Output should be uppercased
	for (char c : results[0].sequence) {
		REQUIRE(c == std::toupper(c));
	}
}

// ---------------------------------------------------------------------------
// Cycle 3: TEST_SEQS_2, indels, custom params
// ---------------------------------------------------------------------------

TEST_CASE("deblur - TEST_SEQS_2 full dataset from file", "[deblur]") {
	auto seqs = load_test_fasta("data/deblur/test_seqs_2.fa");
	REQUIRE(seqs.size() == 61);

	auto results = miint::deblur(std::move(seqs));
	REQUIRE(results.size() == 1);
	REQUIRE(results[0].label == "E.Coli-999");
	REQUIRE(results[0].abundance == 720);
}

TEST_CASE("deblur - indel handling", "[deblur]") {
	// Matches test_deblur_indel from Python test suite.
	// Take TEST_SEQS_2, insert gap at position 10 of every sequence,
	// then add two indel sequences:
	//   indel1 (size=30): 'A' inserted at pos 10, trailing gap — gets removed
	//   indel2 (size=31): same modification — survives (above correction threshold)
	auto seqs = load_test_fasta("data/deblur/test_seqs_2.fa");
	REQUIRE(seqs.size() == 61);

	// Insert gap at position 10 of all sequences (matching Python test)
	for (auto &s : seqs) {
		s.aligned_sequence = s.aligned_sequence.substr(0, 10) + "-" + s.aligned_sequence.substr(10);
	}

	// Create indel1: 'A' at pos 10, trailing gap compensates length
	std::string base_seq = seqs[0].aligned_sequence;
	std::string indel_seq = base_seq.substr(0, 10) + "A" + base_seq.substr(11, base_seq.size() - 12) + "-";
	seqs.push_back({"indel1-read", indel_seq, 30.0});

	// Create indel2: same modification but higher frequency
	seqs.push_back({"indel2-read", indel_seq, 31.0});

	auto results = miint::deblur(std::move(seqs));
	REQUIRE(results.size() == 2);
	REQUIRE(results[0].label == "E.Coli-999");
	REQUIRE(results[1].label == "indel2-read");
}

TEST_CASE("deblur - custom error profile", "[deblur]") {
	auto seqs = load_test_fasta("data/deblur/test_seqs_2.fa");

	miint::DeblurParams params;
	params.error_dist = {1,         0.05,      0.000005,  0.000005,  0.000005,  0.000005,  0.0000025, 0.0000025,
	                     0.0000025, 0.0000025, 0.0000025, 0.0000005, 0.0000005, 0.0000005, 0.0000005};

	auto results = miint::deblur(std::move(seqs), params);
	REQUIRE(results.size() == 1);
	REQUIRE(results[0].label == "E.Coli-999");
}

TEST_CASE("deblur - default profile as explicit param matches default", "[deblur]") {
	auto seqs = load_test_fasta("data/deblur/test_seqs_2.fa");

	miint::DeblurParams params;
	params.error_dist = miint::get_default_error_profile();

	auto results = miint::deblur(std::move(seqs), params);
	REQUIRE(results.size() == 1);
	REQUIRE(results[0].label == "E.Coli-999");
	REQUIRE(results[0].abundance == 720);
}

// ---------------------------------------------------------------------------
// Additional tests from code review (#7)
// ---------------------------------------------------------------------------

TEST_CASE("deblur - mean_error affects normalization", "[deblur]") {
	// With very low mean_error, mod_factor is close to 1, so effective error
	// rates are lower. With mean_error=0.0001 the correction for 1-distance
	// at freq=1000 is num_err[1] = 0.06/mod_factor * 1000. For 149bp:
	//   mod_factor = (1-0.0001)^149 ≈ 0.985, num_err[1] ≈ 60.9 — still > 3
	// Error (freq=3) still gets removed.
	std::vector<miint::DeblurSequence> seqs = {
	    {"main",
	     "TACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGT"
	     "TAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTT"
	     "GAGTCTCGTAGAGGGGGGCAGAATTCCAG",
	     1000.0},
	    {"error",
	     "AACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGT"
	     "TAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTT"
	     "GAGTCTCGTAGAGGGGGGCAGAATTCCAG",
	     3.0},
	};
	miint::DeblurParams params;
	params.mean_error = 0.0001;
	auto results = miint::deblur(std::move(seqs), params);
	REQUIRE(results.size() == 1);
	REQUIRE(results[0].label == "main");
}

TEST_CASE("deblur - indel_prob=0 suppresses all indel corrections", "[deblur]") {
	// With indel_prob=0, indel-based corrections are multiplied by 0,
	// so indel sequences are never removed by indel correction.
	auto seqs = load_test_fasta("data/deblur/test_seqs_2.fa");

	// Insert gap at pos 10
	for (auto &s : seqs) {
		s.aligned_sequence = s.aligned_sequence.substr(0, 10) + "-" + s.aligned_sequence.substr(10);
	}
	std::string base_seq = seqs[0].aligned_sequence;
	std::string indel_seq = base_seq.substr(0, 10) + "A" + base_seq.substr(11, base_seq.size() - 12) + "-";
	// indel1 at freq=30 would normally be removed with default indel_prob=0.01
	seqs.push_back({"indel1-read", indel_seq, 30.0});

	miint::DeblurParams params;
	params.indel_prob = 0.0;
	auto results = miint::deblur(std::move(seqs), params);
	// indel1 should survive since indel_prob=0 zeroes out the correction
	bool found_indel1 = false;
	for (auto &r : results) {
		if (r.label == "indel1-read") {
			found_indel1 = true;
		}
	}
	REQUIRE(found_indel1);
}

TEST_CASE("compute_distance_hamming - internal gaps with equal unaligned lengths", "[deblur]") {
	// Both sequences have 6 non-gap characters, but gaps at different positions.
	// This tests the case that deblur() will actually encounter.
	std::string a = "AC-GTACGT";
	std::string b = "ACG-TACGT";
	// Full hamming: pos 2 ('-' vs 'G'), pos 3 ('G' vs '-') = 2
	// Both have no trailing gaps, trim_len = 9
	// Indels: pos 2 (one gap), pos 3 (one gap) = 2
	// Trimmed hamming = 2 (indels present, so use trimmed)
	// num_subs = 2 - 2 = 0
	auto result = miint::compute_distance_hamming(a.c_str(), b.c_str(), a.size());
	REQUIRE(result.hamming_distance == 2);
	REQUIRE(result.num_indels == 2);
	REQUIRE(result.num_substitutions == 0);
}

// ---------------------------------------------------------------------------
// Pairwise alignment (DeblurParams::pairwise)
// ---------------------------------------------------------------------------

// The 149 bp E.Coli read from TEST_SEQS_1/2.
static const std::string kEColi = "TACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCC"
                                  "CCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGCAGAATTCCAG";

// kEColi with base `c` inserted at `pos` and the last base dropped: the shape an
// indel takes once reads are trimmed to one length.
static std::string insert_and_trim(const std::string &seq, size_t pos, char c) {
	return seq.substr(0, pos) + c + seq.substr(pos, seq.size() - pos - 1);
}

TEST_CASE("compute_distance_pairwise - substitutions only match ungapped hamming", "[deblur]") {
	std::string b = kEColi;
	b[20] = 'C';
	b[90] = 'T';
	auto pw = miint::compute_distance_pairwise(kEColi.c_str(), b.c_str(), kEColi.size(), 3, 11);
	auto hd = miint::compute_distance_hamming(kEColi.c_str(), b.c_str(), kEColi.size());
	REQUIRE(pw.hamming_distance == hd.hamming_distance);
	REQUIRE(pw.num_indels == 0);
	REQUIRE(pw.num_substitutions == 2);
}

TEST_CASE("compute_distance_pairwise - early insertion is one indel, not dozens of substitutions", "[deblur]") {
	// Ungapped, this pair differs at most positions after 10; an MSA would put one
	// gap there and trim the trailing one. The pairwise path must see the same.
	auto b = insert_and_trim(kEColi, 10, 'A');
	REQUIRE(miint::compute_distance_hamming(kEColi.c_str(), b.c_str(), kEColi.size()).hamming_distance > 11);

	auto pw = miint::compute_distance_pairwise(kEColi.c_str(), b.c_str(), kEColi.size(), 3, 11);
	REQUIRE(pw.num_indels == 1);
	REQUIRE(pw.num_substitutions == 0);
	REQUIRE(pw.hamming_distance == 2); // the gap plus the trailing overhang, as the MSA's full hamming counts

	// Symmetric: a deletion relative to the other read.
	auto rev = miint::compute_distance_pairwise(b.c_str(), kEColi.c_str(), kEColi.size(), 3, 11);
	REQUIRE(rev.num_indels == 1);
	REQUIRE(rev.num_substitutions == 0);
	REQUIRE(rev.hamming_distance == 2);
}

TEST_CASE("compute_distance_pairwise - two mismatches are preferred to a gap", "[deblur]") {
	// An insertion two bases from the end reads ungapped as two mismatches. A gap
	// costs two mismatches, so the tie goes to the ungapped alignment, as MAFFT
	// leaves such tails; a one-mismatch gap would call it an indel instead.
	auto b = insert_and_trim(kEColi, 147, 'T');
	REQUIRE(miint::compute_distance_hamming(kEColi.c_str(), b.c_str(), kEColi.size()).hamming_distance == 2);
	auto pw = miint::compute_distance_pairwise(kEColi.c_str(), b.c_str(), kEColi.size(), 3, 11);
	REQUIRE(pw.num_indels == 0);
	REQUIRE(pw.num_substitutions == 2);
}

TEST_CASE("compute_distance_pairwise - indel plus substitution", "[deblur]") {
	auto b = insert_and_trim(kEColi, 40, 'T');
	b[100] = (b[100] == 'A') ? 'C' : 'A';
	auto pw = miint::compute_distance_pairwise(kEColi.c_str(), b.c_str(), kEColi.size(), 3, 11);
	REQUIRE(pw.num_indels == 1);
	REQUIRE(pw.num_substitutions == 1);
	REQUIRE(pw.hamming_distance == 3);
}

TEST_CASE("compute_distance_pairwise - indel outside the band is not found", "[deblur]") {
	// A 4 bp insertion needs a band of 4; with band 3 the pair is far apart.
	std::string b = kEColi.substr(0, 30) + "GGGG" + kEColi.substr(30, kEColi.size() - 34);
	auto narrow = miint::compute_distance_pairwise(kEColi.c_str(), b.c_str(), kEColi.size(), 3, 11);
	REQUIRE(narrow.hamming_distance > 11);
	auto wide = miint::compute_distance_pairwise(kEColi.c_str(), b.c_str(), kEColi.size(), 4, 11);
	REQUIRE(wide.num_indels == 4);
	REQUIRE(wide.num_substitutions == 0);
}

TEST_CASE("compute_distance_pairwise - distant pair exceeds max_dist", "[deblur]") {
	std::string b = kEColi;
	for (size_t p = 0; p < b.size(); p += 10) {
		b[p] = (b[p] == 'A') ? 'C' : 'A';
	}
	auto pw = miint::compute_distance_pairwise(kEColi.c_str(), b.c_str(), kEColi.size(), 3, 11);
	REQUIRE(pw.hamming_distance > 11);
}

// Deblur over the ungapped reads must equal deblur over an MSA of them whenever
// the MSA places gaps where the optimal pairwise alignment does.
static std::vector<miint::DeblurSequence> ungapped(std::vector<miint::DeblurSequence> seqs) {
	for (auto &s : seqs) {
		s.aligned_sequence.erase(std::remove(s.aligned_sequence.begin(), s.aligned_sequence.end(), '-'),
		                         s.aligned_sequence.end());
	}
	return seqs;
}

static void require_same_results(const std::vector<miint::DeblurResult> &a, const std::vector<miint::DeblurResult> &b) {
	REQUIRE(a.size() == b.size());
	for (size_t i = 0; i < a.size(); i++) {
		REQUIRE(a[i].label == b[i].label);
		REQUIRE(a[i].sequence == b[i].sequence);
		REQUIRE(a[i].abundance == b[i].abundance);
	}
}

TEST_CASE("deblur pairwise - TEST_SEQS_2 matches the MSA path", "[deblur]") {
	// Substitution-only data: an ungapped equal-length input is itself a valid MSA.
	auto seqs = load_test_fasta("data/deblur/test_seqs_2.fa");
	miint::DeblurParams pairwise;
	pairwise.pairwise = true;
	require_same_results(miint::deblur(seqs), miint::deblur(seqs, pairwise));
}

TEST_CASE("deblur pairwise - indel neighbors match the MSA path", "[deblur]") {
	// The Python test_deblur_indel case: the MSA path gets gapped rows, the pairwise
	// path the same reads ungapped. indel1 (30) is removed, indel2 (31) survives.
	auto seqs = load_test_fasta("data/deblur/test_seqs_2.fa");
	for (auto &s : seqs) {
		s.aligned_sequence = s.aligned_sequence.substr(0, 10) + "-" + s.aligned_sequence.substr(10);
	}
	std::string base_seq = seqs[0].aligned_sequence;
	std::string indel_seq = base_seq.substr(0, 10) + "A" + base_seq.substr(11, base_seq.size() - 12) + "-";
	seqs.push_back({"indel1-read", indel_seq, 30.0});
	seqs.push_back({"indel2-read", indel_seq, 31.0});

	miint::DeblurParams pairwise;
	pairwise.pairwise = true;
	auto msa = miint::deblur(seqs);
	auto pw = miint::deblur(ungapped(seqs), pairwise);
	REQUIRE(pw.size() == 2);
	REQUIRE(pw[1].label == "indel2-read");
	require_same_results(msa, pw);

	// With indel_max = 0 no indel neighbor is corrected: indel2, whose every
	// neighbor except its identical twin is an indel away, keeps its full count.
	pairwise.indel_max = 0;
	auto no_indels = miint::deblur(ungapped(seqs), pairwise);
	REQUIRE(no_indels.size() == 2);
	REQUIRE(no_indels[1].label == "indel2-read");
	REQUIRE(no_indels[1].abundance == 31);
	REQUIRE(pw[1].abundance < 31);
}

TEST_CASE("deblur pairwise - rejects gapped or unequal-length input", "[deblur]") {
	miint::DeblurParams pairwise;
	pairwise.pairwise = true;
	REQUIRE_THROWS_AS(miint::deblur({{"a", "ACG-T", 5}, {"b", "ACGTT", 3}}, pairwise), std::invalid_argument);
	REQUIRE_THROWS_AS(miint::deblur({{"a", "ACGT", 5}, {"b", "ACGTT", 3}}, pairwise), std::invalid_argument);
}

TEST_CASE("deblur pairwise - non-ACGT reads take the unpacked path", "[deblur]") {
	// An N disables the packed prefilter for its pairs; the early insertion must
	// still be found by the alignment itself.
	auto b = insert_and_trim(kEColi, 10, 'A');
	b[120] = 'N';
	miint::DeblurParams pairwise;
	pairwise.pairwise = true;
	pairwise.indel_prob = 1.0;
	auto results = miint::deblur({{"main", kEColi, 1000}, {"indel", b, 5}}, pairwise);
	REQUIRE(results.size() == 1);
	REQUIRE(results[0].label == "main");
}

TEST_CASE("deblur pairwise - prefilters agree with the alignment on random edits", "[deblur]") {
	// Edits cross 64-bit word boundaries and include indels that shift the tail,
	// so a prefilter that rules out a pair the alignment keeps fails here.
	std::mt19937 rng(20261222);
	const char bases[] = {'A', 'C', 'G', 'T'};
	auto base = [&]() {
		return bases[rng() % 4];
	};
	const int len = 150;
	const int band = 3;
	const int max_dist = 11;
	int kept = 0;
	for (int trial = 0; trial < 20000; trial++) {
		std::string a(len, 'A');
		for (auto &c : a) {
			c = base();
		}
		std::string b = a;
		const int edits = static_cast<int>(rng() % 16);
		for (int e = 0; e < edits; e++) {
			const int p = static_cast<int>(rng() % len);
			switch (rng() % 3) {
			case 0:
				b[p] = base();
				break;
			case 1: // insertion, the tail shifted off the end
				b.insert(b.begin() + p, base());
				b.pop_back();
				break;
			default: // deletion, a base appended to keep the length
				b.erase(b.begin() + p);
				b.push_back(base());
			}
		}
		const auto aligned = miint::compute_distance_pairwise(a.c_str(), b.c_str(), len, band, max_dist);
		const auto fast = miint::compute_distance_pairwise_prefiltered(a, b, band, max_dist);
		INFO("trial " << trial << "\na " << a << "\nb " << b);
		REQUIRE((aligned.hamming_distance > max_dist) == (fast.hamming_distance > max_dist));
		if (aligned.hamming_distance <= max_dist) {
			kept++;
			REQUIRE(fast.hamming_distance == aligned.hamming_distance);
			REQUIRE(fast.num_indels == aligned.num_indels);
			REQUIRE(fast.num_substitutions == aligned.num_substitutions);
		}
	}
	// Both sides of max_dist are exercised.
	REQUIRE(kept > 1000);
	REQUIRE(kept < 19000);
}

TEST_CASE("deblur - the interrupt hook stops the run between rows", "[deblur]") {
	// A sample runs within one call of the table function, so the hook is what
	// lets a cancelled query stop before the sample's last row of distances.
	// Ten unrelated abundant reads: each one's errors are subtracted, so each polls.
	uint32_t lcg = 580;
	const char bases[] = {'A', 'C', 'G', 'T'};
	std::vector<miint::DeblurSequence> input;
	for (int s = 0; s < 10; s++) {
		std::string seq(100, 'A');
		for (auto &c : seq) {
			lcg = lcg * 1664525u + 1013904223u;
			c = bases[lcg >> 30];
		}
		input.push_back({"s" + std::to_string(s), seq, 100});
	}
	for (bool pairwise : {false, true}) {
		miint::DeblurParams params;
		params.pairwise = pairwise;

		size_t polls = 0;
		const auto count = [&polls]() {
			++polls;
		};
		require_same_results(miint::deblur(input, params), miint::deblur(input, params, count));
		REQUIRE(polls == input.size());

		polls = 0;
		const auto cancel = [&polls]() {
			if (++polls == 3) {
				throw std::runtime_error("cancelled");
			}
		};
		REQUIRE_THROWS_WITH(miint::deblur(input, params, cancel), "cancelled");
		REQUIRE(polls == 3);
	}
}
