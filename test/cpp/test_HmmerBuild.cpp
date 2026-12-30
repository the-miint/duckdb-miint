#ifdef MIINT_HAS_HMMER
// miint::hmmer's model builder, HMMER's hmmbuild in process: CheckBuildOptions,
// ProfileBuilder and BuildProfile.
//
// The expected models are HMMER's own. data/hmmer/hmmbuild_oracle.tsv.gz holds
// the rows of the fork's parity oracle (ext/hmmer/miint/oracle_hmmbuild.c),
// which builds as hmmbuild's serial loop does, from each fixture alignment
// (data/hmmer/*.afa) with hmmbuild's defaults and with the options of each run
// (data/hmmer/make_hmmbuild_expected.sh), and writes each model's fields as
// read_hmm outputs them. A build here takes the same alignment, its sequences in
// the file's order, named as the run's -n names it. The expected values are
// x86-64 values: a real must be within 4 units in the last place of a FLOAT, at
// a magnitude of at least 1, on every platform. docs/internals/embedded-tools.md
// (HMMER, "The expected values are x86-64 values") says why arm64 needs no wider
// bound here, where the searches' tests do.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <functional>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include "HmmerBuild.hpp"
#include "HmmerProfile.hpp"
#include "hmmer_test_helpers.hpp"

using miint::hmmer::Alignment;
using miint::hmmer::BuildError;
using miint::hmmer::BuildOptions;
using miint::hmmer::BuildProfile;
using miint::hmmer::CheckBuildOptions;
using miint::hmmer::CheckModelName;
using miint::hmmer::EffectiveWeighting;
using miint::hmmer::Initialize;
using miint::hmmer::NodeTransitions;
using miint::hmmer::Prior;
using miint::hmmer::ProfileBuilder;
using miint::hmmer::ProfileHmm;
using miint::hmmer::Weighting;
using miint_test::ExpectThrows;
#ifndef __EMSCRIPTEN__
using miint_test::OracleRow;
using miint_test::ReadFasta;
using miint_test::ReadOracle;
#endif

namespace {

// Settings of <alphabet>, changed by <change>.
BuildOptions With(const std::string &alphabet, const std::function<void(BuildOptions &)> &change = {}) {
	BuildOptions options;
	options.alphabet = alphabet;
	if (change) {
		change(options);
	}
	return options;
}

BuildOptions Amino(const std::function<void(BuildOptions &)> &change = {}) {
	return With("amino", change);
}

// An alignment written out, its sequences named a, b, c, ... in turn.
Alignment Aligned(const std::string &name, const std::vector<std::string> &rows) {
	Alignment alignment;
	alignment.name = name;
	for (size_t i = 0; i < rows.size(); i++) {
		alignment.sequences.push_back({std::string(1, static_cast<char>('a' + i)), rows[i]});
	}
	return alignment;
}

// <options> are refused with <message> by CheckBuildOptions, by a
// ProfileBuilder made with them, and by BuildProfile before it looks at the
// alignment (one any alphabet takes).
void ExpectOptionsError(const BuildOptions &options, const std::string &message) {
	ExpectThrows<std::invalid_argument>([&] { CheckBuildOptions(options); }, message);
	ExpectThrows<std::invalid_argument>([&] { ProfileBuilder builder(options); }, message);
	ExpectThrows<std::invalid_argument>([&] { BuildProfile(Aligned("x", {"ACGAC"}), options); }, message);
}

// <call> throws a BuildError whose what() is <message>, naming <sequence>, or
// no sequence where HMMER refuses the alignment.
void ExpectBuildError(const std::function<void()> &call, const std::string &message, std::optional<size_t> sequence) {
	try {
		call();
	} catch (const BuildError &e) {
		CHECK(std::string(e.what()) == message);
		CHECK(e.Sequence().has_value() == sequence.has_value());
		if (e.Sequence() && sequence) {
			CHECK(*e.Sequence() == *sequence);
		}
		return;
	} catch (const std::exception &e) {
		FAIL_CHECK("expected BuildError \"" << message << "\", got: " << e.what());
		return;
	}
	FAIL_CHECK("nothing was thrown; expected \"" << message << "\"");
}

} // namespace

TEST_CASE("HMMER build - settings are checked as hmmbuild checks its options", "[hmmer]") {
	Initialize();
	for (const std::string alphabet : {"amino", "AMINO", "Amino", "DNA", "dna", "RNA", "rna"}) {
		INFO(alphabet);
		CHECK_NOTHROW(CheckBuildOptions(With(alphabet)));
		CHECK_NOTHROW(ProfileBuilder(With(alphabet)));
	}
	// hmmbuild would guess an alphabet; build_hmm needs one.
	ExpectOptionsError(With("protein"), "alphabet must be amino, DNA or RNA (got 'protein')");
	ExpectOptionsError(With(""), "alphabet must be amino, DNA or RNA (got '')");
	// Easel's other alphabets, which hmmbuild has no option for.
	for (const std::string alphabet : {"coins", "dice", "custom"}) {
		ExpectOptionsError(With(alphabet), "alphabet must be amino, DNA or RNA (got '" + alphabet + "')");
	}

	// Each range, as hmmbuild's options table gives it, and more strictly
	// where HMMER takes a value that breaks a model (HmmerBuild.hpp).
	ExpectOptionsError(Amino([](BuildOptions &o) { o.symbol_fraction = 1.5; }),
	                   "symbol_fraction must be in [0, 1] (got 1.5)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.symbol_fraction = -0.1; }),
	                   "symbol_fraction must be in [0, 1] (got -0.1)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.symbol_fraction = std::nan(""); }),
	                   "symbol_fraction must be in [0, 1] (got nan)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.fragment_threshold = 1.01; }),
	                   "fragment_threshold must be in [0, 1] (got 1.01)");
	ExpectOptionsError(Amino([](BuildOptions &o) {
		                   o.weighting = Weighting::BLOSUM;
		                   o.weighting_identity = -0.5;
	                   }),
	                   "weighting_identity must be in [0, 1] (got -0.5)");
	ExpectOptionsError(Amino([](BuildOptions &o) {
		                   o.effective_weighting = EffectiveWeighting::CLUSTER;
		                   o.cluster_identity = 2;
	                   }),
	                   "cluster_identity must be in [0, 1] (got 2)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.window_beta = 1.5; }), "window_beta must be in [0, 1] (got 1.5)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.effective_sequence_count = 0; }),
	                   "effective_sequence_count must be > 0 (got 0)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.effective_sequence_count = -1; }),
	                   "effective_sequence_count must be > 0 (got -1)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.relative_entropy = 0; }), "relative_entropy must be > 0 (got 0)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.entropy_sigma = 0; }), "entropy_sigma must be > 0 (got 0)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.entropy_sigma = std::nan(""); }),
	                   "entropy_sigma must be > 0 (got nan)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.gap_open = 0.5; }), "gap_open must be in [0, 0.5) (got 0.5)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.gap_open = -0.01; }), "gap_open must be in [0, 0.5) (got -0.01)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.gap_extend = 1; }), "gap_extend must be in [0, 1) (got 1)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.gap_extend = -1; }), "gap_extend must be in [0, 1) (got -1)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.forward_tail_mass = 0; }),
	                   "forward_tail_mass must be in (0, 1) (got 0)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.forward_tail_mass = 1; }),
	                   "forward_tail_mass must be in (0, 1) (got 1)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.msv_length = 0; }), "msv_length must be > 0 (got 0)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.msv_count = -1; }), "msv_count must be > 0 (got -1)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.viterbi_length = 0; }), "viterbi_length must be > 0 (got 0)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.viterbi_count = 0; }), "viterbi_count must be > 0 (got 0)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.forward_length = 0; }), "forward_length must be > 0 (got 0)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.forward_count = 0; }), "forward_count must be > 0 (got 0)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.window_length = 0; }), "window_length must be > 0 (got 0)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.max_insert_length = 4; }),
	                   "max_insert_length must be >= 5 (got 4)");
	// At a length of 2^24 HMMER's scores are infinite, as L / (L + 1) is 1 in a
	// float; a count of 2^29 overflows an array's size in wasm. read_hmm and the
	// searches take no MAXL above 20,000,000.
	const auto at_most = [](const std::string &name, std::optional<int32_t> BuildOptions::*field, int32_t most) {
		BuildOptions options = Amino();
		options.*field = most + 1;
		ExpectOptionsError(options,
		                   name + " must be <= " + std::to_string(most) + " (got " + std::to_string(most + 1) + ")");
		options.*field = most;
		CHECK_NOTHROW(CheckBuildOptions(options));
	};
	at_most("msv_length", &BuildOptions::msv_length, 16777215);
	at_most("viterbi_length", &BuildOptions::viterbi_length, 16777215);
	at_most("forward_length", &BuildOptions::forward_length, 16777215);
	at_most("msv_count", &BuildOptions::msv_count, 100000000);
	at_most("viterbi_count", &BuildOptions::viterbi_count, 100000000);
	at_most("forward_count", &BuildOptions::forward_count, 100000000);
	// HMMER can't fit a distribution to one score: every model would fail.
	ExpectOptionsError(Amino([](BuildOptions &o) { o.msv_count = 1; }), "msv_count must be >= 2 (got 1)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.viterbi_count = 1; }), "viterbi_count must be >= 2 (got 1)");
	ExpectOptionsError(Amino([](BuildOptions &o) { o.forward_count = 1; }), "forward_count must be >= 2 (got 1)");
	CHECK_NOTHROW(BuildProfile(Aligned("two", {"ACDEFGHIKL", "ACDEFGHIKV"}), Amino([](BuildOptions &o) {
		                           o.msv_count = 2;
		                           o.viterbi_count = 2;
		                           o.forward_count = 2;
	                           })));
	// 1 - 1e-17 is 1 in a double, and forward_tau would be infinite.
	ExpectOptionsError(Amino([](BuildOptions &o) { o.forward_tail_mass = 1e-17; }),
	                   "forward_tail_mass must be large enough that 1 - forward_tail_mass is below 1 in a double (got "
	                   "1e-17)");
	CHECK_NOTHROW(CheckBuildOptions(Amino([](BuildOptions &o) { o.forward_tail_mass = 1e-16; })));
	ExpectOptionsError(With("DNA", [](BuildOptions &o) { o.window_length = 20000001; }),
	                   "window_length must be <= 20000000 (got 20000001)");
	CHECK_NOTHROW(CheckBuildOptions(With("DNA", [](BuildOptions &o) { o.window_length = 20000000; })));
	for (int32_t seed : {0, -1}) {
		ExpectOptionsError(Amino([seed](BuildOptions &o) { o.seed = seed; }),
		                   "seed must be > 0 (got " + std::to_string(seed) +
		                       "): HMMER takes 0 to mean an arbitrary seed, so results would vary between runs");
	}

	// The bounds themselves.
	for (double edge : {0.0, 1.0}) {
		CHECK_NOTHROW(CheckBuildOptions(Amino([edge](BuildOptions &o) {
			o.symbol_fraction = edge;
			o.fragment_threshold = edge;
			o.window_beta = edge;
			o.weighting = Weighting::BLOSUM;
			o.weighting_identity = edge;
			o.effective_weighting = EffectiveWeighting::CLUSTER;
			o.cluster_identity = edge;
		})));
	}
	CHECK_NOTHROW(CheckBuildOptions(Amino([](BuildOptions &o) {
		o.effective_sequence_count = 1e-9;
		o.gap_open = 0;
		o.gap_extend = 0;
		o.forward_tail_mass = 1e-9;
		o.msv_length = 1;
		o.msv_count = 2;
		o.viterbi_length = 1;
		o.viterbi_count = 2;
		o.forward_length = 1;
		o.forward_count = 2;
		o.window_length = 1;
		o.max_insert_length = 5;
		o.seed = 1;
	})));
	CHECK_NOTHROW(CheckBuildOptions(Amino([](BuildOptions &o) {
		o.relative_entropy = 1e-9;
		o.entropy_sigma = 1e-9;
		o.gap_open = 0.4999;
		o.gap_extend = 0.9999;
		o.forward_tail_mass = 0.9999;
	})));
}

TEST_CASE("HMMER build - a setting for another option is taken only with that option", "[hmmer]") {
	Initialize();
	const std::string wid = "weighting_identity is only for weighting blosum, as hmmbuild's --wid needs --wblosum";
	ExpectOptionsError(Amino([](BuildOptions &o) { o.weighting_identity = 0.5; }), wid);
	ExpectOptionsError(Amino([](BuildOptions &o) {
		                   o.weighting = Weighting::GSC;
		                   o.weighting_identity = 0.5;
	                   }),
	                   wid);
	CHECK_NOTHROW(CheckBuildOptions(Amino([](BuildOptions &o) {
		o.weighting = Weighting::BLOSUM;
		o.weighting_identity = 0.5;
	})));

	const std::string eid =
	    "cluster_identity is only for effective_weighting cluster, as hmmbuild's --eid needs --eclust";
	ExpectOptionsError(Amino([](BuildOptions &o) { o.cluster_identity = 0.5; }), eid);
	ExpectOptionsError(Amino([](BuildOptions &o) {
		                   o.effective_weighting = EffectiveWeighting::ENTROPY;
		                   o.cluster_identity = 0.5;
	                   }),
	                   eid);
	CHECK_NOTHROW(CheckBuildOptions(Amino([](BuildOptions &o) {
		o.effective_weighting = EffectiveWeighting::CLUSTER;
		o.cluster_identity = 0.5;
	})));

	// hmmbuild ignores --ere and --esigma under another effective weighting,
	// and --eset is one; build_hmm refuses them.
	const std::string ere =
	    "relative_entropy is only for effective_weighting entropy: hmmbuild ignores --ere otherwise";
	const std::string esigma =
	    "entropy_sigma is only for effective_weighting entropy: hmmbuild ignores --esigma otherwise";
	for (EffectiveWeighting other : {EffectiveWeighting::CLUSTER, EffectiveWeighting::NONE}) {
		ExpectOptionsError(Amino([other](BuildOptions &o) {
			                   o.effective_weighting = other;
			                   o.relative_entropy = 0.7;
		                   }),
		                   ere);
		ExpectOptionsError(Amino([other](BuildOptions &o) {
			                   o.effective_weighting = other;
			                   o.entropy_sigma = 30;
		                   }),
		                   esigma);
	}
	ExpectOptionsError(Amino([](BuildOptions &o) {
		                   o.effective_sequence_count = 2.5;
		                   o.relative_entropy = 0.7;
	                   }),
	                   ere);
	ExpectOptionsError(Amino([](BuildOptions &o) {
		                   o.effective_sequence_count = 2.5;
		                   o.entropy_sigma = 30;
	                   }),
	                   esigma);
	CHECK_NOTHROW(CheckBuildOptions(Amino([](BuildOptions &o) {
		o.relative_entropy = 0.7;
		o.entropy_sigma = 30;
	})));
	CHECK_NOTHROW(CheckBuildOptions(Amino([](BuildOptions &o) {
		o.effective_weighting = EffectiveWeighting::ENTROPY;
		o.relative_entropy = 0.7;
		o.entropy_sigma = 30;
	})));

	const std::string eset = "effective_sequence_count and effective_weighting exclude each other, as hmmbuild's "
	                         "--eset and its other effective weightings do";
	for (EffectiveWeighting any :
	     {EffectiveWeighting::ENTROPY, EffectiveWeighting::CLUSTER, EffectiveWeighting::NONE}) {
		ExpectOptionsError(Amino([any](BuildOptions &o) {
			                   o.effective_weighting = any;
			                   o.effective_sequence_count = 2.5;
		                   }),
		                   eset);
	}

	// hmmbuild ignores --mx without --singlemx; build_hmm refuses it.
	const std::string mx = "matrix is only for single_matrix: hmmbuild ignores --mx otherwise";
	ExpectOptionsError(Amino([](BuildOptions &o) { o.matrix = "BLOSUM45"; }), mx);
	ExpectOptionsError(Amino([](BuildOptions &o) {
		                   o.single_matrix = false;
		                   o.matrix = "BLOSUM45";
	                   }),
	                   mx);
	CHECK_NOTHROW(CheckBuildOptions(Amino([](BuildOptions &o) {
		o.single_matrix = true;
		o.matrix = "BLOSUM45";
	})));
}

TEST_CASE("HMMER build - a sequence the alignment can't hold is refused, naming it", "[hmmer]") {
	Initialize();
	const auto refused = [](const Alignment &alignment, const BuildOptions &options, const std::string &message,
	                        size_t sequence) {
		INFO(alignment.name);
		ExpectBuildError([&] { BuildProfile(alignment, options); }, message, sequence);
	};
	// Every sequence has the first's columns, so that column j is column j of each.
	refused(Aligned("short", {"ACDEFGHIKL", "ACDEFGHIK"}), Amino(), "has 9 columns; the model's first sequence has 10",
	        1);
	refused(Aligned("empty_later", {"ACDEFGHIKL", ""}), Amino(), "has 0 columns; the model's first sequence has 10", 1);
	refused(Aligned("empty_first", {"", "AC"}), Amino(), "has no columns", 0);
	refused(Aligned("empty_only", {""}), Amino(), "has no columns", 0);

	// A character is a residue of the alphabet, one of its synonyms, or a gap;
	// columns count from 1.
	refused(Aligned("digit", {"ACDEFGHIKL", "ACDEFGHIK1"}), Amino(),
	        "has '1' at column 10, which alphabet amino does not take", 1);
	refused(Aligned("at", {"@CDEFGHIKL", "ACDEFGHIKL"}), Amino(),
	        "has '@' at column 1, which alphabet amino does not take", 0);
	refused(Aligned("dna_e", {"ACGTACGTAC", "ACGTACGTAE"}), With("dna"),
	        "has 'E' at column 10, which alphabet DNA does not take", 1);
	// Easel's reader drops whitespace; here it would shift the columns.
	refused(Aligned("space", {"ACDEFGHIKL", "ACDEFGHIK "}), Amino(),
	        "has ' ' at column 10, which alphabet amino does not take", 1);
	refused(Aligned("newline", {"ACDEFGHIKL", "ACDEFGHIK\n"}), Amino(),
	        "has byte 0x0A at column 10, which alphabet amino does not take", 1);
	refused(Aligned("nul", {"ACDEFGHIKL", std::string("ACDEFGHIK\0", 10)}), Amino(),
	        "has byte 0x00 at column 10, which alphabet amino does not take", 1);
	refused(Aligned("high", {"ACDEFGHIKL", "ACDEFGHIK\xFF"}), Amino(),
	        "has byte 0xFF at column 10, which alphabet amino does not take", 1);

	Alignment none;
	none.name = "none";
	ExpectThrows<std::invalid_argument>([&] { BuildProfile(none, Amino()); }, "Alignment 'none' has no sequences");
}

// Easel finds a matrix's rows by multiplying in an int: the residue counts of
// each column, and GSC weighting's distance between each two sequences. Past an
// int's range hmmbuild writes outside the matrix, which here would take down the
// process DuckDB runs in. In wasm a matrix's bytes must fit 32 bits too, which is
// the lower limit. Neither largest alignment taken is built here: natively the
// matrices would need 8 and 34 GB.
TEST_CASE("HMMER build - an alignment too large for Easel's matrices is refused, not crashed on", "[hmmer]") {
	Initialize();
	const size_t gsc = sizeof(size_t) == 4 ? 23170 : 46340;
	Alignment deep;
	deep.name = "deep";
	deep.sequences.assign(gsc + 1, {"s", "A"});
	const auto weighted = [](Weighting weighting) {
		return Amino([weighting](BuildOptions &o) { o.weighting = weighting; });
	};
	ExpectBuildError([&] { BuildProfile(deep, weighted(Weighting::GSC)); },
	                 "has " + std::to_string(gsc + 1) + " sequences; weighting gsc takes at most " +
	                     std::to_string(gsc),
	                 std::nullopt);

#ifndef __EMSCRIPTEN__ // node's test build has too small a heap for the rest
	// The other weightings make no such matrix.
	for (const Weighting weighting : {Weighting::POSITION_BASED, Weighting::BLOSUM, Weighting::NONE}) {
		CHECK_NOTHROW(BuildProfile(deep, weighted(weighting)));
	}

	// Easel's amino alphabet has 29 symbols, degenerate residues and gaps included, and DNA's 18.
	const auto columns = [](size_t most, const std::string &alphabet) {
		INFO(alphabet);
		ExpectBuildError([&] { BuildProfile(Aligned("wide", {std::string(most + 1, '-')}), With(alphabet)); },
		                 "has " + std::to_string(most + 1) + " columns; HMMER takes at most " + std::to_string(most) +
		                     " of alphabet " + alphabet,
		                 std::nullopt);
	};
	columns(74051159, "amino");
	columns(119304646, "DNA");
#endif
}

// With few effective sequences, a Laplace prior's counts leave a model near its
// background: lambda is large, and mu can come out as -infinity. hmmbuild writes
// it; no search takes the model.
TEST_CASE("HMMER build - a model calibrated to an infinite statistic is refused", "[hmmer]") {
	Initialize();
	Alignment alignment;
	alignment.name = "x";
	// MADE1's length, which it takes: shorter models' statistics stay finite.
	const std::string row = "ttaggttggtgcaaaagtaattgcggtttttgccattactttcaatggcaaaaaccgcaattacttttgcaccaacctaa";
	alignment.sequences.assign(4, {"s", row});
	const auto options = [](double count) {
		return With("DNA", [count](BuildOptions &o) {
			o.prior = Prior::LAPLACE;
			o.effective_sequence_count = count;
		});
	};
	ExpectBuildError([&] { BuildProfile(alignment, options(0.01)); },
	                 "calibration gave msv_mu -inf, not a finite number", std::nullopt);
	CHECK_NOTHROW(BuildProfile(alignment, options(1)));
}

TEST_CASE("HMMER build - a model's name is one word, as a HMMER file holds it", "[hmmer]") {
	Initialize();
	// HMMER can't read a file hmmbuild wrote with an empty name; it reads back the
	// first word of a name with whitespace, and p7_hmm_SetName() drops whitespace
	// at the end. So such a name is refused before a model is built under another.
	const auto single = Amino([](BuildOptions &o) { o.single_matrix = true; });
	const auto refused = [&](const std::string &name, const std::string &message) {
		INFO("name '" << name << "'");
		ExpectThrows<std::invalid_argument>([&] { CheckModelName(name); }, message);
		// By p7_Builder's path, and by p7_SingleBuilder's.
		ExpectThrows<std::invalid_argument>([&] { BuildProfile(Aligned(name, {"ACDEF", "ACDEF"}), Amino()); }, message);
		ExpectThrows<std::invalid_argument>([&] { BuildProfile(Aligned(name, {"ACDEF"}), single); }, message);
	};
	refused("", "name must not be empty");
	for (const std::string name : {"a b", " lead", "trail ", " ", "a\tb", "a\nb", "a\vb", "a\fb", "a\rb"}) {
		refused(name, "name '" + name +
		                  "' contains whitespace, which a HMMER file can't hold (HMMER reads a name's first word)");
	}

	// HMMER reads a word that starts with '#' as a comment, so it can't read a file
	// hmmbuild wrote with such a name; and it takes a NUL as a name's end.
	refused("#x", "name '#x' starts with '#', which HMMER reads as a comment");
	refused("#", "name '#' starts with '#', which HMMER reads as a comment");
	refused(std::string("a\0b", 3), "name contains a NUL byte, which HMMER takes as its end");
	refused(std::string("\0", 1), "name contains a NUL byte, which HMMER takes as its end");

	// Any other character is taken, '#' past the start and a space outside ASCII
	// among them: HMMER splits a line at ASCII whitespace alone.
	for (const std::string name : {"PF00001.23/x-y", "a|b;c", "x#y",
	                               "a\xC2\xA0"
	                               "b"}) {
		INFO("name '" << name << "'");
		CHECK_NOTHROW(CheckModelName(name));
		CHECK(BuildProfile(Aligned(name, {"ACDEF", "ACDEF"}), Amino()).name == name);
		CHECK(BuildProfile(Aligned(name, {"ACDEF"}), single).name == name);
	}
}

TEST_CASE("HMMER build - one sequence under single_matrix needs a residue, or is refused naming it", "[hmmer]") {
	Initialize();
	// p7_SingleBuilder builds a model of one sequence from the matrix's rows for
	// its residues: Easel drops its gaps and '~', and '*' is no residue. With none
	// left, hmmbuild aborts: on a model of length 0 (gaps and '~'), or on
	// calibration's forward underflow ('*').
	const auto single = [](const std::string &alphabet) {
		return With(alphabet, [](BuildOptions &o) { o.single_matrix = true; });
	};
	ExpectBuildError([&] { BuildProfile(Aligned("gaps", {"-._~-"}), single("amino")); }, "has no residues", 0);
	ExpectBuildError([&] { BuildProfile(Aligned("stops", {"*-*"}), single("amino")); }, "has no residues", 0);
	ExpectBuildError([&] { BuildProfile(Aligned("dna_gaps", {"--~~"}), single("DNA")); }, "has no residues", 0);
	ExpectBuildError([&] { BuildProfile(Aligned("rna_stop", {"*"}), single("RNA")); }, "has no residues", 0);

	// One residue is enough, degenerate or beside '*', as hmmbuild builds them.
	CHECK_NOTHROW(BuildProfile(Aligned("stop_around", {"*A*"}), single("amino")));
	CHECK_NOTHROW(BuildProfile(Aligned("degenerate", {"B"}), single("amino")));
	CHECK_NOTHROW(BuildProfile(Aligned("dna_degenerate", {"-R*"}), single("DNA")));
	// But an unknown one alone calibrates to an infinite mu, which hmmbuild writes
	// and no search takes.
	const std::string infinite = "calibration gave msv_mu -inf, not a finite number";
	ExpectBuildError([&] { BuildProfile(Aligned("unknown", {"X"}), single("amino")); }, infinite, std::nullopt);
	ExpectBuildError([&] { BuildProfile(Aligned("dna_unknown", {"-N*"}), single("DNA")); }, infinite, std::nullopt);

	// Only p7_SingleBuilder needs one. Without single_matrix, or with more
	// sequences, p7_Builder refuses such an alignment in HMMER's words.
	ExpectBuildError([] { BuildProfile(Aligned("gaps", {"-----"}), Amino()); },
	                 "Alignment gaps has no consensus columns w/ > 50% residues - can't build a model.", std::nullopt);
	ExpectBuildError(
	    [&] {
		    BuildProfile(Aligned("stops", {"**", "**"}), single("amino"));
	    },
	    "Alignment stops has no consensus columns w/ > 50% residues - can't build a model.", std::nullopt);
}

TEST_CASE("HMMER build - an alignment HMMER refuses fails with HMMER's message", "[hmmer]") {
	Initialize();
	// With no fragments, each column is a third residues: none is a consensus column.
	ExpectBuildError(
	    [] {
		    BuildProfile(Aligned("nocons", {"A--D--G", "-C--E--", "--C--F-"}),
		                 Amino([](BuildOptions &o) { o.fragment_threshold = 0; }));
	    },
	    "Alignment nocons has no consensus columns w/ > 50% residues - can't build a model.", std::nullopt);
	// Missing data only at a sequence's ends.
	ExpectBuildError(
	    [] {
		    BuildProfile(Aligned("tinside", {"ACDEFGHIK", "AC~EFGHIK"}), Amino());
	    },
	    "msa tinside; sequence b\nhas missing data chars (~) other than at fragment edges", std::nullopt);
	// Matrix names are Easel's, case and all, and each is of one alphabet.
	ExpectBuildError(
	    [] {
		    BuildProfile(Aligned("one", {"ACDEFGHIK"}), Amino([](BuildOptions &o) {
			                 o.single_matrix = true;
			                 o.matrix = "blosum62";
		                 }));
	    },
	    "no matrix named blosum62 is available as a built-in", std::nullopt);
	ExpectBuildError(
	    [] {
		    BuildProfile(Aligned("one", {"ACGTACGT"}), With("DNA", [](BuildOptions &o) {
			                 o.single_matrix = true;
			                 o.matrix = "BLOSUM45";
		                 }));
	    },
	    "no matrix named BLOSUM45 is available as a built-in", std::nullopt);
}

#ifndef __EMSCRIPTEN__
namespace {

// What <build> builds. A throw fails the check, naming <run>, so that a case
// fails on an assertion and goes on to its others.
std::optional<ProfileHmm> Attempt(const std::string &run, const std::function<ProfileHmm()> &build) {
	try {
		return build();
	} catch (const std::exception &e) {
		FAIL_CHECK(run << ": " << e.what());
		return std::nullopt;
	}
}

// A model's fields as text, every bit of a real shown (%a), so that two models
// are the same model when their texts are equal.
std::string Show(const std::string &value);
std::string Show(float value);
std::string Show(const NodeTransitions &t);
template <typename T, typename std::enable_if<std::is_integral<T>::value, int>::type = 0>
std::string Show(T value) {
	return std::to_string(value);
}
template <typename T>
std::string Show(const std::vector<T> &values) {
	std::string text = "[";
	for (const auto &value : values) {
		text += Show(value) + ",";
	}
	return text + "]";
}
template <typename T>
std::string Show(const std::optional<T> &value) {
	return value ? Show(*value) : "NULL";
}
std::string Show(const std::string &value) {
	return "'" + value + "'";
}
std::string Show(float value) {
	char text[32];
	std::snprintf(text, sizeof(text), "%a", static_cast<double>(value));
	return text;
}
std::string Show(const NodeTransitions &t) {
	return Show(std::vector<float> {t.mm, t.mi, t.md, t.im, t.ii, t.dm, t.dd});
}

std::vector<std::pair<std::string, std::string>> Fields(const ProfileHmm &h) {
	return {{"name", Show(h.name)},
	        {"accession", Show(h.accession)},
	        {"description", Show(h.description)},
	        {"length", Show(h.length)},
	        {"alphabet", Show(h.alphabet)},
	        {"format", Show(h.format)},
	        {"max_instance_length", Show(h.max_instance_length)},
	        {"sequence_count", Show(h.sequence_count)},
	        {"effective_sequence_count", Show(h.effective_sequence_count)},
	        {"checksum", Show(h.checksum)},
	        {"gathering_threshold_sequence", Show(h.gathering_threshold_sequence)},
	        {"gathering_threshold_domain", Show(h.gathering_threshold_domain)},
	        {"trusted_cutoff_sequence", Show(h.trusted_cutoff_sequence)},
	        {"trusted_cutoff_domain", Show(h.trusted_cutoff_domain)},
	        {"noise_cutoff_sequence", Show(h.noise_cutoff_sequence)},
	        {"noise_cutoff_domain", Show(h.noise_cutoff_domain)},
	        {"consensus", Show(h.consensus)},
	        {"msv_mu", Show(h.msv_mu)},
	        {"msv_lambda", Show(h.msv_lambda)},
	        {"viterbi_mu", Show(h.viterbi_mu)},
	        {"viterbi_lambda", Show(h.viterbi_lambda)},
	        {"forward_tau", Show(h.forward_tau)},
	        {"forward_lambda", Show(h.forward_lambda)},
	        {"alphabet_size", Show(h.alphabet_size)},
	        {"match_emissions", Show(h.match_emissions)},
	        {"insert_emissions", Show(h.insert_emissions)},
	        {"transitions", Show(h.transitions)},
	        {"node0_insert_emissions", Show(h.node0_insert_emissions)},
	        {"node0_transitions", Show(h.node0_transitions)},
	        {"composition", Show(h.composition)},
	        {"alignment_map", Show(h.alignment_map)},
	        {"reference_annotation", Show(h.reference_annotation)},
	        {"model_mask", Show(h.model_mask)},
	        {"consensus_structure", Show(h.consensus_structure)}};
}

// The first field in which <a> and <b> differ by a bit, or "" when they are
// the same model.
std::string BitDifference(const ProfileHmm &a, const ProfileHmm &b) {
	const auto fields_a = Fields(a);
	const auto fields_b = Fields(b);
	for (size_t i = 0; i < fields_a.size(); i++) {
		if (fields_a[i].second != fields_b[i].second) {
			return fields_a[i].first;
		}
	}
	return "";
}

const std::vector<OracleRow> &OracleRows() {
	static const std::vector<OracleRow> rows = ReadOracle("data/hmmer/hmmbuild_oracle.tsv.gz");
	return rows;
}

const OracleRow &OracleRowOf(const std::string &file, const std::string &run) {
	for (const auto &row : OracleRows()) {
		if (row.at("file") == file && row.at("run") == run) {
			return row;
		}
	}
	FAIL("the oracle has no run " << run << " of " << file);
	throw std::logic_error("unreachable");
}

// The alignment of data/hmmer/<file>.afa, in the file's order, named <name>.
Alignment FixtureAlignment(const std::string &file, const std::string &name) {
	Alignment alignment;
	alignment.name = name;
	for (const auto &sequence : ReadFasta("data/hmmer/" + file + ".afa")) {
		alignment.sequences.push_back({sequence.name, sequence.residues});
	}
	return alignment;
}

// One run of the oracle's file: its alignment, named as its -n names it, and
// its hmmbuild options made into settings.
struct Run {
	Alignment alignment;
	BuildOptions options;
};

Run RunOf(const OracleRow &row) {
	BuildOptions options;
	std::string name;
	std::istringstream in(row.at("options"));
	const auto text = [&in]() {
		std::string v;
		REQUIRE(in >> v);
		return v;
	};
	const auto real = [&text]() {
		return std::stod(text());
	};
	const auto integer = [&text]() {
		return static_cast<int32_t>(std::stol(text()));
	};
	std::string flag;
	while (in >> flag) {
		if (flag == "--informat") {
			REQUIRE(text() == "afa");
		} else if (flag == "-n") {
			name = text();
		} else if (flag == "--amino") {
			options.alphabet = "amino";
		} else if (flag == "--dna") {
			options.alphabet = "DNA";
		} else if (flag == "--rna") {
			options.alphabet = "RNA";
		} else if (flag == "--symfrac") {
			options.symbol_fraction = real();
		} else if (flag == "--fragthresh") {
			options.fragment_threshold = real();
		} else if (flag == "--wpb") {
			options.weighting = Weighting::POSITION_BASED;
		} else if (flag == "--wgsc") {
			options.weighting = Weighting::GSC;
		} else if (flag == "--wblosum") {
			options.weighting = Weighting::BLOSUM;
		} else if (flag == "--wnone") {
			options.weighting = Weighting::NONE;
		} else if (flag == "--wid") {
			options.weighting_identity = real();
		} else if (flag == "--eent") {
			options.effective_weighting = EffectiveWeighting::ENTROPY;
		} else if (flag == "--eclust") {
			options.effective_weighting = EffectiveWeighting::CLUSTER;
		} else if (flag == "--enone") {
			options.effective_weighting = EffectiveWeighting::NONE;
		} else if (flag == "--eset") {
			options.effective_sequence_count = real();
		} else if (flag == "--ere") {
			options.relative_entropy = real();
		} else if (flag == "--esigma") {
			options.entropy_sigma = real();
		} else if (flag == "--eid") {
			options.cluster_identity = real();
		} else if (flag == "--pnone") {
			options.prior = Prior::NONE;
		} else if (flag == "--plaplace") {
			options.prior = Prior::LAPLACE;
		} else if (flag == "--singlemx") {
			options.single_matrix = true;
		} else if (flag == "--mx") {
			options.matrix = text();
		} else if (flag == "--popen") {
			options.gap_open = real();
		} else if (flag == "--pextend") {
			options.gap_extend = real();
		} else if (flag == "--EmL") {
			options.msv_length = integer();
		} else if (flag == "--EmN") {
			options.msv_count = integer();
		} else if (flag == "--EvL") {
			options.viterbi_length = integer();
		} else if (flag == "--EvN") {
			options.viterbi_count = integer();
		} else if (flag == "--EfL") {
			options.forward_length = integer();
		} else if (flag == "--EfN") {
			options.forward_count = integer();
		} else if (flag == "--Eft") {
			options.forward_tail_mass = real();
		} else if (flag == "--seed") {
			options.seed = integer();
		} else if (flag == "--w_beta") {
			options.window_beta = real();
		} else if (flag == "--w_length") {
			options.window_length = integer();
		} else if (flag == "--maxinsertlen") {
			options.max_insert_length = integer();
		} else {
			FAIL("no setting stands for hmmbuild's " << flag);
		}
	}
	REQUIRE(!name.empty());
	return {FixtureAlignment(row.at("file"), name), options};
}

// The numbers of one of the oracle's fields: a value, or a list of them, the
// lists' brackets dropped.
std::vector<double> Items(const std::string &text) {
	std::vector<double> items;
	std::string item;
	for (char c : text + ",") {
		if (c == '[' || c == ']') {
			continue;
		}
		if (c != ',') {
			item += c;
		} else if (!item.empty()) {
			items.push_back(std::stod(item));
			item.clear();
		}
	}
	return items;
}

// A model's field as numbers, for comparing with the oracle's.
using Numbers = std::optional<std::vector<double>>;
Numbers NumbersOf(const NodeTransitions &t);
Numbers NumbersOf(const std::vector<NodeTransitions> &nodes);
template <typename T>
Numbers NumbersOf(const T &value) {
	return std::vector<double> {static_cast<double>(value)};
}
template <typename T>
Numbers NumbersOf(const std::vector<T> &values) {
	return std::vector<double>(values.begin(), values.end());
}
template <typename T>
Numbers NumbersOf(const std::optional<T> &value) {
	if (!value) {
		return std::nullopt;
	}
	return NumbersOf(*value);
}
Numbers NumbersOf(const NodeTransitions &t) {
	return std::vector<double> {t.mm, t.mi, t.md, t.im, t.ii, t.dm, t.dd};
}
Numbers NumbersOf(const std::vector<NodeTransitions> &nodes) {
	std::vector<double> all;
	for (const auto &t : nodes) {
		all.insert(all.end(), {t.mm, t.mi, t.md, t.im, t.ii, t.dm, t.dd});
	}
	return all;
}

// How a field's numbers are compared: integers exactly, reals within 4 units in
// the last place of a FLOAT, at a magnitude of at least 1.
enum class Kind { EXACT, REAL };

// The name hmmbuild gives <run>'s model: its -n, but for a model of one
// sequence under --singlemx, which p7_SingleBuilder names after that sequence
// (src/p7_builder.c). build_hmm names every model by its alignment instead, so
// that a model's name is its group's.
std::string HmmbuildName(const Run &run) {
	const bool by_matrix = run.options.single_matrix.value_or(false) && run.alignment.sequences.size() == 1;
	return by_matrix ? run.alignment.sequences.front().name : run.alignment.name;
}

// The first of the oracle's 33 columns in which <h> differs from <row>, with
// the values, or "" when it differs in none. hmm_name is compared with <name>,
// the name <h> was built under, not with the oracle's (HmmbuildName says why),
// and not at all when <name> is nullopt.
std::string Difference(const ProfileHmm &h, const OracleRow &row, const std::optional<std::string> &name) {
	std::ostringstream found;
	found.precision(9);
	size_t compared = 0;
	const auto text = [&](const char *column, const std::optional<std::string> &built) {
		compared++;
		const std::string &expected = row.at(column);
		const bool same = expected.empty() ? !built.has_value() : (built && *built == expected);
		if (found.tellp() == 0 && !same) {
			found << column << ": built " << (built ? "'" + *built + "'" : "NULL") << ", oracle "
			      << (expected.empty() ? "NULL" : "'" + expected + "'");
		}
	};
	const auto numbers = [&](const char *column, const Numbers &built, Kind kind) {
		compared++;
		if (found.tellp() != 0) {
			return;
		}
		const std::string &expected_text = row.at(column);
		if (expected_text.empty() || !built) {
			if (expected_text.empty() != !built) {
				found << column << ": built " << (built ? "a value" : "NULL") << ", oracle "
				      << (expected_text.empty() ? "NULL" : expected_text.substr(0, 40));
			}
			return;
		}
		const std::vector<double> expected = Items(expected_text);
		if (expected.size() != built->size()) {
			found << column << ": built " << built->size() << " values, oracle " << expected.size();
			return;
		}
		for (size_t i = 0; i < expected.size(); i++) {
			const double a = (*built)[i];
			const double e = expected[i];
			const bool near = kind == Kind::EXACT ? a == e : std::fabs(a - e) <= 5e-7 * std::max(std::fabs(e), 1.0);
			if (!near) {
				found << column << " value " << i << ": built " << a << ", oracle " << e;
				return;
			}
		}
	};
	compared++;
	if (name && found.tellp() == 0 && h.name != *name) {
		found << "hmm_name: built '" << h.name << "', expected '" << *name << "'";
	}
	text("hmm_accession", h.accession);
	text("hmm_description", h.description);
	numbers("hmm_length", NumbersOf(h.length), Kind::EXACT);
	text("alphabet", h.alphabet);
	text("format", h.format);
	numbers("max_instance_length", NumbersOf(h.max_instance_length), Kind::EXACT);
	numbers("sequence_count", NumbersOf(h.sequence_count), Kind::EXACT);
	numbers("effective_sequence_count", NumbersOf(h.effective_sequence_count), Kind::REAL);
	numbers("checksum", NumbersOf(h.checksum), Kind::EXACT);
	numbers("gathering_threshold_sequence", NumbersOf(h.gathering_threshold_sequence), Kind::REAL);
	numbers("gathering_threshold_domain", NumbersOf(h.gathering_threshold_domain), Kind::REAL);
	numbers("trusted_cutoff_sequence", NumbersOf(h.trusted_cutoff_sequence), Kind::REAL);
	numbers("trusted_cutoff_domain", NumbersOf(h.trusted_cutoff_domain), Kind::REAL);
	numbers("noise_cutoff_sequence", NumbersOf(h.noise_cutoff_sequence), Kind::REAL);
	numbers("noise_cutoff_domain", NumbersOf(h.noise_cutoff_domain), Kind::REAL);
	text("consensus", h.consensus);
	numbers("msv_mu", NumbersOf(h.msv_mu), Kind::REAL);
	numbers("msv_lambda", NumbersOf(h.msv_lambda), Kind::REAL);
	numbers("viterbi_mu", NumbersOf(h.viterbi_mu), Kind::REAL);
	numbers("viterbi_lambda", NumbersOf(h.viterbi_lambda), Kind::REAL);
	numbers("forward_tau", NumbersOf(h.forward_tau), Kind::REAL);
	numbers("forward_lambda", NumbersOf(h.forward_lambda), Kind::REAL);
	numbers("match_emissions", NumbersOf(h.match_emissions), Kind::REAL);
	numbers("insert_emissions", NumbersOf(h.insert_emissions), Kind::REAL);
	numbers("transitions", NumbersOf(h.transitions), Kind::REAL);
	numbers("node0_insert_emissions", NumbersOf(h.node0_insert_emissions), Kind::REAL);
	numbers("node0_transitions", NumbersOf(h.node0_transitions), Kind::REAL);
	numbers("composition", NumbersOf(h.composition), Kind::REAL);
	numbers("alignment_map", NumbersOf(h.alignment_map), Kind::EXACT);
	text("reference_annotation", h.reference_annotation);
	text("model_mask", h.model_mask);
	text("consensus_structure", h.consensus_structure);
	// The oracle's file, run and options, then a model's columns: each compared.
	if (found.tellp() == 0 && compared != row.size() - 3) {
		found << "compared " << compared << " of the oracle's " << row.size() - 3 << " columns";
	}
	return found.str();
}

std::optional<ProfileHmm> Built(const std::string &file, const std::string &name, const BuildOptions &options) {
	const Alignment alignment = FixtureAlignment(file, name);
	return Attempt(file, [&] { return BuildProfile(alignment, options); });
}

} // namespace

TEST_CASE("HMMER build - each fixture's model is hmmbuild's", "[hmmer]") {
	Initialize();
	size_t compared = 0;
	for (const auto &row : OracleRows()) {
		if (row.at("run") != "default") {
			continue;
		}
		INFO(row.at("file"));
		const Run run = RunOf(row);
		CHECK(row.at("hmm_name") == HmmbuildName(run));
		const auto built = Attempt(row.at("file"), [&] { return BuildProfile(run.alignment, run.options); });
		if (built) {
			CHECK(Difference(*built, row, run.alignment.name) == "");
		}
		compared++;
	}
	CHECK(compared == 17);
}

TEST_CASE("HMMER build - each option's model is hmmbuild's, and differs from the default's", "[hmmer]") {
	Initialize();
	size_t compared = 0;
	size_t renamed = 0; // runs whose model hmmbuild names after its one sequence
	for (const auto &row : OracleRows()) {
		if (row.at("run") == "default") {
			continue;
		}
		INFO(row.at("file") << " " << row.at("run"));
		const Run run = RunOf(row);
		CHECK(row.at("hmm_name") == HmmbuildName(run));
		renamed += HmmbuildName(run) != run.alignment.name;
		const auto built = Attempt(row.at("run"), [&] { return BuildProfile(run.alignment, run.options); });
		if (built) {
			CHECK(Difference(*built, row, run.alignment.name) == "");
			// Or the option made no difference here, and is not tested. The
			// names are not compared: they alone don't make an option tested.
			CHECK(Difference(*built, OracleRowOf(row.at("file"), "default"), std::nullopt) != "");
		}
		compared++;
	}
	CHECK(compared == 37);
	CHECK(renamed == 5);
}

TEST_CASE("HMMER build - each built-in amino matrix gives one sequence's model emissions of its own", "[hmmer]") {
	Initialize();
	const std::vector<std::string> matrices = {"PAM30",    "PAM70",    "PAM120",   "PAM240",  "BLOSUM45",
	                                           "BLOSUM50", "BLOSUM62", "BLOSUM80", "BLOSUM90"};
	std::vector<std::pair<std::string, ProfileHmm>> models;
	for (const auto &matrix : matrices) {
		const auto built = Built("single", "single", Amino([&matrix](BuildOptions &o) {
			                         o.single_matrix = true;
			                         o.matrix = matrix;
		                         }));
		if (built) {
			models.emplace_back(matrix, *built);
		}
	}
	REQUIRE(models.size() == matrices.size());
	for (size_t i = 0; i < models.size(); i++) {
		for (size_t j = i + 1; j < models.size(); j++) {
			INFO(models[i].first << " and " << models[j].first);
			CHECK(models[i].second.match_emissions != models[j].second.match_emissions);
		}
	}
	// The oracle's two: BLOSUM62, hmmbuild's default, given by name, and --mx BLOSUM45.
	const auto model = [&models](const std::string &matrix) {
		for (const auto &m : models) {
			if (m.first == matrix) {
				return m.second;
			}
		}
		FAIL("no model of " << matrix);
		throw std::logic_error("unreachable");
	};
	CHECK(Difference(model("BLOSUM62"), OracleRowOf("single", "single_matrix"), "single") == "");
	CHECK(Difference(model("BLOSUM45"), OracleRowOf("single", "single_matrix_mx"), "single") == "");
}

TEST_CASE("HMMER build - one DNA sequence's model is DNA1's, under matrix BLOSUM62 too, as hmmbuild's", "[hmmer]") {
	Initialize();
	// hmmbuild's --mx defaults to BLOSUM62, and Easel takes an option set to its
	// default as not set: hmmbuild --dna --singlemx --mx BLOSUM62 uses DNA1.
	for (const std::string matrix : {"DNA1", "BLOSUM62"}) {
		INFO(matrix);
		const auto built = Built("single_dna", "single_dna", With("DNA", [&matrix](BuildOptions &o) {
			                         o.single_matrix = true;
			                         o.matrix = matrix;
		                         }));
		if (built) {
			CHECK(Difference(*built, OracleRowOf("single_dna", "single_matrix"), "single_dna") == "");
		}
	}
}

TEST_CASE("HMMER build - gap probabilities are set after calibration, as hmmbuild sets them", "[hmmer]") {
	Initialize();
	// So a model's E-value statistics are those of its transitions before.
	const auto plain = Built("globins4", "globins4", Amino());
	const auto gapped = Built("globins4", "globins4", Amino([](BuildOptions &o) { o.gap_open = 0.1; }));
	REQUIRE(plain);
	REQUIRE(gapped);
	CHECK(Difference(*gapped, OracleRowOf("globins4", "gap_open"), "globins4") == "");
	CHECK(gapped->msv_mu == plain->msv_mu);
	CHECK(gapped->msv_lambda == plain->msv_lambda);
	CHECK(gapped->viterbi_mu == plain->viterbi_mu);
	CHECK(gapped->viterbi_lambda == plain->viterbi_lambda);
	CHECK(gapped->forward_tau == plain->forward_tau);
	CHECK(gapped->forward_lambda == plain->forward_lambda);
	CHECK(gapped->transitions != plain->transitions);
}

TEST_CASE("HMMER build - a model's sequences are taken in the order given", "[hmmer]") {
	Initialize();
	// GSC's tree weights depend on the sequences' order; fn3_reversed is fn3's
	// sequences in reverse.
	const auto gsc = Amino([](BuildOptions &o) { o.weighting = Weighting::GSC; });
	const auto forward = Built("fn3", "fn3", gsc);
	const auto reversed = Built("fn3_reversed", "fn3_reversed", gsc);
	REQUIRE(forward);
	REQUIRE(reversed);
	CHECK(Difference(*forward, OracleRowOf("fn3", "weighting_gsc"), "fn3") == "");
	CHECK(Difference(*reversed, OracleRowOf("fn3_reversed", "weighting_gsc"), "fn3_reversed") == "");
	CHECK(forward->match_emissions != reversed->match_emissions);
}

TEST_CASE("HMMER build - a model is the same built twice, after another, or on another thread", "[hmmer]") {
	Initialize();
	// Calibration reseeds its generator for each model (src/evalues.c), so a
	// builder's earlier models don't change its next.
	const Alignment globins4 = FixtureAlignment("globins4", "globins4");
	const Alignment fn3 = FixtureAlignment("fn3", "fn3");
	const auto once = Attempt("globins4", [&] { return BuildProfile(globins4, Amino()); });
	const auto twice = Attempt("globins4 again", [&] { return BuildProfile(globins4, Amino()); });
	REQUIRE(once);
	REQUIRE(twice);
	CHECK(BitDifference(*once, *twice) == "");

	const auto after = [](const BuildOptions &options, const Alignment &first, const Alignment &second) {
		INFO(second.name << " after " << first.name);
		const auto fresh = Attempt(second.name, [&] { return BuildProfile(second, options); });
		const auto reused = Attempt(second.name + " after " + first.name, [&] {
			ProfileBuilder builder(options);
			builder.Build(first);
			return builder.Build(second);
		});
		if (fresh && reused) {
			CHECK(BitDifference(*fresh, *reused) == "");
		}
	};
	after(Amino(), globins4, fn3);
	// A model of many sequences, then one built by p7_SingleBuilder.
	after(Amino([](BuildOptions &o) { o.single_matrix = true; }), globins4, FixtureAlignment("single", "single"));
	after(With("DNA"), FixtureAlignment("made1_8", "made1_8"), FixtureAlignment("MADE1", "MADE1"));

	std::optional<ProfileHmm> elsewhere;
	std::string failure;
	std::thread([&] {
		try {
			elsewhere = BuildProfile(fn3, Amino());
		} catch (const std::exception &e) {
			failure = e.what();
		}
	}).join();
	const auto here = Attempt("fn3", [&] { return BuildProfile(fn3, Amino()); });
	if (!elsewhere) {
		FAIL_CHECK("fn3 on another thread: " << failure);
	} else if (here) {
		CHECK(BitDifference(*here, *elsewhere) == "");
	}
}
#endif

#endif
