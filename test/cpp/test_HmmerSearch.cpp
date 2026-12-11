#ifdef MIINT_HAS_HMMER
// miint::hmmer's search: CheckSearchOptions, SearchModels and Searcher, which run
// HMMER's hmmsearch in process.
//
// The expected rows are HMMER's own. data/hmmer/hmmsearch_oracle.tsv.gz holds the
// rows of the fork's parity oracle (ext/hmmer/miint/oracle_hmmsearch.c), which runs
// hmmsearch's pipeline, for the tutorial's searches: each pair by default and once
// per setting, with the hmmsearch options the setting stands for
// (data/hmmer/make_hmmsearch_expected.sh). A search here runs on the same models,
// read by ParseProfile and built by BuildModel, and on the same sequences, and is
// thresholded once every sequence is searched, as hmmsearch finishes a search.
//
// The expected rows come from x86-64, whose baseline instruction set has no fused
// multiply-add, so HMMER computes without one. There a real must be within 4 units
// in the last place of a FLOAT, at a magnitude of at least 1: HMMER computes its
// scores in float, and a platform's libm can round a last bit differently. (An
// x86-64 build with fused multiply-adds, such as -march=native, differs as arm64
// does.) On arm64 the compiler fuses multiply-adds, as it does when native HMMER is
// built there, so HMMER's own results differ from x86-64's: on these searches, by up
// to 0.0064 bits in a score or a bias, 0.0046 in a log P-value and 8.4e-7 in a mean
// posterior. There a score, a bias or a log P-value must be within 0.05, and a mean
// posterior within 1e-5, about eight times those: how far a result moves depends on
// the search, and the largest moves come in steps (HMMER's sampled traceback of a
// two-domain sequence), not in proportion to the score. P-values and E-values are
// compared on the log scale HMMER computes them on.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <functional>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

#include "HmmerModel.hpp"
#include "HmmerProfile.hpp"
#include "HmmerSearch.hpp"
#include "hmmer_test_helpers.hpp"

using miint::hmmer::BuildModel;
using miint::hmmer::CheckSearchOptions;
using miint::hmmer::Cutoff;
using miint::hmmer::DomainHit;
using miint::hmmer::FloatList;
using miint::hmmer::FloatLists;
using miint::hmmer::Initialize;
using miint::hmmer::Model;
using miint::hmmer::ModelRow;
using miint::hmmer::RangeWork;
using miint::hmmer::Searcher;
using miint::hmmer::SearchModels;
using miint::hmmer::SearchOptions;
using miint::hmmer::SequenceError;
using miint::hmmer::TransitionsRow;
using miint_test::RowOf;
using miint_test::Transitions;
#ifndef __EMSCRIPTEN__
using miint_test::ReadFile;
#endif

namespace {

// <residues> probabilities that sum to exactly 1: 1/residues each for DNA's 4,
// and for amino's 20, 1/16 for the first 16 and 0 for the rest.
FloatList Distribution(int residues) {
	const int nonzero = residues == 20 ? 16 : residues;
	FloatList values;
	for (int x = 0; x < residues; x++) {
		values.emplace_back(x < nonzero ? 1.0f / static_cast<float>(nonzero) : 0.0f);
	}
	return values;
}

// A valid two-node model of <alphabet> (DNA or amino), with statistics and no
// cutoffs, for the tests that need a model but not HMMER's results.
ModelRow SmallModel(const std::string &name, const std::string &alphabet) {
	const int residues = alphabet == "amino" ? 20 : 4;
	ModelRow row;
	row.hmm_name = name;
	row.hmm_length = 2;
	row.alphabet = alphabet;
	row.consensus = alphabet == "amino" ? "AC" : "ac";
	row.msv_mu = -8.5f;
	row.msv_lambda = 0.75f;
	row.viterbi_mu = -9.25f;
	row.viterbi_lambda = 0.75f;
	row.forward_tau = -3.5f;
	row.forward_lambda = 0.75f;
	row.match_emissions = FloatLists {Distribution(residues), Distribution(residues)};
	row.insert_emissions = FloatLists {Distribution(residues), Distribution(residues)};
	row.transitions =
	    std::vector<std::optional<TransitionsRow>> {Transitions(0.75f, 0.125f, 0.125f, 0.5f, 0.5f, 0.75f, 0.25f),
	                                                Transitions(0.875f, 0.125f, 0.0f, 0.5f, 0.5f, 1.0f, 0.0f)};
	row.node0_insert_emissions = Distribution(residues);
	row.node0_transitions = Transitions(0.875f, 0.0625f, 0.0625f, 0.5f, 0.5f, 1.0f, 0.0f);
	return row;
}

std::vector<Model> Models(const std::vector<ModelRow> &rows) {
	std::vector<Model> models;
	for (const auto &row : rows) {
		models.push_back(BuildModel(row));
	}
	return models;
}

SearchOptions WithZ(double z) {
	SearchOptions options;
	options.z = z;
	return options;
}

// <call> throws an exception of type E whose what() is <message>.
template <typename E>
void ExpectThrows(const std::function<void()> &call, const std::string &message) {
	try {
		call();
	} catch (const E &e) {
		CHECK(std::string(e.what()) == message);
		return;
	} catch (const std::exception &e) {
		FAIL_CHECK("expected \"" << message << "\", got: " << e.what());
		return;
	}
	FAIL_CHECK("nothing was thrown; expected \"" << message << "\"");
}

void ExpectOptionsError(const SearchOptions &options, const std::string &message) {
	ExpectThrows<std::invalid_argument>([&] { CheckSearchOptions(options); }, message);
}

// What a search's check throws to end it, as DuckDB's interrupt check throws
// when a query is cancelled or past its deadline.
struct Stop : std::runtime_error {
	Stop() : std::runtime_error("stop") {
	}
};

#ifndef __EMSCRIPTEN__
// A hit, every field spelled out, reals in hexadecimal: two hits are the same
// when their texts are.
std::string Text(const DomainHit &h) {
	char text[1024];
	std::snprintf(
	    text, sizeof(text), "%zu %llu %a %a %a %a %a %d %d %d %a %a %a %a %a %a %d %d %a %lld %lld %lld %lld %lld %lld",
	    h.model, static_cast<unsigned long long>(h.sequence), h.sequence_bit_score, h.sequence_bias,
	    h.sequence_log_pvalue, h.sequence_pvalue, h.sequence_evalue, h.sequence_included ? 1 : 0, h.domain_count,
	    h.domain_index, h.domain_bit_score, h.domain_bias, h.domain_log_pvalue, h.domain_pvalue, h.domain_i_evalue,
	    h.domain_c_evalue, h.domain_reported ? 1 : 0, h.domain_included ? 1 : 0, h.domain_mean_posterior,
	    static_cast<long long>(h.hmm_start), static_cast<long long>(h.hmm_stop), static_cast<long long>(h.position),
	    static_cast<long long>(h.stop_position), static_cast<long long>(h.envelope_position),
	    static_cast<long long>(h.envelope_stop_position));
	return text;
}

// A C string a test prints: "NULL" for none.
std::string Describe(const char *text) {
	return text ? std::string(text) : "NULL";
}

std::vector<std::string> Lines(const std::string &text) {
	std::vector<std::string> lines;
	std::istringstream in(text);
	std::string line;
	while (std::getline(in, line)) {
		lines.push_back(line);
	}
	return lines;
}

// The one model in a model file of data/hmmer/, built from read_hmm's values.
Model FixtureModel(const std::string &name) {
	return BuildModel(RowOf(miint::hmmer::ParseProfile(ReadFile("data/hmmer/" + name + ".hmm.gz"))));
}

struct Sequence {
	std::string name;
	std::string residues;
};

// A FASTA file's records: each name is its header's first word, as HMMER and
// read_fastx take it.
std::vector<Sequence> ReadFasta(const std::string &path) {
	std::vector<Sequence> sequences;
	for (const auto &line : Lines(ReadFile(path))) {
		if (!line.empty() && line[0] == '>') {
			sequences.push_back({line.substr(1, line.find_first_of(" \t") - 1), ""});
		} else {
			REQUIRE(!sequences.empty());
			sequences.back().residues += line;
		}
	}
	return sequences;
}

// One row of the oracle's file, field by name.
using OracleRow = std::map<std::string, std::string>;

const std::vector<OracleRow> &OracleRows() {
	static const std::vector<OracleRow> rows = [] {
		std::vector<OracleRow> all;
		const std::vector<std::string> lines = Lines(ReadFile("data/hmmer/hmmsearch_oracle.tsv.gz"));
		const auto split = [](const std::string &line) {
			std::vector<std::string> fields;
			size_t start = 0;
			while (true) {
				const size_t tab = line.find('\t', start);
				fields.push_back(line.substr(start, tab == std::string::npos ? std::string::npos : tab - start));
				if (tab == std::string::npos) {
					return fields;
				}
				start = tab + 1;
			}
		};
		const std::vector<std::string> header = split(lines.at(0));
		for (size_t i = 1; i < lines.size(); i++) {
			const std::vector<std::string> fields = split(lines[i]);
			REQUIRE(fields.size() == header.size());
			OracleRow row;
			for (size_t f = 0; f < fields.size(); f++) {
				row[header[f]] = fields[f];
			}
			all.push_back(std::move(row));
		}
		return all;
	}();
	return rows;
}

double Real(const OracleRow &row, const char *field) {
	return std::stod(row.at(field));
}
int64_t Integer(const OracleRow &row, const char *field) {
	return std::stoll(row.at(field));
}

// Whether HMMER fuses multiply-adds here: on arm64.
#if defined(__aarch64__)
constexpr bool kFused = true;
#else
constexpr bool kFused = false;
#endif

bool NearWithin(double actual, double expected, double fused_tolerance) {
	return std::fabs(actual - expected) <= (kFused ? fused_tolerance : 5e-7 * std::max(std::fabs(expected), 1.0));
}
// A score or a bias, in bits, or a log P-value.
bool Near(double actual, double expected) {
	return NearWithin(actual, expected, 0.05);
}
// A mean posterior probability.
bool NearPosterior(double actual, double expected) {
	return NearWithin(actual, expected, 1e-5);
}
bool NearLog(double actual, double expected) {
	if (expected == 0) {
		return actual == 0;
	}
	return actual > 0 && expected > 0 && Near(std::log(actual), std::log(expected));
}

// "" when <hit> holds the oracle's <expected> values; otherwise the first field
// that differs.
std::string Difference(const DomainHit &hit, const OracleRow &expected) {
	const auto real = [&](const char *field, double actual, bool (*near)(double, double)) -> std::string {
		const double e = Real(expected, field);
		if (near(actual, e)) {
			return "";
		}
		std::ostringstream text;
		text.precision(17);
		text << field << ": " << actual << ", expected " << e;
		return text.str();
	};
	const auto integer = [&](const char *field, int64_t actual) -> std::string {
		const int64_t e = Integer(expected, field);
		return actual == e ? ""
		                   : std::string(field) + ": " + std::to_string(actual) + ", expected " + std::to_string(e);
	};
	std::string d;
	if (!(d = real("sequence_bit_score", hit.sequence_bit_score, Near)).empty() ||
	    !(d = real("sequence_bias", hit.sequence_bias, Near)).empty() ||
	    !(d = real("sequence_log_pvalue", hit.sequence_log_pvalue, Near)).empty() ||
	    !(d = real("sequence_pvalue", hit.sequence_pvalue, NearLog)).empty() ||
	    !(d = real("sequence_evalue", hit.sequence_evalue, NearLog)).empty() ||
	    !(d = integer("sequence_included", hit.sequence_included ? 1 : 0)).empty() ||
	    !(d = integer("domain_count", hit.domain_count)).empty() ||
	    !(d = real("domain_bit_score", hit.domain_bit_score, Near)).empty() ||
	    !(d = real("domain_bias", hit.domain_bias, Near)).empty() ||
	    !(d = real("domain_log_pvalue", hit.domain_log_pvalue, Near)).empty() ||
	    !(d = real("domain_pvalue", hit.domain_pvalue, NearLog)).empty() ||
	    !(d = real("domain_i_evalue", hit.domain_i_evalue, NearLog)).empty() ||
	    !(d = real("domain_mean_posterior", hit.domain_mean_posterior, NearPosterior)).empty() ||
	    !(d = integer("hmm_start", hit.hmm_start)).empty() || !(d = integer("hmm_stop", hit.hmm_stop)).empty() ||
	    !(d = integer("position", hit.position)).empty() ||
	    !(d = integer("stop_position", hit.stop_position)).empty() ||
	    !(d = integer("envelope_position", hit.envelope_position)).empty() ||
	    !(d = integer("envelope_stop_position", hit.envelope_stop_position)).empty()) {
		return d;
	}
	if (!(d = real("domain_c_evalue", hit.domain_c_evalue, NearLog)).empty() ||
	    !(d = integer("hmmer_domain_reported", hit.domain_reported ? 1 : 0)).empty() ||
	    !(d = integer("hmmer_domain_included", hit.domain_included ? 1 : 0)).empty()) {
		return d;
	}
	return "";
}

// A search's rows, by model name, read_id and domain index: every sequence
// searched, then the search thresholded.
using Key = std::tuple<std::string, std::string, int32_t>;

std::map<Key, DomainHit> SearchAll(const SearchModels &models, const std::vector<Sequence> &sequences) {
	Searcher searcher(models);
	std::vector<DomainHit> hits;
	for (uint64_t s = 0; s < sequences.size(); s++) {
		searcher.Search(sequences[s].residues, s, hits);
	}
	models.Threshold(sequences.size(), hits);
	std::map<Key, DomainHit> rows;
	for (const auto &hit : hits) {
		const Key key {models.Name(hit.model), sequences[hit.sequence].name, hit.domain_index};
		REQUIRE(rows.emplace(key, hit).second);
	}
	return rows;
}

// <actual> holds the oracle's rows for <runs> (each a pair and a run name), and
// no others.
void CheckOracleRows(const std::map<Key, DomainHit> &actual,
                     const std::vector<std::pair<std::string, std::string>> &runs) {
	std::map<Key, const OracleRow *> expected;
	for (const auto &row : OracleRows()) {
		for (const auto &run : runs) {
			if (row.at("pair") == run.first && row.at("run") == run.second) {
				const Key key {row.at("hmm_name"), row.at("read_id"),
				               static_cast<int32_t>(std::stoi(row.at("domain_index")))};
				REQUIRE(expected.emplace(key, &row).second);
			}
		}
	}
	for (const auto &e : expected) {
		INFO(std::get<0>(e.first) << " " << std::get<1>(e.first) << " domain " << std::get<2>(e.first));
		const auto found = actual.find(e.first);
		if (found == actual.end()) {
			FAIL_CHECK("missing");
			continue;
		}
		CHECK(Difference(found->second, *e.second) == "");
	}
	for (const auto &a : actual) {
		INFO(std::get<0>(a.first) << " " << std::get<1>(a.first) << " domain " << std::get<2>(a.first));
		CHECK(expected.count(a.first) == 1);
	}
}

// A run's hmmsearch options, as data/hmmer/make_hmmsearch_expected.sh gives
// them, made into settings. Without -Z, Z is left to the search, as hmmsearch
// leaves it.
SearchOptions OptionsOf(const std::string &hmmer_options) {
	SearchOptions options;
	std::istringstream in(hmmer_options);
	std::string flag;
	const auto value = [&in]() {
		std::string v;
		REQUIRE(in >> v);
		return std::stod(v);
	};
	while (in >> flag) {
		if (flag == "-Z") {
			options.z = value();
		} else if (flag == "--domZ") {
			options.domain_z = value();
		} else if (flag == "--seed") {
			options.seed = static_cast<int64_t>(value());
		} else if (flag == "-E") {
			options.max_evalue = value();
		} else if (flag == "-T") {
			options.min_bit_score = value();
		} else if (flag == "--incE") {
			options.include_max_evalue = value();
		} else if (flag == "--incT") {
			options.include_min_bit_score = value();
		} else if (flag == "--cut_ga") {
			options.cutoff = Cutoff::GATHERING;
		} else if (flag == "--cut_tc") {
			options.cutoff = Cutoff::TRUSTED;
		} else if (flag == "--cut_nc") {
			options.cutoff = Cutoff::NOISE;
		} else if (flag == "--max") {
			options.max_sensitivity = true;
		} else if (flag == "--F1") {
			options.msv_threshold = value();
		} else if (flag == "--F2") {
			options.viterbi_threshold = value();
		} else if (flag == "--F3") {
			options.forward_threshold = value();
		} else if (flag == "--nobias") {
			options.bias_filter = false;
		} else if (flag == "--nonull2") {
			options.null2 = false;
		} else {
			FAIL("unknown hmmsearch option " << flag);
		}
	}
	return options;
}
#endif

} // namespace

TEST_CASE("HMMER search - settings are checked as HMMER checks its options", "[hmmer]") {
	SearchOptions defaults;
	CHECK_NOTHROW(CheckSearchOptions(defaults));

	// Each range.
	const auto with = [](const std::function<void(SearchOptions &)> &change) {
		SearchOptions options;
		change(options);
		return options;
	};
	ExpectOptionsError(with([](SearchOptions &o) { o.z = 0; }), "z must be > 0 (got 0)");
	ExpectOptionsError(with([](SearchOptions &o) { o.z = std::nan(""); }), "z must be > 0 (got nan)");
	ExpectOptionsError(with([](SearchOptions &o) { o.domain_z = -1; }), "domain_z must be > 0 (got -1)");
	ExpectOptionsError(with([](SearchOptions &o) { o.max_evalue = 0; }), "max_evalue must be > 0 (got 0)");
	ExpectOptionsError(with([](SearchOptions &o) { o.include_max_evalue = -0.5; }),
	                   "include_max_evalue must be > 0 (got -0.5)");
	for (int64_t seed : {int64_t(0), int64_t(-1)}) {
		ExpectOptionsError(with([seed](SearchOptions &o) { o.seed = seed; }),
		                   "seed must be > 0 (got " + std::to_string(seed) +
		                       "): HMMER takes 0 to mean an arbitrary seed, so results would vary between runs");
	}
	ExpectOptionsError(with([](SearchOptions &o) { o.msv_threshold = 0; }), "msv_threshold must be in (0, 1] (got 0)");
	ExpectOptionsError(with([](SearchOptions &o) { o.viterbi_threshold = 1.5; }),
	                   "viterbi_threshold must be in (0, 1] (got 1.5)");
	ExpectOptionsError(with([](SearchOptions &o) { o.forward_threshold = -1e-5; }),
	                   "forward_threshold must be in (0, 1] (got -1e-05)");

	// The bounds themselves, and the thresholds by score, which take any real.
	CHECK_NOTHROW(CheckSearchOptions(with([](SearchOptions &o) {
		o.msv_threshold = 1;
		o.viterbi_threshold = 1;
		o.forward_threshold = 1;
		o.min_bit_score = -5;
		o.include_min_bit_score = -5;
		o.seed = 1;
	})));

	// Each exclusion, as HMMER's options exclude each other.
	ExpectOptionsError(with([](SearchOptions &o) {
		                   o.max_evalue = 1;
		                   o.min_bit_score = 20;
	                   }),
	                   "max_evalue and min_bit_score exclude each other, as HMMER's -E and -T do");
	ExpectOptionsError(
	    with([](SearchOptions &o) {
		    o.include_max_evalue = 1;
		    o.include_min_bit_score = 20;
	    }),
	    "include_max_evalue and include_min_bit_score exclude each other, as HMMER's --incE and --incT do");
	const std::vector<std::pair<std::string, std::function<void(SearchOptions &)>>> thresholds = {
	    {"max_evalue",
	     [](SearchOptions &o) {
		     o.max_evalue = 1;
	     }},
	    {"min_bit_score",
	     [](SearchOptions &o) {
		     o.min_bit_score = 20;
	     }},
	    {"include_max_evalue",
	     [](SearchOptions &o) {
		     o.include_max_evalue = 1;
	     }},
	    {"include_min_bit_score",
	     [](SearchOptions &o) {
		     o.include_min_bit_score = 20;
	     }},
	};
	for (const auto &threshold : thresholds) {
		ExpectOptionsError(with([&threshold](SearchOptions &o) {
			                   o.cutoff = Cutoff::TRUSTED;
			                   threshold.second(o);
		                   }),
		                   "cutoff excludes " + threshold.first +
		                       ": the model's cutoffs take the place of the reporting and inclusion thresholds");
	}
	const std::vector<std::pair<std::string, std::function<void(SearchOptions &)>>> filters = {
	    {"msv_threshold",
	     [](SearchOptions &o) {
		     o.msv_threshold = 0.5;
	     }},
	    {"viterbi_threshold",
	     [](SearchOptions &o) {
		     o.viterbi_threshold = 0.5;
	     }},
	    {"forward_threshold",
	     [](SearchOptions &o) {
		     o.forward_threshold = 0.5;
	     }},
	    {"bias_filter",
	     [](SearchOptions &o) {
		     o.bias_filter = true;
	     }},
	};
	for (const auto &filter : filters) {
		ExpectOptionsError(with([&filter](SearchOptions &o) {
			                   o.max_sensitivity = true;
			                   filter.second(o);
		                   }),
		                   "max_sensitivity excludes " + filter.first + ": it turns every filter off");
		// max_sensitivity false turns nothing off.
		CHECK_NOTHROW(CheckSearchOptions(with([&filter](SearchOptions &o) {
			o.max_sensitivity = false;
			filter.second(o);
		})));
	}
}

TEST_CASE("HMMER search - an empty sequence, or a character outside the alphabet, is an error", "[hmmer]") {
	Initialize();
	const SearchModels models(Models({SmallModel("small", "DNA")}), WithZ(1));
	Searcher searcher(models);
	std::vector<DomainHit> hits;
	ExpectThrows<SequenceError>([&] { searcher.Search("", 0, hits); }, "is empty");
	ExpectThrows<SequenceError>([&] { searcher.Search("ACG1T", 0, hits); },
	                            "has '1' at position 4, not a residue of alphabet DNA");
	// Easel's alphabet takes either case, and DNA's ambiguity codes.
	CHECK_NOTHROW(searcher.Search("acgtNRY", 0, hits));
	// An amino acid isn't a nucleotide.
	ExpectThrows<SequenceError>([&] { searcher.Search("ACGTE", 0, hits); },
	                            "has 'E' at position 5, not a residue of alphabet DNA");
}

// The characters hmmsearch's FASTA reader takes, and no whitespace: that reader skips
// whitespace between lines, but a skipped character would shift every position after it.
TEST_CASE("HMMER search - a sequence takes the characters hmmsearch's FASTA reader takes", "[hmmer]") {
	Initialize();
	const SearchModels models(Models({SmallModel("small", "DNA")}), WithZ(1));
	Searcher searcher(models);
	std::vector<DomainHit> hits;
	// The gap synonyms '.' and '_', the nonresidue '*' and the missing-data '~'.
	for (const char *sequence : {"AC.GT", "AC_GT", "AC*GT", "AC~GT", "ACGT*"}) {
		INFO(sequence);
		CHECK_NOTHROW(searcher.Search(sequence, 0, hits));
	}
	// The gap itself, which the reader refuses.
	ExpectThrows<SequenceError>([&] { searcher.Search("ACG-T", 0, hits); },
	                            "has '-' at position 4, not a residue of alphabet DNA");
	ExpectThrows<SequenceError>([&] { searcher.Search("ACG T", 0, hits); },
	                            "has ' ' at position 4, not a residue of alphabet DNA");
	ExpectThrows<SequenceError>([&] { searcher.Search("ACG\tT", 0, hits); },
	                            "has byte 0x09 at position 4, not a residue of alphabet DNA");
	ExpectThrows<SequenceError>([&] { searcher.Search("ACGT\r", 0, hits); },
	                            "has byte 0x0D at position 5, not a residue of alphabet DNA");
	ExpectThrows<SequenceError>([&] { searcher.Search("ACGT\n", 0, hits); },
	                            "has byte 0x0A at position 5, not a residue of alphabet DNA");
	// A byte outside ASCII: the first of UTF-8's e acute.
	ExpectThrows<SequenceError>([&] { searcher.Search("ACG\xc3\xa9T", 0, hits); },
	                            "has byte 0xC3 at position 4, not a residue of alphabet DNA");
}

TEST_CASE("HMMER search - a sequence of at most 100000 residues is searched, as HMMER's pipeline takes", "[hmmer]") {
	Initialize();
	const SearchModels models(Models({SmallModel("small", "DNA")}), WithZ(1));
	Searcher searcher(models);
	std::vector<DomainHit> hits;
	CHECK_NOTHROW(searcher.Search(std::string(100000, 'A'), 0, hits));
	ExpectThrows<SequenceError>([&] { searcher.Search(std::string(100001, 'A'), 0, hits); },
	                            "has 100001 residues; HMMER's search takes at most 100000");
}

TEST_CASE("HMMER search - models of two alphabets are refused, naming one of each", "[hmmer]") {
	Initialize();
	ExpectThrows<std::invalid_argument>(
	    [] {
		    SearchModels models(
		        Models({SmallModel("dna_1", "DNA"), SmallModel("dna_2", "DNA"), SmallModel("amino_1", "amino")}),
		        WithZ(1));
	    },
	    "Model 'dna_1' is DNA and model 'amino_1' is amino: a search's models share one alphabet");
}

TEST_CASE("HMMER search - a cutoff a model lacks is refused, naming the model", "[hmmer]") {
	Initialize();
	const std::vector<std::tuple<Cutoff, std::string, std::string>> cutoffs = {
	    {Cutoff::GATHERING, "gathering", "gathering_threshold"},
	    {Cutoff::TRUSTED, "trusted", "trusted_cutoff"},
	    {Cutoff::NOISE, "noise", "noise_cutoff"},
	};
	for (const auto &cutoff : cutoffs) {
		SearchOptions options = WithZ(1);
		options.cutoff = std::get<0>(cutoff);
		const std::string column = std::get<2>(cutoff);
		ExpectThrows<std::invalid_argument>([&] { SearchModels models(Models({SmallModel("small", "DNA")}), options); },
		                                    "Model 'small' has no " + std::get<1>(cutoff) + " cutoff: its " + column +
		                                        "_sequence and " + column + "_domain are NULL");
	}
}

TEST_CASE("HMMER search - with no models, a search returns nothing", "[hmmer]") {
	Initialize();
	const SearchModels models({}, WithZ(1));
	CHECK(models.Size() == 0);
	Searcher searcher(models);
	std::vector<DomainHit> hits;
	searcher.Search("ACGT", 0, hits);
	CHECK(hits.empty());
}

// A search checks before each model, so that a cancelled query, or one past its
// deadline, waits for one model against one sequence, not for the sequence
// against every model: against all of Pfam, one long protein takes seconds.
TEST_CASE("HMMER search - the check runs before each model, and what it throws ends the search", "[hmmer]") {
	Initialize();
	const SearchModels models(Models({SmallModel("a", "amino"), SmallModel("b", "amino"), SmallModel("c", "amino")}),
	                          WithZ(1));
	Searcher searcher(models);
	std::vector<DomainHit> hits;
	int calls = 0;
	searcher.Search("ACDEFGHIKL", 0, hits, [&] { calls++; });
	CHECK(calls == 3);

	// Thrown before the second model: the third is not reached.
	calls = 0;
	CHECK_THROWS_AS(searcher.Search("ACDEFGHIKL", 1, hits,
	                                [&] {
		                                if (++calls == 2) {
			                                throw Stop();
		                                }
	                                }),
	                Stop);
	CHECK(calls == 2);
}

#ifndef __EMSCRIPTEN__
// Every run of the oracle's file, and the runs it has no rows for: a run whose
// sequences none is reported, and a run HMMER refuses (a cutoff globins4 lacks).
// The Emscripten test binary cannot open the source tree's files.
TEST_CASE("HMMER search - each setting gives HMMER's rows for its option", "[hmmer]") {
	Initialize();
	struct Pair {
		std::string name;
		std::string model;
		std::string sequences;
	};
	const std::vector<Pair> tutorial = {
	    {"globins4-globins45", "globins4", "globins45"},
	    {"fn3-7LESS_DROME", "fn3", "7LESS_DROME"},
	    {"Pkinase-7LESS_DROME", "Pkinase", "7LESS_DROME"},
	};
	const std::vector<std::pair<std::string, std::string>> settings = {
	    {"default", ""},
	    {"z", "-Z 1000"},
	    {"domain_z", "--domZ 50"},
	    {"seed", "--seed 7"},
	    {"max_evalue", "-E 1e-60"},
	    {"min_bit_score", "-T 200"},
	    {"include_max_evalue", "--incE 1e-64"},
	    {"include_min_bit_score", "--incT 210"},
	    {"cutoff_gathering", "--cut_ga"},
	    {"cutoff_trusted", "--cut_tc"},
	    {"cutoff_noise", "--cut_nc"},
	    {"max_sensitivity", "--max"},
	    {"msv_threshold", "--F1 0.001"},
	    {"viterbi_threshold", "--F2 1e-30"},
	    {"forward_threshold", "--F3 1e-60"},
	    {"bias_filter", "--nobias"},
	    {"null2", "--nonull2"},
	};
	const std::vector<std::pair<std::string, std::string>> filters = {
	    {"default", ""},
	    {"max_sensitivity", "--max"},
	    {"loose", "--F1 0.5 --F2 0.5 --F3 0.5"},
	    {"loose_msv_default", "--F2 0.5 --F3 0.5"},
	    {"loose_viterbi_default", "--F1 0.5 --F3 0.5"},
	    {"loose_forward_default", "--F1 0.5 --F2 0.5"},
	    {"loose_no_bias_filter", "--F1 0.5 --F2 0.5 --F3 0.5 --nobias"},
	};
	std::vector<std::tuple<Pair, std::string, std::string>> runs;
	for (const auto &pair : tutorial) {
		for (const auto &setting : settings) {
			runs.emplace_back(pair, setting.first, setting.second);
		}
	}
	for (const auto &filter : filters) {
		runs.emplace_back(Pair {"Pkinase-globins45", "Pkinase", "globins45"}, filter.first, filter.second);
	}
	// A DNA search: MADE1 against its seed sequences, each followed by its
	// reverse complement, as hmmsearch searches only the strand it is given.
	runs.emplace_back(Pair {"MADE1-MADE1_seeds", "MADE1", "MADE1_seeds"}, "default", "");

	size_t rows = 0;
	for (const auto &run : runs) {
		const Pair &pair = std::get<0>(run);
		INFO(pair.name << " " << std::get<1>(run) << " (" << std::get<2>(run) << ")");
		const std::vector<Sequence> sequences = ReadFasta("data/hmmer/" + pair.sequences + ".fa");
		const SearchOptions options = OptionsOf(std::get<2>(run));
		std::vector<Model> models;
		models.push_back(FixtureModel(pair.model));
		if (pair.model == "globins4" && options.cutoff != Cutoff::NONE) {
			const std::string name = std::get<1>(run) == "cutoff_gathering" ? "gathering"
			                         : std::get<1>(run) == "cutoff_trusted" ? "trusted"
			                                                                : "noise";
			const std::string column = name == "gathering" ? "gathering_threshold"
			                           : name == "trusted" ? "trusted_cutoff"
			                                               : "noise_cutoff";
			ExpectThrows<std::invalid_argument>([&] { SearchModels refused(std::move(models), options); },
			                                    "Model 'globins4' has no " + name + " cutoff: its " + column +
			                                        "_sequence and " + column + "_domain are NULL");
			continue;
		}
		try {
			const SearchModels search(std::move(models), options);
			const auto actual = SearchAll(search, sequences);
			rows += actual.size();
			CheckOracleRows(actual, {{pair.name, std::get<1>(run)}});
		} catch (const std::exception &e) {
			FAIL_CHECK("the search threw: " << e.what());
		}
	}
	// Every row of the oracle's file was compared.
	CHECK(rows == OracleRows().size());
}

// One search with two models: each model's rows are as when it is searched alone.
TEST_CASE("HMMER search - two models in one search: each gives HMMER's rows", "[hmmer]") {
	Initialize();
	std::vector<Model> models;
	models.push_back(FixtureModel("fn3"));
	models.push_back(FixtureModel("Pkinase"));
	const SearchModels search(std::move(models), WithZ(1));
	REQUIRE(search.Size() == 2);
	CHECK(Describe(search.Name(0)) == "fn3");
	CHECK(Describe(search.Accession(0)) == "PF00041.13");
	CHECK(Describe(search.Name(1)) == "Pkinase");
	CHECK(Describe(search.Accession(1)) == "PF00069.17");
	CheckOracleRows(SearchAll(search, ReadFasta("data/hmmer/7LESS_DROME.fa")),
	                {{"fn3-7LESS_DROME", "default"}, {"Pkinase-7LESS_DROME", "default"}});
}

// Each model's own cutoffs in one search: fn3, a copy of fn3 whose gathering cutoffs are
// above its scores, and Pkinase. fn3's and Pkinase's rows are their own runs', and the copy
// has none. (fn3 and Pkinase alone would not show it: their hits are far above either
// model's cutoffs.)
TEST_CASE("HMMER search - each model in one search has its own cutoffs", "[hmmer]") {
	Initialize();
	ModelRow strict = RowOf(miint::hmmer::ParseProfile(ReadFile("data/hmmer/fn3.hmm.gz")));
	strict.hmm_name = "fn3_strict";
	strict.gathering_threshold_sequence = 1000.0f;
	strict.gathering_threshold_domain = 1000.0f;
	std::vector<Model> models;
	models.push_back(FixtureModel("fn3"));
	models.push_back(BuildModel(strict));
	models.push_back(FixtureModel("Pkinase"));
	SearchOptions options = WithZ(1);
	options.cutoff = Cutoff::GATHERING;
	const SearchModels search(std::move(models), options);
	CheckOracleRows(SearchAll(search, ReadFasta("data/hmmer/7LESS_DROME.fa")),
	                {{"fn3-7LESS_DROME", "cutoff_gathering"}, {"Pkinase-7LESS_DROME", "cutoff_gathering"}});
}

TEST_CASE("HMMER search - a model without an accession has none", "[hmmer]") {
	Initialize();
	std::vector<Model> models;
	models.push_back(FixtureModel("globins4"));
	const SearchModels search(std::move(models), WithZ(45));
	CHECK(search.Accession(0) == nullptr);
}

// A searcher keeps HMMER's pipeline from one sequence to the next: each
// sequence's rows must be those a fresh searcher gives it.
TEST_CASE("HMMER search - a searcher reused gives each sequence what a fresh one gives", "[hmmer]") {
	Initialize();
	std::vector<Model> models;
	models.push_back(FixtureModel("globins4"));
	models.push_back(FixtureModel("fn3"));
	models.push_back(FixtureModel("Pkinase"));
	SearchOptions options = WithZ(46);
	options.max_sensitivity = true; // so that every model reports some globins
	const SearchModels search(std::move(models), options);
	std::vector<Sequence> sequences = ReadFasta("data/hmmer/globins45.fa");
	const std::vector<Sequence> sevenless = ReadFasta("data/hmmer/7LESS_DROME.fa");
	sequences.insert(sequences.begin() + 20, sevenless.begin(), sevenless.end());

	Searcher reused(search);
	size_t hits_seen = 0;
	for (uint64_t s = 0; s < sequences.size(); s++) {
		const Sequence &sequence = sequences[s];
		INFO(sequence.name);
		std::vector<DomainHit> again;
		reused.Search(sequence.residues, s, again);
		std::vector<DomainHit> fresh;
		Searcher(search).Search(sequence.residues, s, fresh);
		std::vector<std::string> again_text, fresh_text;
		for (const auto &hit : again) {
			again_text.push_back(Text(hit));
		}
		for (const auto &hit : fresh) {
			fresh_text.push_back(Text(hit));
		}
		CHECK(again_text == fresh_text);
		hits_seen += again.size();
	}
	CHECK(hits_seen > sequences.size());
}

// Each thread has its own Searcher over one SearchModels, as DuckDB's threads
// do: each must get what one thread alone gets.
TEST_CASE("HMMER search - searchers on several threads at once agree", "[hmmer]") {
	Initialize();
	std::vector<Model> models;
	models.push_back(FixtureModel("globins4"));
	models.push_back(FixtureModel("Pkinase"));
	SearchOptions options = WithZ(45);
	options.max_sensitivity = true;
	const SearchModels search(std::move(models), options);
	const std::vector<Sequence> sequences = ReadFasta("data/hmmer/globins45.fa");

	const auto search_all = [&](std::vector<std::string> &out, std::string &error) {
		try {
			Searcher searcher(search);
			for (uint64_t s = 0; s < sequences.size(); s++) {
				std::vector<DomainHit> hits;
				searcher.Search(sequences[s].residues, s, hits);
				for (const auto &hit : hits) {
					out.push_back(sequences[s].name + " " + Text(hit));
				}
			}
		} catch (const std::exception &e) {
			error = e.what();
		}
	};
	std::vector<std::string> alone;
	std::string alone_error;
	search_all(alone, alone_error);
	REQUIRE(alone_error == "");
	REQUIRE(!alone.empty());

	constexpr int THREADS = 4;
	std::vector<std::vector<std::string>> results(THREADS);
	std::vector<std::string> errors(THREADS);
	std::vector<std::thread> threads;
	for (int i = 0; i < THREADS; i++) {
		threads.emplace_back(search_all, std::ref(results[i]), std::ref(errors[i]));
	}
	for (auto &thread : threads) {
		thread.join();
	}
	for (int i = 0; i < THREADS; i++) {
		INFO("thread " << i);
		CHECK(errors[i] == "");
		CHECK(results[i] == alone);
	}
}

// When the check throws before the second model, the rows already appended are
// the first model's, as the search without the check gives them, and no later
// model's.
TEST_CASE("HMMER search - a check that throws keeps the rows of the models before it", "[hmmer]") {
	Initialize();
	std::vector<Model> models;
	models.push_back(FixtureModel("fn3"));
	models.push_back(FixtureModel("Pkinase"));
	models.push_back(FixtureModel("globins4"));
	const SearchModels search(std::move(models), WithZ(1));
	const std::string sevenless = ReadFasta("data/hmmer/7LESS_DROME.fa").at(0).residues;

	std::vector<DomainHit> all;
	Searcher(search).Search(sevenless, 0, all);
	std::vector<std::string> first_model;
	size_t later_models = 0;
	for (const auto &hit : all) {
		if (hit.model == 0) {
			first_model.push_back(Text(hit));
		} else {
			later_models++;
		}
	}
	REQUIRE(!first_model.empty());
	REQUIRE(later_models > 0); // Pkinase hits it too, so a search the check didn't end would append more

	std::vector<DomainHit> hits;
	int calls = 0;
	CHECK_THROWS_AS(Searcher(search).Search(sevenless, 0, hits,
	                                        [&] {
		                                        if (++calls == 2) {
			                                        throw Stop();
		                                        }
	                                        }),
	                Stop);
	std::vector<std::string> kept;
	for (const auto &hit : hits) {
		kept.push_back(Text(hit));
	}
	CHECK(kept == first_model);
}

// The caller's for_each decides where the models are converted: DuckDB's threads,
// in the search. Here each range is one model on a thread of its own, and the
// profiles must be those one thread converts, each in its model's place.
TEST_CASE("HMMER search - setup converts the models in the caller's ranges, on several threads", "[hmmer]") {
	Initialize();
	std::vector<Model> models;
	models.push_back(FixtureModel("fn3"));
	models.push_back(FixtureModel("Pkinase"));
	std::vector<size_t> calls; // each for_each call's n
	const auto for_each = [&](size_t n, const RangeWork &work) {
		calls.push_back(n);
		std::vector<std::exception_ptr> errors(n);
		std::vector<std::thread> threads;
		for (size_t i = 0; i < n; i++) {
			threads.emplace_back([&, i] {
				try {
					work(i, i + 1);
				} catch (...) {
					errors[i] = std::current_exception();
				}
			});
		}
		for (auto &thread : threads) {
			thread.join();
		}
		for (const auto &error : errors) {
			if (error) {
				std::rethrow_exception(error);
			}
		}
	};
	const SearchModels search(std::move(models), WithZ(1), for_each);
	CHECK(calls == std::vector<size_t> {2});
	REQUIRE(search.Size() == 2);
	CHECK(Describe(search.Name(0)) == "fn3");
	CHECK(Describe(search.Accession(0)) == "PF00041.13");
	CHECK(Describe(search.Name(1)) == "Pkinase");
	CHECK(Describe(search.Accession(1)) == "PF00069.17");
	CheckOracleRows(SearchAll(search, ReadFasta("data/hmmer/7LESS_DROME.fa")),
	                {{"fn3-7LESS_DROME", "default"}, {"Pkinase-7LESS_DROME", "default"}});
}
#endif

#endif // MIINT_HAS_HMMER
