#ifdef MIINT_HAS_HMMER
// miint::hmmer's long-target search, HMMER's nhmmer in process: LongTargetModels
// and LongTargetSearcher.
//
// nhmmer takes DNA or RNA queries of one alphabet, and sizes its windows (and
// its E-values' W) by each model's MAXL, the model file's or, for a file
// without one, the one it computes (nhmmer.c, serial_master()). The expected
// MAXLs are oracle_nhmmer's W for each fixture with its MAXL line removed: 426
// for MADE1 and 188 for RF00001, the same as the files' own.
//
// The expected rows are HMMER's own. data/hmmer/nhmmer_oracle.tsv.gz holds the
// rows of the fork's parity oracle (ext/hmmer/miint/oracle_nhmmer.c), which runs
// nhmmer --cpu 0's serial search, for each pair by default and with the nhmmer
// options of each run (data/hmmer/make_nhmmer_expected.sh), with each profile
// settled first, as LongTargetModels settles it (Settle, in
// src/HmmerLongTarget.cpp, says why). A search here runs on the same models and
// targets, every block of every target, and is finished once all are searched,
// as nhmmer finishes a search. The expected values are x86-64 values: a real
// must be within 4 units in the last place of a FLOAT there, and within wider
// bounds on arm64 (docs/internals/embedded-tools.md, HMMER, "The expected values
// are x86-64 values").
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

#include "HmmerLongTarget.hpp"
#include "HmmerModel.hpp"
#include "HmmerProfile.hpp"
#include "hmmer_test_helpers.hpp"

using miint::hmmer::CheckLongTargetOptions;
using miint::hmmer::CheckTargetLength;
using miint::hmmer::Cutoff;
using miint::hmmer::Initialize;
using miint::hmmer::LongTargetHit;
using miint::hmmer::LongTargetModels;
using miint::hmmer::LongTargetOptions;
using miint::hmmer::LongTargetSearcher;
using miint::hmmer::SequenceError;
using miint_test::ApplyPipelineFlag;
using miint_test::ExpectThrows;
using miint_test::Models;
using miint_test::NearLog;
using miint_test::SmallModel;
#ifndef __EMSCRIPTEN__
using miint::hmmer::BuildModel;
using miint::hmmer::Model;
using miint::hmmer::ModelRow;
using miint::hmmer::Strand;
using miint_test::FixtureModel;
using miint_test::Integer;
using miint_test::Near;
using miint_test::NearPosterior;
using miint_test::OracleRow;
using miint_test::ReadFasta;
using miint_test::ReadFile;
using miint_test::ReadOracle;
using miint_test::Real;
using miint_test::RowOf;
using miint_test::Sequence;
using miint_test::Stop;
#endif

namespace {

void ExpectOptionsError(const LongTargetOptions &options, const std::string &message) {
	ExpectThrows<std::invalid_argument>([&] { CheckLongTargetOptions(options); }, message);
}

#ifndef __EMSCRIPTEN__
// read_hmm's row for the one model of a model file in data/hmmer/.
ModelRow FixtureRow(const std::string &name) {
	return RowOf(miint::hmmer::ParseProfile(ReadFile("data/hmmer/" + name + ".hmm.gz")));
}

// The MAXL a long-target search gives the model of <row>.
int64_t MaxLengthOf(const ModelRow &row) {
	std::vector<Model> models;
	models.push_back(BuildModel(row));
	return LongTargetModels(std::move(models)).MaxLength(0);
}

const std::vector<OracleRow> &OracleRows() {
	static const std::vector<OracleRow> rows = ReadOracle("data/hmmer/nhmmer_oracle.tsv.gz");
	return rows;
}

// A run's nhmmer options, as the oracle's file gives them, made into settings.
LongTargetOptions OptionsOf(const std::string &pair, const std::string &run) {
	const auto row = std::find_if(OracleRows().begin(), OracleRows().end(),
	                              [&](const OracleRow &r) { return r.at("pair") == pair && r.at("run") == run; });
	REQUIRE(row != OracleRows().end());
	LongTargetOptions options;
	std::istringstream in(row->at("options"));
	const auto value = [&in]() {
		std::string v;
		REQUIRE(in >> v);
		return std::stod(v);
	};
	std::string flag;
	while (in >> flag) {
		if (ApplyPipelineFlag(options, flag, value)) {
			continue;
		}
		if (flag == "--watson") {
			options.strand = Strand::PLUS;
		} else if (flag == "--crick") {
			options.strand = Strand::MINUS;
		} else if (flag == "-Z") {
			options.z = value();
		} else if (flag == "--block_length") {
			options.block_length = static_cast<int64_t>(value());
		} else {
			FAIL("no setting stands for nhmmer's " << flag);
		}
	}
	return options;
}

// A run's rows as the oracle's file gives them, every field but the run's
// pair, name and options, in no particular order: two runs report the same
// rows when these are equal.
std::vector<std::string> OracleTexts(const std::string &pair, const std::string &run) {
	std::vector<std::string> texts;
	for (const auto &row : OracleRows()) {
		if (row.at("pair") == pair && row.at("run") == run) {
			std::string text;
			for (const auto &field : row) {
				if (field.first != "pair" && field.first != "run" && field.first != "options") {
					text += field.first + "=" + field.second + " ";
				}
			}
			texts.push_back(text);
		}
	}
	std::sort(texts.begin(), texts.end());
	return texts;
}

// A model file's one model, set up for a long-target search.
LongTargetModels ModelsOf(const std::string &model_file, const LongTargetOptions &options) {
	std::vector<Model> models;
	models.push_back(FixtureModel(model_file));
	return LongTargetModels(std::move(models), options);
}

// A FASTA file of data/hmmer/, read once: ReadFasta makes a REQUIRE of each
// line, and the cases search the same files many times.
const std::vector<Sequence> &FastaFixture(const std::string &file) {
	static std::map<std::string, std::vector<Sequence>> read;
	auto found = read.find(file);
	if (found == read.end()) {
		found = read.emplace(file, ReadFasta("data/hmmer/" + file)).first;
	}
	return found->second;
}

// A pair's targets, as data/hmmer/make_nhmmer_expected.sh names them.
std::vector<Sequence> TargetsOf(const std::string &targets) {
	if (targets == "dna_target") {
		return FastaFixture("dna_target.fa.gz");
	}
	if (targets == "ecoli_5S_regions" || targets == "ecoli_5S_reads") {
		return FastaFixture(targets + ".fa");
	}
	const std::vector<Sequence> &both = FastaFixture("MADE1_dense.fa.gz");
	REQUIRE(both.size() == 2);
	REQUIRE(both[1].name == "dense");
	if (targets == "pre_dense") {
		return both;
	}
	REQUIRE(targets == "dense");
	return {both[1]};
}

uint64_t Residues(const std::vector<Sequence> &targets) {
	uint64_t residues = 0;
	for (const auto &target : targets) {
		residues += target.residues.size();
	}
	return residues;
}

// A search's rows: every block of every target searched in order by one
// searcher, then finished.
std::vector<LongTargetHit> SearchInOrder(const LongTargetModels &models, const std::vector<Sequence> &targets) {
	LongTargetSearcher searcher(models);
	std::vector<LongTargetHit> hits;
	for (uint64_t t = 0; t < targets.size(); t++) {
		for (size_t block = 0; block < models.Blocks(static_cast<int64_t>(targets[t].residues.size())); block++) {
			searcher.Search(targets[t].residues, t, block, hits);
		}
	}
	models.Finish(Residues(targets), hits);
	return hits;
}

// A hit, every field spelled out, reals in hexadecimal: two hits are the same
// when their texts are.
std::string Text(const LongTargetHit &h) {
	char text[512];
	std::snprintf(text, sizeof(text), "%zu %llu %zu %a %a %a %a %a %d %a %lld %lld %lld %lld %lld %lld %c", h.model,
	              static_cast<unsigned long long>(h.sequence), h.block, h.bit_score, h.bias, h.log_pvalue, h.pvalue,
	              h.evalue, h.included ? 1 : 0, h.mean_posterior, static_cast<long long>(h.hmm_start),
	              static_cast<long long>(h.hmm_stop), static_cast<long long>(h.position),
	              static_cast<long long>(h.stop_position), static_cast<long long>(h.envelope_position),
	              static_cast<long long>(h.envelope_stop_position), h.strand);
	return text;
}

// The texts of <hits>, sorted: rows come in no particular order.
std::vector<std::string> Texts(const std::vector<LongTargetHit> &hits) {
	std::vector<std::string> texts;
	for (const auto &hit : hits) {
		texts.push_back(Text(hit));
	}
	std::sort(texts.begin(), texts.end());
	return texts;
}

// A row, as both the search and the oracle identify it: model name, target,
// strand, and the alignment's interval on the target and on the model. nhmmer
// reports no two hits of one model on one target and strand whose ends are that
// close.
using Key = std::tuple<std::string, std::string, char, int64_t, int64_t, int64_t, int64_t>;

std::map<Key, LongTargetHit> Rows(const LongTargetModels &models, const std::vector<Sequence> &targets,
                                  const std::vector<LongTargetHit> &hits) {
	std::map<Key, LongTargetHit> rows;
	for (const auto &hit : hits) {
		const Key key {models.Name(hit.model),
		               targets[hit.sequence].name,
		               hit.strand,
		               hit.position,
		               hit.stop_position,
		               hit.hmm_start,
		               hit.hmm_stop};
		REQUIRE(rows.emplace(key, hit).second);
	}
	return rows;
}

// "" when <hit> holds the oracle's <expected> values; otherwise the first field
// that differs.
std::string Difference(const LongTargetModels &models, const LongTargetHit &hit, const OracleRow &expected) {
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
	const char *accession = models.Accession(hit.model);
	if ((accession ? accession : "") != expected.at("hmm_accession")) {
		return "hmm_accession: " + std::string(accession ? accession : "NULL") + ", expected " +
		       expected.at("hmm_accession");
	}
	std::string d;
	if (!(d = integer("window_length", models.MaxLength(hit.model))).empty() ||
	    !(d = real("bit_score", hit.bit_score, Near)).empty() || !(d = real("bias", hit.bias, Near)).empty() ||
	    !(d = real("log_pvalue", hit.log_pvalue, Near)).empty() || !(d = real("pvalue", hit.pvalue, NearLog)).empty() ||
	    !(d = real("evalue", hit.evalue, NearLog)).empty() ||
	    !(d = integer("included", hit.included ? 1 : 0)).empty() ||
	    !(d = real("mean_posterior", hit.mean_posterior, NearPosterior)).empty() ||
	    !(d = integer("envelope_position", hit.envelope_position)).empty() ||
	    !(d = integer("envelope_stop_position", hit.envelope_stop_position)).empty()) {
		return d;
	}
	return "";
}

// <actual> holds the oracle's rows for run <run> of <pair>, and no others. ""
// when it does; otherwise how many rows are missing, extra and different, with
// the first few of each, so that one failure tells a search with no rows from
// one a row off.
std::string OracleDifference(const LongTargetModels &models, const std::map<Key, LongTargetHit> &actual,
                             const std::string &pair, const std::string &run) {
	std::map<Key, const OracleRow *> expected;
	for (const auto &row : OracleRows()) {
		if (row.at("pair") == pair && row.at("run") == run) {
			const Key key {row.at("hmm_name"),
			               row.at("read_id"),
			               row.at("strand").at(0),
			               Integer(row, "position"),
			               Integer(row, "stop_position"),
			               Integer(row, "hmm_start"),
			               Integer(row, "hmm_stop")};
			REQUIRE(expected.emplace(key, &row).second);
		}
	}
	REQUIRE(!expected.empty());
	const auto name = [](const Key &k) {
		return std::get<1>(k) + " " + std::get<2>(k) + std::to_string(std::get<3>(k)) + ".." +
		       std::to_string(std::get<4>(k));
	};
	size_t missing = 0, extra = 0, differ = 0;
	std::vector<std::string> first;
	for (const auto &e : expected) {
		const auto found = actual.find(e.first);
		std::string problem;
		if (found == actual.end()) {
			missing++;
			problem = "missing " + name(e.first);
		} else if (!(problem = Difference(models, found->second, *e.second)).empty()) {
			differ++;
			problem = name(e.first) + ": " + problem;
		}
		if (!problem.empty() && first.size() < 5) {
			first.push_back(problem);
		}
	}
	for (const auto &a : actual) {
		if (expected.count(a.first) == 0) {
			extra++;
			if (first.size() < 5) {
				first.push_back("extra " + name(a.first));
			}
		}
	}
	if (missing == 0 && extra == 0 && differ == 0) {
		return "";
	}
	std::string text = pair + " " + run + ": " + std::to_string(expected.size()) + " expected, " +
	                   std::to_string(actual.size()) + " found; " + std::to_string(missing) + " missing, " +
	                   std::to_string(extra) + " extra, " + std::to_string(differ) + " differ";
	for (const auto &problem : first) {
		text += "; " + problem;
	}
	return text;
}

// The search of <pair> (a model file, then its targets) with run <run>'s
// options, against the oracle's rows for it.
std::string RunDifference(const std::string &model_file, const std::string &targets_name, const std::string &run) {
	const std::string pair = model_file + "-" + targets_name;
	const LongTargetModels models = ModelsOf(model_file, OptionsOf(pair, run));
	const std::vector<Sequence> targets = TargetsOf(targets_name);
	return OracleDifference(models, Rows(models, targets, SearchInOrder(models, targets)), pair, run);
}
#endif

} // namespace

TEST_CASE("HMMER long target - DNA or RNA models of one alphabet are taken", "[hmmer]") {
	Initialize();
	CHECK(LongTargetModels(Models({SmallModel("dna_1", "DNA"), SmallModel("dna_2", "DNA")})).Size() == 2);
	CHECK(LongTargetModels(Models({SmallModel("rna_1", "RNA")})).Size() == 1);
	CHECK(LongTargetModels(Models({})).Size() == 0);
}

// nhmmer refuses an amino query ("Expect DNA or RNA"); so does a long-target
// search, naming the model, before any is set up.
TEST_CASE("HMMER long target - a model neither DNA nor RNA is refused, naming it", "[hmmer]") {
	Initialize();
	ExpectThrows<std::invalid_argument>([] { LongTargetModels models(Models({SmallModel("amino_1", "amino")})); },
	                                    "Model 'amino_1' is amino: nhmmer expects DNA or RNA");
	// After a DNA model, the amino one is named for its alphabet, not as a mix.
	ExpectThrows<std::invalid_argument>(
	    [] {
		    LongTargetModels models(Models({SmallModel("dna_1", "DNA"), SmallModel("amino_1", "amino")}));
	    },
	    "Model 'amino_1' is amino: nhmmer expects DNA or RNA");
}

// nhmmer reads every query in the first one's alphabet, and the targets in it
// too, so its queries share one; SearchModels words the refusal the same way.
TEST_CASE("HMMER long target - DNA and RNA models together are refused, naming one of each", "[hmmer]") {
	Initialize();
	ExpectThrows<std::invalid_argument>(
	    [] {
		    LongTargetModels models(
		        Models({SmallModel("rna_1", "RNA"), SmallModel("rna_2", "RNA"), SmallModel("dna_1", "DNA")}));
	    },
	    "Model 'rna_1' is RNA and model 'dna_1' is DNA: a search's models share one alphabet");
}

// search_sequences_nhmmer's parameters are nhmmer's options (nhmmer.c's options
// table), checked by its ranges and exclusions, and by hmmsearch's search's
// stricter rules for the seed and the filter thresholds (CheckSearchOptions),
// in the same words but one: max_sensitivity excludes the filter settings
// because nhmmer's --max sets the filters itself, not because it turns every
// filter off, as hmmsearch's does (it leaves the MSV filter at 0.02).
TEST_CASE("HMMER long target - settings are checked as nhmmer checks its options", "[hmmer]") {
	CHECK_NOTHROW(CheckLongTargetOptions(LongTargetOptions {}));

	// Each range.
	const auto with = [](const std::function<void(LongTargetOptions &)> &change) {
		LongTargetOptions options;
		change(options);
		return options;
	};
	ExpectOptionsError(with([](LongTargetOptions &o) { o.z = 0; }), "z must be > 0 (got 0)");
	ExpectOptionsError(with([](LongTargetOptions &o) { o.z = -1; }), "z must be > 0 (got -1)");
	ExpectOptionsError(with([](LongTargetOptions &o) { o.z = std::nan(""); }), "z must be > 0 (got nan)");
	ExpectOptionsError(with([](LongTargetOptions &o) { o.max_evalue = 0; }), "max_evalue must be > 0 (got 0)");
	ExpectOptionsError(with([](LongTargetOptions &o) { o.include_max_evalue = -0.5; }),
	                   "include_max_evalue must be > 0 (got -0.5)");
	for (int64_t seed : {int64_t(0), int64_t(-1)}) {
		ExpectOptionsError(with([seed](LongTargetOptions &o) { o.seed = seed; }),
		                   "seed must be > 0 (got " + std::to_string(seed) +
		                       "): HMMER takes 0 to mean an arbitrary seed, so results would vary between runs");
	}
	ExpectOptionsError(with([](LongTargetOptions &o) { o.msv_threshold = 0; }),
	                   "msv_threshold must be in (0, 1] (got 0)");
	ExpectOptionsError(with([](LongTargetOptions &o) { o.viterbi_threshold = 1.5; }),
	                   "viterbi_threshold must be in (0, 1] (got 1.5)");
	ExpectOptionsError(with([](LongTargetOptions &o) { o.forward_threshold = -1e-5; }),
	                   "forward_threshold must be in (0, 1] (got -1e-05)");

	// The bounds themselves, and the thresholds by score, which take any real.
	CHECK_NOTHROW(CheckLongTargetOptions(with([](LongTargetOptions &o) {
		o.msv_threshold = 1;
		o.viterbi_threshold = 1;
		o.forward_threshold = 1;
		o.min_bit_score = -5;
		o.include_min_bit_score = -5;
		o.seed = 1;
	})));

	// Each exclusion, as nhmmer's options exclude each other.
	ExpectOptionsError(with([](LongTargetOptions &o) {
		                   o.max_evalue = 1;
		                   o.min_bit_score = 20;
	                   }),
	                   "max_evalue and min_bit_score exclude each other, as HMMER's -E and -T do");
	ExpectOptionsError(
	    with([](LongTargetOptions &o) {
		    o.include_max_evalue = 1;
		    o.include_min_bit_score = 20;
	    }),
	    "include_max_evalue and include_min_bit_score exclude each other, as HMMER's --incE and --incT do");
	const std::vector<std::pair<std::string, std::function<void(LongTargetOptions &)>>> thresholds = {
	    {"max_evalue",
	     [](LongTargetOptions &o) {
		     o.max_evalue = 1;
	     }},
	    {"min_bit_score",
	     [](LongTargetOptions &o) {
		     o.min_bit_score = 20;
	     }},
	    {"include_max_evalue",
	     [](LongTargetOptions &o) {
		     o.include_max_evalue = 1;
	     }},
	    {"include_min_bit_score",
	     [](LongTargetOptions &o) {
		     o.include_min_bit_score = 20;
	     }},
	};
	for (const auto &threshold : thresholds) {
		ExpectOptionsError(with([&threshold](LongTargetOptions &o) {
			                   o.cutoff = Cutoff::TRUSTED;
			                   threshold.second(o);
		                   }),
		                   "cutoff excludes " + threshold.first +
		                       ": the model's cutoffs take the place of the reporting and inclusion thresholds");
	}
	const std::vector<std::pair<std::string, std::function<void(LongTargetOptions &)>>> filters = {
	    {"msv_threshold",
	     [](LongTargetOptions &o) {
		     o.msv_threshold = 0.5;
	     }},
	    {"viterbi_threshold",
	     [](LongTargetOptions &o) {
		     o.viterbi_threshold = 0.5;
	     }},
	    {"forward_threshold",
	     [](LongTargetOptions &o) {
		     o.forward_threshold = 0.5;
	     }},
	    {"bias_filter",
	     [](LongTargetOptions &o) {
		     o.bias_filter = true;
	     }},
	};
	for (const auto &filter : filters) {
		ExpectOptionsError(with([&filter](LongTargetOptions &o) {
			                   o.max_sensitivity = true;
			                   filter.second(o);
		                   }),
		                   "max_sensitivity excludes " + filter.first + ": it sets the filters itself");
		// max_sensitivity false turns nothing off.
		CHECK_NOTHROW(CheckLongTargetOptions(with([&filter](LongTargetOptions &o) {
			o.max_sensitivity = false;
			filter.second(o);
		})));
	}
}

// nhmmer fails on a model without the cutoff asked for (p7_pli_NewModel()); a
// long-target search refuses one before any model is set up, naming it, in
// hmmsearch's search's words.
TEST_CASE("HMMER long target - a cutoff a model lacks is refused, naming the model", "[hmmer]") {
	Initialize();
	const std::vector<std::tuple<Cutoff, std::string, std::string>> cutoffs = {
	    {Cutoff::GATHERING, "gathering", "gathering_threshold"},
	    {Cutoff::TRUSTED, "trusted", "trusted_cutoff"},
	    {Cutoff::NOISE, "noise", "noise_cutoff"},
	};
	for (const auto &cutoff : cutoffs) {
		LongTargetOptions options;
		options.cutoff = std::get<0>(cutoff);
		const std::string column = std::get<2>(cutoff);
		ExpectThrows<std::invalid_argument>(
		    [&] { LongTargetModels models(Models({SmallModel("small", "DNA")}), options); },
		    "Model 'small' has no " + std::get<1>(cutoff) + " cutoff: its " + column + "_sequence and " + column +
		        "_domain are NULL");
	}
}

// A target is refused as hmmsearch's search refuses a sequence (SequenceError):
// when it is empty, or has a character outside the models' alphabet, given at
// its position in the target, whichever block holds it.
TEST_CASE("HMMER long target - an empty target, or a character outside the alphabet, is an error", "[hmmer]") {
	Initialize();
	LongTargetOptions options;
	options.block_length = 1000;
	const LongTargetModels models(Models({SmallModel("small", "DNA")}), options);
	LongTargetSearcher searcher(models);
	std::vector<LongTargetHit> hits;
	ExpectThrows<SequenceError>([&] { searcher.Search("", 0, 0, hits); }, "is empty");
	ExpectThrows<SequenceError>([&] { searcher.Search("ACG1T", 0, 0, hits); },
	                            "has '1' at position 4, not a residue of alphabet DNA");
	// Easel's alphabet takes either case, and DNA's ambiguity codes.
	CHECK_NOTHROW(searcher.Search("acgtNRY", 0, 0, hits));
	// In the second block, the position is the target's.
	std::string target(2500, 'A');
	target[1800] = 'E';
	CHECK_NOTHROW(searcher.Search(target, 0, 0, hits));
	ExpectThrows<SequenceError>([&] { searcher.Search(target, 0, 1, hits); },
	                            "has 'E' at position 1801, not a residue of alphabet DNA");
}

// HMMER keeps a hit's positions in an int, and p7_tophits_RemoveDuplicates()
// adds 3 to one, so a hit ending within 3 of INT_MAX would overflow: the
// longest target is 2147483644 residues. The length alone decides, so a caller
// can check a target before it holds the residues, and this test needs no 2 GB
// string.
TEST_CASE("HMMER long target - a target of 1 to 2147483644 residues is taken", "[hmmer]") {
	ExpectThrows<SequenceError>([] { CheckTargetLength(0); }, "is empty");
	CHECK_NOTHROW(CheckTargetLength(1));
	CHECK_NOTHROW(CheckTargetLength(2147483644));
	ExpectThrows<SequenceError>([] { CheckTargetLength(2147483645); },
	                            "has 2147483645 residues; nhmmer's search takes at most 2147483644");
	ExpectThrows<SequenceError>([] { CheckTargetLength(std::numeric_limits<uint64_t>::max()); },
	                            "has 18446744073709551615 residues; nhmmer's search takes at most 2147483644");
}

// N is z megabases a strand, as nhmmer's -Z, however large z is: 1e13
// megabases make 2e19 residues on both strands, more than a 64-bit integer
// holds. A hit's E-value is its P-value times N / W, as
// p7_tophits_ComputeNhmmerEvalues() computes it, in floats.
TEST_CASE("HMMER long target - a z past a 64-bit count of residues gives E-values from its N", "[hmmer]") {
	Initialize();
	LongTargetOptions options;
	options.z = 1e13;
	const LongTargetModels models(Models({SmallModel("small", "DNA")}), options);
	LongTargetHit hit {};
	hit.bit_score = 300;
	hit.log_pvalue = -100;
	hit.pvalue = std::exp(-100.0);
	hit.hmm_start = 1;
	hit.hmm_stop = 3;
	hit.position = hit.envelope_position = 1001;
	hit.stop_position = hit.envelope_stop_position = 1003;
	hit.strand = '+';
	std::vector<LongTargetHit> hits {hit};
	models.Finish(1000, hits); // z, not the residues, sets N
	REQUIRE(hits.size() == 1);
	const float n_over_w = static_cast<float>(2e19) / static_cast<float>(models.MaxLength(0));
	const double expected = std::exp(-100.0 + std::log(static_cast<double>(n_over_w)));
	INFO("evalue " << hits[0].evalue << ", expected " << expected);
	CHECK(NearLog(hits[0].evalue, expected));
	CHECK(hits[0].included);
}

#ifndef __EMSCRIPTEN__
TEST_CASE("HMMER long target - a model's MAXL is its row's max_instance_length", "[hmmer]") {
	Initialize();
	ModelRow made1 = FixtureRow("MADE1");
	REQUIRE(made1.max_instance_length == 426);
	CHECK(MaxLengthOf(made1) == 426);
	// The row's own value, not one computed (MADE1's computes to 426 as well).
	made1.max_instance_length = 500;
	CHECK(MaxLengthOf(made1) == 500);
}

TEST_CASE("HMMER long target - without max_instance_length, MAXL is the one nhmmer computes", "[hmmer]") {
	Initialize();
	for (const auto &fixture : std::vector<std::pair<std::string, int64_t>> {{"MADE1", 426}, {"RF00001", 188}}) {
		INFO(fixture.first);
		ModelRow row = FixtureRow(fixture.first);
		row.max_instance_length.reset();
		CHECK(MaxLengthOf(row) == fixture.second);
	}
}
#endif

// nhmmer's serial search reads a target block_length new residues at a time
// (esl_sqio_ReadWindow), the last block holding what is left, and no empty
// block after a target whose length is a multiple of block_length.
TEST_CASE("HMMER long target - a target is cut into blocks of block_length new residues", "[hmmer]") {
	Initialize();
	LongTargetOptions options;
	options.block_length = 1000;
	const LongTargetModels models(Models({SmallModel("dna_1", "DNA")}), options);
	CHECK(models.Blocks(1) == 1);
	CHECK(models.Blocks(1000) == 1);
	CHECK(models.Blocks(1001) == 2);
	CHECK(models.Blocks(2500) == 3);
	// nhmmer's own block length, 262144: dna_target's 330000 residues make two.
	CHECK(LongTargetModels(Models({SmallModel("dna_1", "DNA")})).Blocks(330000) == 2);
}

// A block holds block_length new residues of a target, so the length must
// leave each block one residue at least, and can't usefully pass the longest
// target: past either end the models are refused, naming the range, rather than
// a target cut into no blocks or a block's end computed past an int64.
TEST_CASE("HMMER long target - block_length is refused outside 1 to 2147483644", "[hmmer]") {
	Initialize();
	for (const int64_t block_length : {int64_t {0}, int64_t {-1}, int64_t {2147483645}}) {
		LongTargetOptions options;
		options.block_length = block_length;
		ExpectThrows<std::invalid_argument>(
		    [&] { LongTargetModels models(Models({SmallModel("dna_1", "DNA")}), options); },
		    "block_length must be in 1..2147483644 (got " + std::to_string(block_length) + ")");
	}
	for (const int64_t block_length : {int64_t {1}, int64_t {2147483644}}) {
		LongTargetOptions options;
		options.block_length = block_length;
		CHECK_NOTHROW(LongTargetModels(Models({SmallModel("dna_1", "DNA")}), options));
	}
}

// A caller numbers a target's blocks by Blocks: one past the last is the
// caller's error, refused before anything is searched, not a search of residues
// past the target's end.
TEST_CASE("HMMER long target - a block past the target's last is refused", "[hmmer]") {
	Initialize();
	LongTargetOptions options;
	options.block_length = 1000;
	const LongTargetModels models(Models({SmallModel("dna_1", "DNA")}), options);
	LongTargetSearcher searcher(models);
	std::vector<LongTargetHit> hits;
	const std::string target(2500, 'A');
	CHECK_NOTHROW(searcher.Search(target, 0, 2, hits));
	const size_t before = hits.size();
	ExpectThrows<std::out_of_range>([&] { searcher.Search(target, 0, 3, hits); },
	                                "block 3 of a target of 2500 residues, which has 3");
	CHECK(hits.size() == before);
}

// A searcher borrows the models' set-up profiles, which a move of the models
// leaves where they are: a searcher made before the move still searches, and
// finds what one made after it finds.
TEST_CASE("HMMER long target - a searcher still searches after its models are moved", "[hmmer]") {
	Initialize();
	LongTargetModels models(Models({SmallModel("dna_1", "DNA")}));
	LongTargetSearcher before_move(models);
	const LongTargetModels moved(std::move(models));
	LongTargetSearcher after_move(moved);
	const std::string target = "ACGTTGCAACGTAGCTAGCTAGGATCCGATCGATCGTAGCTAGCTAGCTAGCATCGATCGA";
	std::vector<LongTargetHit> hits_before;
	std::vector<LongTargetHit> hits_after;
	before_move.Search(target, 0, 0, hits_before);
	after_move.Search(target, 0, 0, hits_after);
	CHECK(hits_before.size() == hits_after.size());
}

#ifndef __EMSCRIPTEN__
// nhmmer's tutorial pair: MADE1 against the tutorial's 330 kb target, 5 hits, 2 of
// them on the reverse strand, which a row gives on the forward strand.
TEST_CASE("HMMER long target - MADE1 against dna_target gives nhmmer's rows, on both strands", "[hmmer]") {
	Initialize();
	const LongTargetModels models = ModelsOf("MADE1", {});
	const std::vector<Sequence> targets = TargetsOf("dna_target");
	const std::map<Key, LongTargetHit> rows = Rows(models, targets, SearchInOrder(models, targets));
	CHECK(OracleDifference(models, rows, "MADE1-dna_target", "default") == "");
	size_t reverse = 0;
	for (const auto &row : rows) {
		reverse += row.second.strand == '-' ? 1 : 0;
		CHECK(row.second.position < row.second.stop_position);
		CHECK(row.second.envelope_position < row.second.envelope_stop_position);
	}
	CHECK(reverse == 2);
}

// Where a target's blocks are cut moves some hits' values (an envelope end, the
// bias, an E-value): dense holds 600 MADE1 copies in 647 kb, which nhmmer's
// block length and two smaller ones cut through differently. Only a search that
// cuts as nhmmer --cpu 0 cuts gives its rows at each. pre_dense puts a 100 kb
// target before it: each target is cut on its own, whatever comes before it.
TEST_CASE("HMMER long target - dense targets give nhmmer's rows at each block length", "[hmmer]") {
	Initialize();
	CHECK(RunDifference("MADE1", "dense", "default") == "");
	CHECK(RunDifference("MADE1", "dense", "block_length_50211") == "");
	CHECK(RunDifference("MADE1", "dense", "block_length_61001") == "");
	CHECK(RunDifference("MADE1", "pre_dense", "default") == "");
	CHECK(RunDifference("MADE1", "pre_dense", "block_length_50211") == "");
}

// --watson and --crick search one strand, and N counts that strand's residues
// alone; -Z sets N in megabases per strand, doubled when both are searched.
TEST_CASE("HMMER long target - each strand alone, and z, give nhmmer's rows", "[hmmer]") {
	Initialize();
	CHECK(RunDifference("MADE1", "dna_target", "strand_plus") == "");
	CHECK(RunDifference("MADE1", "dna_target", "strand_minus") == "");
	CHECK(RunDifference("MADE1", "dna_target", "z") == "");
	CHECK(RunDifference("MADE1", "dna_target", "strand_plus_z") == "");
}

// A table function searches blocks on whichever threads DuckDB runs, in any
// order. Each block searched by its own thread's searcher, blocks shuffled and
// dealt to three threads, must give exactly the rows of one searcher taking
// them in order: a hit depends only on its block, and Finish puts hits back in
// nhmmer's order before it removes duplicates.
TEST_CASE("HMMER long target - blocks searched in any order, on several threads, give the same rows", "[hmmer]") {
	Initialize();
	LongTargetOptions options;
	options.block_length = 50211;
	const LongTargetModels models = ModelsOf("MADE1", options);
	const std::vector<Sequence> targets = TargetsOf("pre_dense");
	const std::vector<std::string> in_order = Texts(SearchInOrder(models, targets));
	REQUIRE(in_order.size() == 1220); // the oracle's rows at this block length

	std::vector<std::pair<uint64_t, size_t>> blocks;
	for (uint64_t t = 0; t < targets.size(); t++) {
		for (size_t block = 0; block < models.Blocks(static_cast<int64_t>(targets[t].residues.size())); block++) {
			blocks.emplace_back(t, block);
		}
	}
	REQUIRE(blocks.size() == 15); // 100000 and 646902 residues: 2 and 13 blocks
	std::shuffle(blocks.begin(), blocks.end(), std::mt19937(42));

	constexpr size_t THREADS = 3;
	std::vector<std::vector<LongTargetHit>> found(THREADS);
	std::vector<std::exception_ptr> failed(THREADS);
	std::vector<std::thread> threads;
	for (size_t t = 0; t < THREADS; t++) {
		threads.emplace_back([&, t] {
			try {
				LongTargetSearcher searcher(models);
				for (size_t i = t; i < blocks.size(); i += THREADS) {
					searcher.Search(targets[blocks[i].first].residues, blocks[i].first, blocks[i].second, found[t]);
				}
			} catch (...) {
				failed[t] = std::current_exception();
			}
		});
	}
	for (auto &thread : threads) {
		thread.join();
	}
	for (const auto &failure : failed) {
		if (failure) {
			std::rethrow_exception(failure);
		}
	}
	std::vector<LongTargetHit> hits;
	for (size_t t = THREADS; t-- > 0;) {
		hits.insert(hits.end(), found[t].begin(), found[t].end());
	}
	models.Finish(Residues(targets), hits);
	CHECK(Texts(hits) == in_order);
}

// With one model, a search checks once before each block, so that a cancel or a
// deadline stops it within one block's work; what the check throws ends the
// search before the block is searched.
TEST_CASE("HMMER long target - with one model, the check runs once before each block, and what it throws ends the "
          "search",
          "[hmmer]") {
	Initialize();
	const LongTargetModels models = ModelsOf("MADE1", {});
	const std::vector<Sequence> targets = TargetsOf("dna_target");
	const std::string &target = targets.at(0).residues;
	REQUIRE(target.size() == 330000); // two blocks at nhmmer's block length, 262144
	LongTargetSearcher searcher(models);
	std::vector<LongTargetHit> hits;
	size_t checks = 0;
	searcher.Search(target, 0, 0, hits, [&] { checks++; });
	CHECK(checks == 1);
	const size_t found = hits.size();
	CHECK(found > 0); // MADE1's hit at 174456 is in the first block
	CHECK_THROWS_AS(searcher.Search(target, 0, 1, hits, [] { throw Stop(); }), Stop);
	CHECK(hits.size() == found);
	searcher.Search(target, 0, 1, hits, [&] { checks++; });
	CHECK(checks == 2);
	CHECK(hits.size() > found); // and its hit at 302390 in the second
}

// Against many models, one block is every model's search of it: a search checks
// before each model, as hmmsearch's does, so that a cancel or a deadline waits
// for one model against one block, not for the block against all of Rfam. What
// the check throws ends the search with the rows of the models before it.
TEST_CASE("HMMER long target - the check runs before each model, and what it throws ends the search", "[hmmer]") {
	Initialize();
	ModelRow copy = FixtureRow("MADE1");
	copy.hmm_name = "MADE1_copy";
	std::vector<Model> two;
	two.push_back(FixtureModel("MADE1"));
	two.push_back(BuildModel(copy));
	const LongTargetModels models(std::move(two), LongTargetOptions());
	const std::vector<Sequence> targets = TargetsOf("dna_target");
	const std::string &target = targets.at(0).residues;
	LongTargetSearcher searcher(models);
	std::vector<LongTargetHit> both;
	size_t checks = 0;
	searcher.Search(target, 0, 0, both, [&] { checks++; });
	CHECK(checks == 2);
	std::vector<LongTargetHit> first_model;
	std::copy_if(both.begin(), both.end(), std::back_inserter(first_model),
	             [](const LongTargetHit &hit) { return hit.model == 0; });
	REQUIRE(!first_model.empty()); // MADE1's hit at 174456 is in the first block
	REQUIRE(first_model.size() < both.size());

	// Thrown before the second model: the first model's rows are kept, and the
	// second model is not searched.
	std::vector<LongTargetHit> hits;
	checks = 0;
	CHECK_THROWS_AS(searcher.Search(target, 0, 0, hits,
	                                [&] {
		                                if (++checks == 2) {
			                                throw Stop();
		                                }
	                                }),
	                Stop);
	CHECK(checks == 2);
	CHECK(Texts(hits) == Texts(first_model));
}

// Each search_sequences_nhmmer parameter acts as the nhmmer flag it stands for:
// MADE1 against dna_target once per flag, and against dense with another seed
// and without null2. Each run's rows differ from its pair's default run's, so a
// setting the search ignored would fail. Without null2 the pipeline never
// rescales a profile, so nhmmer searches it as built, not settled: dense's rows
// show the difference, which dna_target's few can't. --max turns the bias
// filter off and F2 and F3 to 1, and leaves F1 at nhmmer's 0.02: nhmmer sets
// that after the pipeline is created (nhmmer.c, serial_master()), over the 0.3
// p7_pipeline_Create() gives long targets under --max.
TEST_CASE("HMMER long target - each setting gives nhmmer's rows for its flag", "[hmmer]") {
	Initialize();
	const std::vector<std::pair<std::string, std::string>> runs = {
	    {"dna_target", "max_evalue"},
	    {"dna_target", "min_bit_score"},
	    {"dna_target", "include_max_evalue"},
	    {"dna_target", "include_min_bit_score"},
	    {"dna_target", "max_sensitivity"},
	    {"dna_target", "msv_threshold"},
	    {"dna_target", "viterbi_threshold"},
	    {"dna_target", "forward_threshold"},
	    {"dna_target", "bias_filter"},
	    {"dna_target", "null2"},
	    {"dense", "seed"},
	    {"dense", "null2"},
	};
	for (const auto &run : runs) {
		INFO(run.first << " " << run.second);
		const std::string pair = "MADE1-" + run.first;
		REQUIRE(OracleTexts(pair, run.second) != OracleTexts(pair, "default"));
		CHECK(RunDifference("MADE1", run.first, run.second) == "");
	}
}

// A cutoff takes each model's own score thresholds for reporting and inclusion
// (nhmmer's --cut_ga, --cut_tc, --cut_nc): RF00001_cutoffs's NC 40, GA 50 and
// TC 55 fall among its hits on the reads, so each reports other rows. In one
// search each model has its own: a copy whose gathering cutoff is above every
// score reports nothing, and leaves the other's rows as they are alone.
TEST_CASE("HMMER long target - a cutoff gives each model nhmmer's rows by its own cutoffs", "[hmmer]") {
	Initialize();
	for (const char *run : {"cutoff_gathering", "cutoff_trusted", "cutoff_noise"}) {
		INFO(run);
		CHECK(RunDifference("RF00001_cutoffs", "ecoli_5S_reads", run) == "");
	}

	ModelRow strict = FixtureRow("RF00001_cutoffs");
	strict.hmm_name = "5S_rRNA_strict";
	strict.gathering_threshold_sequence = 1000.0f;
	strict.gathering_threshold_domain = 1000.0f;
	std::vector<Model> both;
	both.push_back(FixtureModel("RF00001_cutoffs"));
	both.push_back(BuildModel(strict));
	LongTargetOptions options;
	options.cutoff = Cutoff::GATHERING;
	const LongTargetModels models(std::move(both), options);
	const std::vector<Sequence> targets = TargetsOf("ecoli_5S_reads");
	CHECK(OracleDifference(models, Rows(models, targets, SearchInOrder(models, targets)),
	                       "RF00001_cutoffs-ecoli_5S_reads", "cutoff_gathering") == "");
}

// nhmmer reads a target in its models' alphabet, so an RNA model reads a DNA
// target's T as U. RF00001, the 5S rRNA model, against four regions of E.
// coli's genome: two hits on the top strand and three on the bottom, two of
// those in one region, 245 residues apart.
TEST_CASE("HMMER long target - an RNA model gives nhmmer's rows in DNA, on both strands", "[hmmer]") {
	Initialize();
	CHECK(RunDifference("RF00001", "ecoli_5S_regions", "default") == "");
	CHECK(RunDifference("RF00001", "ecoli_5S_regions", "strand_plus") == "");
	CHECK(RunDifference("RF00001", "ecoli_5S_regions", "strand_minus") == "");
}

// Reads as targets: 312 of 150 residues, each one block and shorter than the
// model's MAXL, so no window has context. N sums them, on each strand searched.
TEST_CASE("HMMER long target - read-length targets give nhmmer's rows", "[hmmer]") {
	Initialize();
	CHECK(RunDifference("RF00001", "ecoli_5S_reads", "default") == "");
	CHECK(RunDifference("RF00001", "ecoli_5S_reads", "strand_plus") == "");
}

// A block is searched against every model, each in its own window: the
// block's new residues after that model's MAXL of context, not the longest
// MAXL's. MADE1 with a copy whose MAXL is 2000, on dense cut every 50211
// residues, where the windows decide some hits' values: MADE1's rows are the
// oracle's, and the copy's are those it gives alone.
TEST_CASE("HMMER long target - two models in one search: each gives the rows it gives alone", "[hmmer]") {
	Initialize();
	LongTargetOptions options;
	options.block_length = 50211;
	ModelRow longer = FixtureRow("MADE1");
	longer.hmm_name = "MADE1_maxl_2000";
	longer.max_instance_length = 2000;
	std::vector<Model> both;
	both.push_back(FixtureModel("MADE1"));
	both.push_back(BuildModel(longer));
	const LongTargetModels models(std::move(both), options);
	REQUIRE(models.MaxLength(0) == 426);
	REQUIRE(models.MaxLength(1) == 2000);
	const std::vector<Sequence> targets = TargetsOf("dense");
	std::vector<LongTargetHit> made1;
	std::vector<LongTargetHit> copy;
	for (const auto &hit : SearchInOrder(models, targets)) {
		(hit.model == 0 ? made1 : copy).push_back(hit);
	}
	CHECK(OracleDifference(models, Rows(models, targets, made1), "MADE1-dense", "block_length_50211") == "");

	std::vector<Model> one;
	one.push_back(BuildModel(longer));
	const LongTargetModels alone(std::move(one), options);
	const std::vector<LongTargetHit> copy_alone = SearchInOrder(alone, targets);
	REQUIRE(!copy_alone.empty());
	for (auto &hit : copy) {
		hit.model = 0;
	}
	CHECK(Texts(copy) == Texts(copy_alone));
}
#endif

#endif // MIINT_HAS_HMMER
