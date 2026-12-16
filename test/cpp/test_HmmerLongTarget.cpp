#ifdef MIINT_HAS_HMMER
// miint::hmmer's long-target search, HMMER's nhmmer in process: its models.
//
// nhmmer takes DNA or RNA queries of one alphabet, and sizes its windows (and
// its E-values' W) by each model's MAXL, the model file's or, for a file
// without one, the one it computes (nhmmer.c:941). The expected MAXLs are
// oracle_nhmmer's W for each fixture with its MAXL line removed: 426 for MADE1
// and 188 for RF00001, the same as the files' own.
#include <catch2/catch_test_macros.hpp>

#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "HmmerLongTarget.hpp"
#include "HmmerModel.hpp"
#include "HmmerProfile.hpp"
#include "hmmer_test_helpers.hpp"

using miint::hmmer::Initialize;
using miint::hmmer::LongTargetModels;
using miint_test::ExpectThrows;
using miint_test::Models;
using miint_test::SmallModel;
#ifndef __EMSCRIPTEN__
using miint::hmmer::BuildModel;
using miint::hmmer::Model;
using miint::hmmer::ModelRow;
using miint_test::ReadFile;
using miint_test::RowOf;
#endif

namespace {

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

#endif // MIINT_HAS_HMMER
