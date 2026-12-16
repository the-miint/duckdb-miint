#include "HmmerLongTarget.hpp"

#include <stdexcept>
#include <string>
#include <utility>

#include "HmmerInternal.hpp"

namespace miint {
namespace hmmer {

namespace {

// Throws what the LongTargetModels constructor says it throws.
void CheckModels(const std::vector<Model> &models) {
	for (const auto &model : models) {
		const P7_HMM &hmm = model.Hmm();
		if (hmm.abc->type != eslDNA && hmm.abc->type != eslRNA) {
			throw std::invalid_argument(std::string("Model '") + hmm.name + "' is " +
			                            esl_abc_DecodeType(hmm.abc->type) + ": nhmmer expects DNA or RNA");
		}
	}
	for (const auto &model : models) {
		const P7_HMM &first = models.front().Hmm();
		const P7_HMM &hmm = model.Hmm();
		if (hmm.abc->type != first.abc->type) {
			throw std::invalid_argument(std::string("Model '") + first.name + "' is " +
			                            esl_abc_DecodeType(first.abc->type) + " and model '" + hmm.name + "' is " +
			                            esl_abc_DecodeType(hmm.abc->type) + ": a search's models share one alphabet");
		}
	}
}

} // namespace

struct LongTargetModels::Parts {
	std::vector<Model> models;
	LongTargetOptions options;
};

LongTargetModels::LongTargetModels(std::vector<Model> models, const LongTargetOptions &options) {
	CheckModels(models);
	// Anything an earlier call on this thread left must not be taken as this
	// setup's.
	TakeExceptionMessage();
	for (auto &model : models) {
		P7_HMM &hmm = model.Hmm();
		// As nhmmer gives a model without a MAXL one (nhmmer.c:941). BuildModel
		// leaves -1 for no MAXL, and any other value is in range. The only
		// failure in reach is memory's: eslERANGE needs a MAXL above the bound
		// the computation starts from.
		if (hmm.max_length == -1 && p7_Builder_MaxLength(&hmm, p7_DEFAULT_WINDOW_BETA) != eslOK) {
			ThrowOutOfMemory();
		}
	}
	parts.reset(new Parts {std::move(models), options});
}

LongTargetModels::LongTargetModels(LongTargetModels &&other) noexcept = default;
LongTargetModels &LongTargetModels::operator=(LongTargetModels &&other) noexcept = default;
LongTargetModels::~LongTargetModels() = default;

size_t LongTargetModels::Size() const {
	return parts->models.size();
}

const char *LongTargetModels::Name(size_t model) const {
	return parts->models[model].Hmm().name;
}

const char *LongTargetModels::Accession(size_t model) const {
	return parts->models[model].Hmm().acc;
}

int64_t LongTargetModels::MaxLength(size_t model) const {
	return parts->models[model].Hmm().max_length;
}

size_t LongTargetModels::Blocks(int64_t length) const {
	return 0;
}

void LongTargetModels::Finish(uint64_t residues, std::vector<LongTargetHit> &hits) const {
}

struct LongTargetSearcher::Parts {
	const LongTargetModels *models;
};

LongTargetSearcher::LongTargetSearcher(const LongTargetModels &models) : parts(new Parts {&models}) {
}

LongTargetSearcher::LongTargetSearcher(LongTargetSearcher &&other) noexcept = default;
LongTargetSearcher &LongTargetSearcher::operator=(LongTargetSearcher &&other) noexcept = default;
LongTargetSearcher::~LongTargetSearcher() = default;

void LongTargetSearcher::Search(std::string_view sequence, uint64_t index, size_t block,
                                std::vector<LongTargetHit> &hits, const std::function<void()> &check) {
}

} // namespace hmmer
} // namespace miint
