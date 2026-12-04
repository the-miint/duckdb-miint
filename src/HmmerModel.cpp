#include "HmmerModel.hpp"

#include <utility>

extern "C" {
#include "hmmer.h"
}

namespace miint {
namespace hmmer {

namespace {

struct AlphabetDestroyer {
	void operator()(ESL_ALPHABET *abc) const {
		esl_alphabet_Destroy(abc);
	}
};
struct ModelDestroyer {
	void operator()(P7_HMM *hmm) const {
		p7_hmm_Destroy(hmm);
	}
};

} // namespace

struct Model::Parts {
	std::unique_ptr<ESL_ALPHABET, AlphabetDestroyer> abc; // the model borrows it: declared first, destroyed last
	std::unique_ptr<P7_HMM, ModelDestroyer> hmm;
};

Model::Model(std::unique_ptr<Parts> parts) : parts(std::move(parts)) {
}
Model::Model(Model &&other) noexcept = default;
Model &Model::operator=(Model &&other) noexcept = default;
Model::~Model() = default;

const p7_hmm_s &Model::Hmm() const {
	return *parts->hmm;
}

Model BuildModel(const ModelRow &) {
	throw std::runtime_error("BuildModel: not implemented");
}

} // namespace hmmer
} // namespace miint
