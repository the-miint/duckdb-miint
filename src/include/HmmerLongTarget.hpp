#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

#include "HmmerModel.hpp"

// HMMER's nhmmer, in process: long sequences searched, both strands, against
// DNA or RNA profile HMMs built from rows (HmmerModel.hpp). Nothing here exposes
// a HMMER or Easel type.
namespace miint {
namespace hmmer {

// A long-target search's models, set up once.
class LongTargetModels {
public:
	// Takes <models> as nhmmer takes its queries. Throws std::invalid_argument
	// when a model is neither DNA nor RNA (naming the first such model), or when
	// the models mix DNA and RNA (naming the first model and the first of the
	// other alphabet). Each message starts "Model '<name>'", as BuildModel's do.
	// A model without a MAXL (its row's max_instance_length NULL) gets the one
	// nhmmer computes for it: p7_Builder_MaxLength() at nhmmer's default tail
	// mass, p7_DEFAULT_WINDOW_BETA.
	explicit LongTargetModels(std::vector<Model> models);
	LongTargetModels(LongTargetModels &&other) noexcept;
	LongTargetModels &operator=(LongTargetModels &&other) noexcept;
	~LongTargetModels();

	size_t Size() const;

	// The model's MAXL: the longest an instance of it is expected to be, which
	// sizes nhmmer's windows and its E-values' W.
	int64_t MaxLength(size_t model) const;

private:
	struct Parts; // defined in HmmerLongTarget.cpp
	std::unique_ptr<Parts> parts;
};

} // namespace hmmer
} // namespace miint
