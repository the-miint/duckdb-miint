#include "HmmerLongTarget.hpp"

#include <utility>

namespace miint {
namespace hmmer {

struct LongTargetModels::Parts {
	std::vector<Model> models;
};

LongTargetModels::LongTargetModels(std::vector<Model> models) : parts(new Parts {std::move(models)}) {
}

LongTargetModels::LongTargetModels(LongTargetModels &&other) noexcept = default;
LongTargetModels &LongTargetModels::operator=(LongTargetModels &&other) noexcept = default;
LongTargetModels::~LongTargetModels() = default;

size_t LongTargetModels::Size() const {
	return parts->models.size();
}

int64_t LongTargetModels::MaxLength(size_t model) const {
	return -1;
}

} // namespace hmmer
} // namespace miint
