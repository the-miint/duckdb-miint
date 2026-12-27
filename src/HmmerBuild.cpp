#include "HmmerBuild.hpp"

#include <stdexcept>

namespace miint {
namespace hmmer {

void CheckBuildOptions(const BuildOptions &) {
	throw std::logic_error("not built yet");
}

struct ProfileBuilder::State {};

ProfileBuilder::ProfileBuilder(const BuildOptions &) {
	throw std::logic_error("not built yet");
}

ProfileBuilder::~ProfileBuilder() = default;
ProfileBuilder::ProfileBuilder(ProfileBuilder &&other) noexcept = default;
ProfileBuilder &ProfileBuilder::operator=(ProfileBuilder &&other) noexcept = default;

ProfileHmm ProfileBuilder::Build(const Alignment &) {
	throw std::logic_error("not built yet");
}

ProfileHmm BuildProfile(const Alignment &, const BuildOptions &) {
	throw std::logic_error("not built yet");
}

} // namespace hmmer
} // namespace miint
