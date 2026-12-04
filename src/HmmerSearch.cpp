#include "HmmerSearch.hpp"

#include <utility>

extern "C" {
#include "hmmer.h"
}

namespace miint {
namespace hmmer {

void CheckSearchOptions(const SearchOptions &) {
	throw std::runtime_error("CheckSearchOptions: not implemented");
}

struct SearchModels::Parts {};

SearchModels::SearchModels(std::vector<Model>, const SearchOptions &) {
	throw std::runtime_error("SearchModels: not implemented");
}
SearchModels::SearchModels(SearchModels &&other) noexcept = default;
SearchModels &SearchModels::operator=(SearchModels &&other) noexcept = default;
SearchModels::~SearchModels() = default;

size_t SearchModels::Size() const {
	throw std::runtime_error("SearchModels: not implemented");
}
const char *SearchModels::Name(size_t) const {
	throw std::runtime_error("SearchModels: not implemented");
}
const char *SearchModels::Accession(size_t) const {
	throw std::runtime_error("SearchModels: not implemented");
}

struct Searcher::Parts {};

Searcher::Searcher(const SearchModels &) {
	throw std::runtime_error("Searcher: not implemented");
}
Searcher::Searcher(Searcher &&other) noexcept = default;
Searcher &Searcher::operator=(Searcher &&other) noexcept = default;
Searcher::~Searcher() = default;

void Searcher::Search(std::string_view, std::vector<DomainHit> &) {
	throw std::runtime_error("Searcher: not implemented");
}

} // namespace hmmer
} // namespace miint
