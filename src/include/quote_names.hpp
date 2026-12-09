#pragma once

#include <string>
#include <vector>

namespace miint {

// "'a', 'b', ... (n more)": the first ten names, quoted, in the order given.
inline std::string QuoteSome(const std::vector<std::string> &names) {
	constexpr size_t cap = 10;
	std::string out;
	for (size_t i = 0; i < names.size() && i < cap; ++i) {
		out += (i ? ", '" : "'") + names[i] + "'";
	}
	if (names.size() > cap) {
		out += ", ... (" + std::to_string(names.size() - cap) + " more)";
	}
	return out;
}

} // namespace miint
