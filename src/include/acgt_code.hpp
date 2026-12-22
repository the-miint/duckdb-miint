#pragma once

#include <array>
#include <cstdint>

namespace miint {

// The 2-bit code of a nucleotide, in either case: A 0, C 1, G 2, T 3, and -1 for
// anything else. Packed sequences and k-mer codes order bases this way.
inline constexpr std::array<int8_t, 256> ACGT_CODE = [] {
	std::array<int8_t, 256> table {};
	table.fill(-1);
	table['A'] = table['a'] = 0;
	table['C'] = table['c'] = 1;
	table['G'] = table['g'] = 2;
	table['T'] = table['t'] = 3;
	return table;
}();

inline int8_t AcgtCode(char c) {
	return ACGT_CODE[static_cast<unsigned char>(c)];
}

} // namespace miint
