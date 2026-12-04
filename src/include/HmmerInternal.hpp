#pragma once

// What miint's HMMER code shares that names HMMER's or Easel's types: the
// sources and tests in HMMER_MIINT_SOURCES (cmake/deps/hmmer.cmake), which have
// HMMER's include path. Nothing else can include it.
#include <cstdio>
#include <new>
#include <string>

#include "HmmerProfile.hpp"

extern "C" {
#include "hmmer.h"
}

namespace miint {
namespace hmmer {

struct HmmFileCloser {
	void operator()(P7_HMMFILE *hfp) const {
		p7_hmmfile_Close(hfp);
	}
};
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

// A HMMER call that can fail only for want of memory has failed. Its exception
// message is taken, so that it cannot be blamed on a later call.
[[noreturn]] inline void ThrowOutOfMemory() {
	TakeExceptionMessage();
	throw std::bad_alloc();
}

// A real number as an error message shows it.
inline std::string Number(double value) {
	char text[32];
	std::snprintf(text, sizeof(text), "%g", value);
	return text;
}

} // namespace hmmer
} // namespace miint
