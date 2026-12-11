// SPDX-License-Identifier: MIT
//
// A temporary file for tests that need one on disk.

#pragma once

#include <chrono>
#include <filesystem>
#include <fstream>
#include <string>
#include <system_error>

namespace miint_test {

// A file in the temporary directory, named `<stem>_<steady-clock ticks><extension>`, holding `text`. It is removed when
// the object goes, also when a REQUIRE fails first.
struct TempFile {
	std::string path;

	TempFile(const std::string &text, const std::string &stem, const std::string &extension)
	    : path((std::filesystem::temp_directory_path() /
	            (stem + "_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + extension))
	               .string()) {
		std::ofstream out(path, std::ios::binary);
		out << text;
	}
	~TempFile() {
		std::error_code ignored;
		std::filesystem::remove(path, ignored);
	}

	TempFile(const TempFile &) = delete;
	TempFile &operator=(const TempFile &) = delete;
};

} // namespace miint_test
