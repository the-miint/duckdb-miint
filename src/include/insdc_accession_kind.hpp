#pragma once

#include "duckdb/main/extension/extension_loader.hpp"

namespace duckdb {

// insdc_accession_kind(accession VARCHAR) -> VARCHAR: the kind read_ena takes an accession
// for (miint::ENAParser::DetectAccessionType), or NULL for a string that is not one.
class INSDCAccessionKindFunction {
public:
	static void Register(ExtensionLoader &loader);
};

} // namespace duckdb
