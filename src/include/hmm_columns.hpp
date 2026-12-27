#pragma once

#include "duckdb/function/table_function.hpp"

#include <string>

namespace miint {
namespace hmmer {
struct ProfileHmm;
} // namespace hmmer
} // namespace miint

namespace duckdb {

// One profile HMM per row, in read_hmm's columns but its filepath, in its order and with its
// types: what read_hmm and build_hmm output first. A search reads models from such rows.
namespace hmm_columns {

// Appends the columns' types and names.
void Declare(vector<LogicalType> &return_types, vector<Identifier> &names);

// The type of column <name>. Throws InternalException if there is none.
LogicalType Type(const std::string &name);

// Writes <model> into row <row> of <output>'s first columns, the ones Declare appends.
void WriteRow(DataChunk &output, idx_t row, const miint::hmmer::ProfileHmm &model);

} // namespace hmm_columns
} // namespace duckdb
