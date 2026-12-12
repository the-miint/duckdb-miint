#include "sequence_functions.hpp"
#include "sequence_utils.hpp"
#include "function_reference.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/limits.hpp"
#include "duckdb/common/types/vector.hpp"
#include "duckdb/common/vector_operations/unary_executor.hpp"
#include "duckdb/function/scalar_function.hpp"
#include "duckdb/main/extension/extension_loader.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/common/vector/list_vector.hpp"
#include "duckdb/common/vector/string_vector.hpp"
#include "duckdb/common/vector/struct_vector.hpp"
#include "duckdb/parser/parsed_data/create_scalar_function_info.hpp"
#include <array>

namespace duckdb {

// Import shared complement tables from sequence_utils.hpp
static constexpr auto &DNA_COMPLEMENT_TABLE = miint::DNA_COMPLEMENT_TABLE;
static constexpr auto &RNA_COMPLEMENT_TABLE = miint::RNA_COMPLEMENT_TABLE;

// DNA regexp lookup table for all 256 ASCII characters
// nullptr means invalid character
static constexpr std::array<const char *, 256> CreateDnaRegexpTable() {
	std::array<const char *, 256> table = {};
	// Initialize all to nullptr (invalid)
	for (size_t i = 0; i < 256; i++) {
		table[i] = nullptr;
	}
	// Uppercase unambiguous bases
	table['A'] = "A";
	table['C'] = "C";
	table['G'] = "G";
	table['T'] = "T";
	// Uppercase IUPAC ambiguity codes
	table['R'] = "[AG]";   // A or G
	table['Y'] = "[CT]";   // C or T
	table['S'] = "[CG]";   // C or G
	table['W'] = "[AT]";   // A or T
	table['K'] = "[GT]";   // G or T
	table['M'] = "[AC]";   // A or C
	table['B'] = "[CGT]";  // not A
	table['D'] = "[AGT]";  // not C
	table['H'] = "[ACT]";  // not G
	table['V'] = "[ACG]";  // not T
	table['N'] = "[ACGT]"; // any
	// Lowercase unambiguous bases
	table['a'] = "a";
	table['c'] = "c";
	table['g'] = "g";
	table['t'] = "t";
	// Lowercase IUPAC ambiguity codes
	table['r'] = "[ag]";
	table['y'] = "[ct]";
	table['s'] = "[cg]";
	table['w'] = "[at]";
	table['k'] = "[gt]";
	table['m'] = "[ac]";
	table['b'] = "[cgt]";
	table['d'] = "[agt]";
	table['h'] = "[act]";
	table['v'] = "[acg]";
	table['n'] = "[acgt]";
	// Gap characters - match any character in regex
	table['-'] = ".";
	table['.'] = ".";
	return table;
}

// RNA regexp lookup table for all 256 ASCII characters
// nullptr means invalid character
static constexpr std::array<const char *, 256> CreateRnaRegexpTable() {
	std::array<const char *, 256> table = {};
	// Initialize all to nullptr (invalid)
	for (size_t i = 0; i < 256; i++) {
		table[i] = nullptr;
	}
	// Uppercase unambiguous bases
	table['A'] = "A";
	table['C'] = "C";
	table['G'] = "G";
	table['U'] = "U";
	// Uppercase IUPAC ambiguity codes
	table['R'] = "[AG]";   // A or G
	table['Y'] = "[CU]";   // C or U
	table['S'] = "[CG]";   // C or G
	table['W'] = "[AU]";   // A or U
	table['K'] = "[GU]";   // G or U
	table['M'] = "[AC]";   // A or C
	table['B'] = "[CGU]";  // not A
	table['D'] = "[AGU]";  // not C
	table['H'] = "[ACU]";  // not G
	table['V'] = "[ACG]";  // not U
	table['N'] = "[ACGU]"; // any
	// Lowercase unambiguous bases
	table['a'] = "a";
	table['c'] = "c";
	table['g'] = "g";
	table['u'] = "u";
	// Lowercase IUPAC ambiguity codes
	table['r'] = "[ag]";
	table['y'] = "[cu]";
	table['s'] = "[cg]";
	table['w'] = "[au]";
	table['k'] = "[gu]";
	table['m'] = "[ac]";
	table['b'] = "[cgu]";
	table['d'] = "[agu]";
	table['h'] = "[acu]";
	table['v'] = "[acg]";
	table['n'] = "[acgu]";
	// Gap characters - match any character in regex
	table['-'] = ".";
	table['.'] = ".";
	return table;
}

static constexpr auto DNA_REGEXP_TABLE = CreateDnaRegexpTable();
static constexpr auto RNA_REGEXP_TABLE = CreateRnaRegexpTable();

// Molecule type strings for error messages
static constexpr const char DNA_TYPE[] = "DNA";
static constexpr const char RNA_TYPE[] = "RNA";

// Throws the error for a byte outside the molecule's alphabet; position is 1-based.
[[noreturn]] static void ThrowInvalidBase(const char *molecule, char base, idx_t position) {
	throw InvalidInputException("Invalid %s base '%c' at position %llu", molecule, base, position);
}

// Templated reverse complement operator - works for both DNA and RNA
template <const std::array<char, 256> &COMPLEMENT_TABLE, const char *MOLECULE_TYPE>
struct ReverseComplementOperator {
	// Kept out of line: inlined into DuckDB v2.0's ScalarExecutor loop, the per-string path compiles ~40% slower
	// than on v1.5 (15M 150 bp rows: 1290 vs 917 ms); out of line it matches v1.5 (937 ms).
	template <class INPUT_TYPE, class RESULT_TYPE>
	[[gnu::noinline]] static RESULT_TYPE Operation(INPUT_TYPE input, StringHeap &heap) {
		auto input_data = input.GetData();
		auto input_len = input.GetSize();

		// Pre-allocate result string for performance
		auto result_str = heap.EmptyString(input_len);
		auto result_data = result_str.GetDataWriteable();

		// Reverse complement: iterate input in reverse, compute complement
		for (idx_t i = 0; i < input_len; i++) {
			unsigned char base = static_cast<unsigned char>(input_data[input_len - 1 - i]);
			char complement = COMPLEMENT_TABLE[base];

			if (complement == 0) {
				ThrowInvalidBase(MOLECULE_TYPE, static_cast<char>(base), input_len - i);
			}

			result_data[i] = complement;
		}

		result_str.Finalize();
		return result_str;
	}
};

// Templated regexp conversion operator - works for both DNA and RNA
template <const std::array<const char *, 256> &REGEXP_TABLE, const char *MOLECULE_TYPE>
struct AsRegexpOperator {
	template <class INPUT_TYPE, class RESULT_TYPE>
	static RESULT_TYPE Operation(INPUT_TYPE input, StringHeap &heap) {
		auto input_data = input.GetData();
		auto input_len = input.GetSize();

		// First pass: validate and calculate output length
		idx_t output_len = 0;
		for (idx_t i = 0; i < input_len; i++) {
			unsigned char base = static_cast<unsigned char>(input_data[i]);
			const char *regexp = REGEXP_TABLE[base];

			if (regexp == nullptr) {
				ThrowInvalidBase(MOLECULE_TYPE, static_cast<char>(base), i + 1);
			}

			// Calculate length of this regexp fragment
			const char *p = regexp;
			while (*p) {
				output_len++;
				p++;
			}
		}

		// Allocate result string with exact size
		auto result_str = heap.EmptyString(output_len);
		auto result_data = result_str.GetDataWriteable();

		// Second pass: build the regexp string
		idx_t output_pos = 0;
		for (idx_t i = 0; i < input_len; i++) {
			unsigned char base = static_cast<unsigned char>(input_data[i]);
			const char *regexp = REGEXP_TABLE[base];

			// Copy the regexp fragment
			while (*regexp) {
				result_data[output_pos++] = *regexp++;
			}
		}

		result_str.Finalize();
		return result_str;
	}
};

// Type aliases for DNA and RNA operators
using DnaReverseComplementOperator = ReverseComplementOperator<DNA_COMPLEMENT_TABLE, DNA_TYPE>;
using RnaReverseComplementOperator = ReverseComplementOperator<RNA_COMPLEMENT_TABLE, RNA_TYPE>;
using DnaAsRegexpOperator = AsRegexpOperator<DNA_REGEXP_TABLE, DNA_TYPE>;
using RnaAsRegexpOperator = AsRegexpOperator<RNA_REGEXP_TABLE, RNA_TYPE>;

static void SequenceDnaReverseComplementFunction(DataChunk &args, ExpressionState &state, Vector &result) {
	UnaryExecutor::ExecuteString<string_t, string_t, DnaReverseComplementOperator>(args.data[0], result, args.size());
}

static void SequenceRnaReverseComplementFunction(DataChunk &args, ExpressionState &state, Vector &result) {
	UnaryExecutor::ExecuteString<string_t, string_t, RnaReverseComplementOperator>(args.data[0], result, args.size());
}

static void SequenceDnaAsRegexpFunction(DataChunk &args, ExpressionState &state, Vector &result) {
	UnaryExecutor::ExecuteString<string_t, string_t, DnaAsRegexpOperator>(args.data[0], result, args.size());
}

static void SequenceRnaAsRegexpFunction(DataChunk &args, ExpressionState &state, Vector &result) {
	UnaryExecutor::ExecuteString<string_t, string_t, RnaAsRegexpOperator>(args.data[0], result, args.size());
}

// sequence_split(seq, chunk_size) -> LIST(STRUCT(chunk_index INTEGER, chunk_data VARCHAR))
//
// Fixed-width chunking in a single linear pass. Replaces the quadratic SQL macro
// (list_transform + substring inside a lambda, which loses the ASCII fast path and
// degrades to O(L^2)). Here each chunk is a direct byte slice -> O(L) total, with the
// same bounded ~O(L)/record memory profile as the list_transform shape it replaces.
//   - last chunk = remainder (no padding); chunk_index dense, 0-based, ascending.
//   - empty sequence -> empty list (0 chunks); NULL seq/chunk_size -> NULL.
//
// The O(L^2) blow-up is DuckDB issue #23229: a lambda-captured column loses the
// statistics that select substring's O(1) ASCII fast path, so substring falls back to
// the Unicode path and rescans from byte 0 on every element. If that is fixed upstream,
// the pure-SQL list_transform macro becomes linear again -- prefer that and retire this
// function. https://github.com/duckdb/duckdb/issues/23229
static const LogicalType &SequenceSplitReturnType() {
	static const LogicalType type = LogicalType::LIST(
	    LogicalType::STRUCT({{"chunk_index", LogicalType::INTEGER}, {"chunk_data", LogicalType::VARCHAR}}));
	return type;
}

static void SequenceSplitFunction(DataChunk &args, ExpressionState &state, Vector &result) {
	const idx_t count = args.size();

	UnifiedVectorFormat seq_fmt, cs_fmt;
	args.data[0].ToUnifiedFormat(seq_fmt);
	args.data[1].ToUnifiedFormat(cs_fmt);
	const auto seq_data = UnifiedVectorFormat::GetData<string_t>(seq_fmt);
	const auto cs_data = UnifiedVectorFormat::GetData<int32_t>(cs_fmt);

	auto list_entries = FlatVector::GetDataMutable<list_entry_t>(result);
	auto &result_validity = FlatVector::ValidityMutable(result);

	// Pass 1: validate, NULL-propagate, and lay out per-row [offset, length) into the child.
	idx_t total_chunks = 0;
	for (idx_t row = 0; row < count; row++) {
		const auto si = seq_fmt.sel->get_index(row);
		const auto ci = cs_fmt.sel->get_index(row);
		if (!seq_fmt.validity.RowIsValid(si) || !cs_fmt.validity.RowIsValid(ci)) {
			result_validity.SetInvalid(row);
			list_entries[row].offset = total_chunks;
			list_entries[row].length = 0;
			continue;
		}
		const int32_t cs = cs_data[ci];
		if (cs <= 0) {
			throw InvalidInputException("sequence_split: chunk_size must be > 0 (got %d)", cs);
		}
		const idx_t len = seq_data[si].GetSize();
		const idx_t k = (len + static_cast<idx_t>(cs) - 1) / static_cast<idx_t>(cs); // ceil; len 0 -> 0
		// chunk_index is INTEGER; fail loud rather than silently wrap if the chunk count would
		// exceed it. Only reachable with a pathologically small chunk_size on a multi-GB record.
		if (k > static_cast<idx_t>(NumericLimits<int32_t>::Maximum())) {
			throw InvalidInputException("sequence_split: %llu-byte sequence at chunk_size %d yields %llu chunks, "
			                            "exceeding the INTEGER chunk_index limit (%d); use a larger chunk_size",
			                            static_cast<unsigned long long>(len), cs, static_cast<unsigned long long>(k),
			                            NumericLimits<int32_t>::Maximum());
		}
		list_entries[row].offset = total_chunks;
		list_entries[row].length = k;
		total_chunks += k;
	}

	// Reserve the flat child once (no per-row realloc), then fill.
	ListVector::Reserve(result, total_chunks);
	ListVector::SetListSize(result, total_chunks);
	auto &struct_vec = ListVector::GetChildMutable(result);
	auto &struct_children = StructVector::GetEntries(struct_vec);
	auto idx_data = FlatVector::GetDataMutable<int32_t>(struct_children[0]); // chunk_index
	auto &data_vec = struct_children[1];                                     // chunk_data VARCHAR
	auto chunk_str = FlatVector::GetDataMutable<string_t>(data_vec);

	// Pass 2: slice. chunk_data is a copy into the result heap (must outlive the input).
	for (idx_t row = 0; row < count; row++) {
		if (!result_validity.RowIsValid(row)) {
			continue;
		}
		const auto si = seq_fmt.sel->get_index(row);
		const auto ci = cs_fmt.sel->get_index(row);
		const idx_t cs = static_cast<idx_t>(cs_data[ci]);
		const string_t &s = seq_data[si];
		const char *ptr = s.GetData();
		const idx_t len = s.GetSize();
		const idx_t base = list_entries[row].offset;
		const idx_t k = list_entries[row].length;
		for (idx_t i = 0; i < k; i++) {
			const idx_t start = i * cs;
			const idx_t this_len = (start + cs <= len) ? cs : (len - start);
			const idx_t child_idx = base + i;
			idx_data[child_idx] = static_cast<int32_t>(i);
			chunk_str[child_idx] = StringVector::AddString(data_vec, ptr + start, this_len);
		}
	}
}

// ---------------------------------------------------------------------------
// Base composition, GC and k-mer counts
//
// Counts are the primitive: a genome's composition is the sum of its contigs', which a
// fraction per contig cannot give. GC follows Biopython's gc_fraction and its three treatments of
// ambiguity codes (see GcMode).
// ---------------------------------------------------------------------------

// The composition STRUCT's fields, in order: A, C, G, T or U, the IUPAC ambiguity codes, gaps.
static constexpr idx_t COMPOSITION_FIELDS = 16;
static constexpr idx_t COMPOSITION_A = 0;
static constexpr idx_t COMPOSITION_C = 1;
static constexpr idx_t COMPOSITION_G = 2;
static constexpr idx_t COMPOSITION_T_OR_U = 3;
static constexpr idx_t COMPOSITION_S = 6;
static constexpr idx_t COMPOSITION_W = 7;
static constexpr idx_t COMPOSITION_GAP = 15;
static constexpr char COMPOSITION_SYMBOLS[] = "ACG?RYSWKMBDHVN"; // '?' is T or U
static_assert(COMPOSITION_SYMBOLS[COMPOSITION_S] == 'S' && COMPOSITION_SYMBOLS[COMPOSITION_W] == 'W',
              "GC counts S and W by these indices");

// The field of each character a molecule accepts, either case, or -1.
static constexpr std::array<int8_t, 256> CreateCompositionTable(char t_or_u) {
	std::array<int8_t, 256> table = {};
	for (size_t i = 0; i < 256; i++) {
		table[i] = -1;
	}
	for (int8_t field = 0; field < static_cast<int8_t>(COMPOSITION_GAP); field++) {
		char upper = field == static_cast<int8_t>(COMPOSITION_T_OR_U) ? t_or_u : COMPOSITION_SYMBOLS[field];
		table[static_cast<unsigned char>(upper)] = field;
		table[static_cast<unsigned char>(upper - 'A' + 'a')] = field;
	}
	table['-'] = static_cast<int8_t>(COMPOSITION_GAP);
	table['.'] = static_cast<int8_t>(COMPOSITION_GAP);
	return table;
}

static constexpr auto DNA_COMPOSITION_TABLE = CreateCompositionTable('T');
static constexpr auto RNA_COMPOSITION_TABLE = CreateCompositionTable('U');

// The functions here accept exactly what the reverse-complement functions accept, so every
// sequence_dna_ / sequence_rna_ function refuses the same input.
static constexpr bool SameAlphabet(const std::array<int8_t, 256> &composition,
                                   const std::array<char, 256> &complement) {
	for (size_t i = 0; i < 256; i++) {
		if ((composition[i] >= 0) != (complement[i] != 0)) {
			return false;
		}
	}
	return true;
}
static_assert(SameAlphabet(DNA_COMPOSITION_TABLE, DNA_COMPLEMENT_TABLE), "DNA alphabets differ");
static_assert(SameAlphabet(RNA_COMPOSITION_TABLE, RNA_COMPLEMENT_TABLE), "RNA alphabets differ");

using Composition = std::array<int64_t, COMPOSITION_FIELDS>;

template <const std::array<int8_t, 256> &TABLE, const char *MOLECULE_TYPE>
static Composition CountComposition(const string_t &sequence) {
	Composition counts = {};
	const auto data = sequence.GetData();
	const auto len = sequence.GetSize();
	for (idx_t i = 0; i < len; i++) {
		const auto field = TABLE[static_cast<unsigned char>(data[i])];
		if (field < 0) {
			ThrowInvalidBase(MOLECULE_TYPE, data[i], i + 1);
		}
		counts[field]++;
	}
	return counts;
}

static LogicalType CompositionType(const char *t_or_u) {
	child_list_t<LogicalType> fields;
	for (idx_t field = 0; field < COMPOSITION_GAP; field++) {
		fields.emplace_back(field == COMPOSITION_T_OR_U ? string(t_or_u) : string(1, COMPOSITION_SYMBOLS[field]),
		                    LogicalType::BIGINT);
	}
	fields.emplace_back("gap", LogicalType::BIGINT);
	return LogicalType::STRUCT(std::move(fields));
}

template <const std::array<int8_t, 256> &TABLE, const char *MOLECULE_TYPE>
static void SequenceCompositionFunction(DataChunk &args, ExpressionState &state, Vector &result) {
	const idx_t count = args.size();
	UnifiedVectorFormat seq_fmt;
	args.data[0].ToUnifiedFormat(seq_fmt);
	const auto seq_data = UnifiedVectorFormat::GetData<string_t>(seq_fmt);

	auto &children = StructVector::GetEntries(result);
	std::array<int64_t *, COMPOSITION_FIELDS> out;
	for (idx_t field = 0; field < COMPOSITION_FIELDS; field++) {
		out[field] = FlatVector::GetDataMutable<int64_t>(children[field]);
	}
	for (idx_t row = 0; row < count; row++) {
		const auto si = seq_fmt.sel->get_index(row);
		if (!seq_fmt.validity.RowIsValid(si)) {
			SetStructRowNull(result, row);
			continue;
		}
		const auto counts = CountComposition<TABLE, MOLECULE_TYPE>(seq_data[si]);
		for (idx_t field = 0; field < COMPOSITION_FIELDS; field++) {
			out[field][row] = counts[field];
		}
	}
}

// The three treatments of ambiguity codes in Biopython's Bio.SeqUtils.gc_fraction (its `ambiguous` argument), so a
// sequence's GC here is the value a Biopython user gets for it:
// - remove (the default): G, C and S are GC, over A, C, G, T (U), S and W; other codes and gaps are dropped;
// - ignore: G, C and S are GC, over every symbol, gaps included;
// - weighted: as ignore, with each other code adding the share of its bases that are G or C.
// Nothing to count gives 0, as gc_fraction returns. Biopython also takes X, which these alphabets refuse.
enum class GcMode { REMOVE, IGNORE, WEIGHTED };

// The share of each composition field's bases that are G or C, in COMPOSITION_SYMBOLS' order then gap: the IUPAC
// definitions, as Biopython tabulates them (_gc_values in Bio/SeqUtils/__init__.py; its license is in
// THIRD_PARTY_LICENSES.md).
static constexpr std::array<double, COMPOSITION_FIELDS> GC_WEIGHT = {
    0.0,       1.0,       1.0,       0.0,       // A C G T(U)
    0.5,       0.5,       1.0,       0.0,       // R Y S W
    0.5,       0.5,       2.0 / 3.0, 1.0 / 3.0, // K M B D
    1.0 / 3.0, 2.0 / 3.0, 0.5,       0.0,       // H V N gap
};
template <const char *FUNCTION_NAME>
static GcMode ParseGcMode(const string_t &mode) {
	const auto text = mode.GetString();
	if (text == "remove") {
		return GcMode::REMOVE;
	}
	if (text == "ignore") {
		return GcMode::IGNORE;
	}
	if (text == "weighted") {
		return GcMode::WEIGHTED;
	}
	throw InvalidInputException("%s: ambiguous must be 'remove', 'ignore' or 'weighted', got '%s'", FUNCTION_NAME,
	                            text);
}

static double GcFraction(const Composition &counts, GcMode mode) {
	const auto gc_symbols = counts[COMPOSITION_G] + counts[COMPOSITION_C] + counts[COMPOSITION_S];
	int64_t length = 0;
	if (mode == GcMode::REMOVE) {
		length = gc_symbols + counts[COMPOSITION_A] + counts[COMPOSITION_T_OR_U] + counts[COMPOSITION_W];
	} else {
		for (const auto count : counts) {
			length += count;
		}
	}
	if (length == 0) {
		return 0.0;
	}
	double gc = static_cast<double>(gc_symbols);
	if (mode == GcMode::WEIGHTED) {
		gc = 0.0;
		for (idx_t field = 0; field < COMPOSITION_FIELDS; field++) {
			gc += static_cast<double>(counts[field]) * GC_WEIGHT[field];
		}
	}
	return gc / static_cast<double>(length);
}

// One or two arguments: the sequence, and the mode (default 'remove'). A NULL in either gives NULL, but an
// invalid mode is an error even beside a NULL sequence, as Biopython checks the mode before the sequence.
template <const std::array<int8_t, 256> &TABLE, const char *MOLECULE_TYPE, const char *FUNCTION_NAME>
static void SequenceGcFunction(DataChunk &args, ExpressionState &state, Vector &result) {
	const idx_t count = args.size();
	const bool has_mode = args.ColumnCount() > 1;
	UnifiedVectorFormat seq_fmt, mode_fmt;
	args.data[0].ToUnifiedFormat(seq_fmt);
	if (has_mode) {
		args.data[1].ToUnifiedFormat(mode_fmt);
	}
	const auto seq_data = UnifiedVectorFormat::GetData<string_t>(seq_fmt);
	const auto mode_data = has_mode ? UnifiedVectorFormat::GetData<string_t>(mode_fmt) : nullptr;
	auto out = FlatVector::GetDataMutable<double>(result);
	auto &validity = FlatVector::ValidityMutable(result);
	for (idx_t row = 0; row < count; row++) {
		const auto si = seq_fmt.sel->get_index(row);
		GcMode mode = GcMode::REMOVE;
		if (has_mode) {
			const auto mi = mode_fmt.sel->get_index(row);
			if (!mode_fmt.validity.RowIsValid(mi)) {
				validity.SetInvalid(row);
				continue;
			}
			mode = ParseGcMode<FUNCTION_NAME>(mode_data[mi]);
		}
		if (!seq_fmt.validity.RowIsValid(si)) {
			validity.SetInvalid(row);
			continue;
		}
		out[row] = GcFraction(CountComposition<TABLE, MOLECULE_TYPE>(seq_data[si]), mode);
	}
}

static constexpr int32_t KMER_MIN = 2;
static constexpr int32_t KMER_MAX = 4;

static const LogicalType &KmerCountsType() {
	static const LogicalType type = LogicalType::MAP(LogicalType::VARCHAR, LogicalType::BIGINT);
	return type;
}

// Overlapping windows on the strand given. A window holding anything but A, C, G or T (U)
// names no single k-mer and is skipped. Keys are upper case; a k-mer's 2-bit code orders
// A < C < G < T (U), so the keys come out in lexicographic order.
template <const std::array<int8_t, 256> &TABLE, const char *MOLECULE_TYPE, const char *FUNCTION_NAME>
static void SequenceKmerCountsFunction(DataChunk &args, ExpressionState &state, Vector &result) {
	const idx_t count = args.size();
	UnifiedVectorFormat seq_fmt, k_fmt;
	args.data[0].ToUnifiedFormat(seq_fmt);
	args.data[1].ToUnifiedFormat(k_fmt);
	const auto seq_data = UnifiedVectorFormat::GetData<string_t>(seq_fmt);
	const auto k_data = UnifiedVectorFormat::GetData<int32_t>(k_fmt);

	auto list_entries = FlatVector::GetDataMutable<list_entry_t>(result);
	auto &result_validity = FlatVector::ValidityMutable(result);
	const char t_or_u = TABLE['T'] >= 0 ? 'T' : 'U';
	const char letters[4] = {'A', 'C', 'G', t_or_u};

	idx_t total = 0;
	for (idx_t row = 0; row < count; row++) {
		const auto si = seq_fmt.sel->get_index(row);
		const auto ki = k_fmt.sel->get_index(row);
		list_entries[row].offset = total;
		list_entries[row].length = 0;
		if (!seq_fmt.validity.RowIsValid(si) || !k_fmt.validity.RowIsValid(ki)) {
			result_validity.SetInvalid(row);
			continue;
		}
		const int32_t k = k_data[ki];
		if (k < KMER_MIN || k > KMER_MAX) {
			throw InvalidInputException("%s: k must be 2, 3 or 4, got %d", FUNCTION_NAME, k);
		}

		std::array<int64_t, 1 << (2 * KMER_MAX)> counts = {};
		const uint32_t mask = (1u << (2 * k)) - 1;
		uint32_t code = 0;
		int32_t run = 0;
		const auto data = seq_data[si].GetData();
		const auto len = seq_data[si].GetSize();
		for (idx_t i = 0; i < len; i++) {
			const auto field = TABLE[static_cast<unsigned char>(data[i])];
			if (field < 0) {
				ThrowInvalidBase(MOLECULE_TYPE, data[i], i + 1);
			}
			if (field > static_cast<int8_t>(COMPOSITION_T_OR_U)) {
				run = 0;
				continue;
			}
			code = ((code << 2) | static_cast<uint32_t>(field)) & mask;
			if (++run >= k) {
				counts[code]++;
			}
		}

		idx_t present = 0;
		for (uint32_t c = 0; c <= mask; c++) {
			present += counts[c] > 0;
		}
		ListVector::Reserve(result, total + present);
		auto &entries = StructVector::GetEntries(ListVector::GetChildMutable(result));
		auto keys = FlatVector::GetDataMutable<string_t>(entries[0]);
		auto values = FlatVector::GetDataMutable<int64_t>(entries[1]);
		idx_t out = total;
		char kmer[KMER_MAX];
		for (uint32_t c = 0; c <= mask; c++) {
			if (counts[c] == 0) {
				continue;
			}
			for (int32_t j = 0; j < k; j++) {
				kmer[j] = letters[(c >> (2 * (k - 1 - j))) & 3];
			}
			keys[out] = StringVector::AddString(entries[0], kmer, static_cast<idx_t>(k));
			values[out] = counts[c];
			out++;
		}
		list_entries[row].length = present;
		total += present;
		ListVector::SetListSize(result, total);
	}
}

static constexpr const char SEQUENCE_DNA_GC[] = "sequence_dna_gc";
static constexpr const char SEQUENCE_RNA_GC[] = "sequence_rna_gc";
static constexpr const char SEQUENCE_DNA_KMER_COUNTS[] = "sequence_dna_kmer_counts";
static constexpr const char SEQUENCE_RNA_KMER_COUNTS[] = "sequence_rna_kmer_counts";

static void RegisterWithReference(ExtensionLoader &loader, ScalarFunction fn) {
	fn.SetFallible();
	::miint::reference::Register(loader, std::move(fn));
}

// sequence_dna_gc / sequence_rna_gc take the mode as an optional second argument, as Biopython's gc_fraction does.
static void RegisterGc(ExtensionLoader &loader, const char *name, scalar_function_t function) {
	const auto sequence = FunctionParameter(Identifier("sequence"), LogicalType::VARCHAR);
	const auto ambiguous = FunctionParameter(Identifier("ambiguous"), LogicalType::VARCHAR);
	ScalarFunction one(name, {sequence}, LogicalType::DOUBLE, function);
	ScalarFunction two(name, {sequence, ambiguous}, LogicalType::DOUBLE, function);
	ScalarFunctionSet set(name);
	for (auto *overload : {&one, &two}) {
		overload->SetFallible();
		set.AddFunction(*overload);
	}
	::miint::reference::Register(loader, std::move(set));
}

void SequenceFunctions::Register(ExtensionLoader &loader) {
	ScalarFunction sequence_dna_reverse_complement("sequence_dna_reverse_complement", {LogicalType::VARCHAR},
	                                               LogicalType::VARCHAR, SequenceDnaReverseComplementFunction);
	sequence_dna_reverse_complement.SetFallible();
	loader.RegisterFunction(sequence_dna_reverse_complement);

	ScalarFunction sequence_rna_reverse_complement("sequence_rna_reverse_complement", {LogicalType::VARCHAR},
	                                               LogicalType::VARCHAR, SequenceRnaReverseComplementFunction);
	sequence_rna_reverse_complement.SetFallible();
	loader.RegisterFunction(sequence_rna_reverse_complement);

	ScalarFunction sequence_dna_as_regexp("sequence_dna_as_regexp", {LogicalType::VARCHAR}, LogicalType::VARCHAR,
	                                      SequenceDnaAsRegexpFunction);
	sequence_dna_as_regexp.SetFallible();
	loader.RegisterFunction(sequence_dna_as_regexp);

	ScalarFunction sequence_rna_as_regexp("sequence_rna_as_regexp", {LogicalType::VARCHAR}, LogicalType::VARCHAR,
	                                      SequenceRnaAsRegexpFunction);
	sequence_rna_as_regexp.SetFallible();
	loader.RegisterFunction(sequence_rna_as_regexp);

	ScalarFunction sequence_split("sequence_split", {LogicalType::VARCHAR, LogicalType::INTEGER},
	                              SequenceSplitReturnType(), SequenceSplitFunction);
	sequence_split.SetNullHandling(FunctionNullHandling::SPECIAL_HANDLING);
	sequence_split.SetFallible();
	loader.RegisterFunction(sequence_split);

	const auto sequence = FunctionParameter(Identifier("sequence"), LogicalType::VARCHAR);
	const auto k = FunctionParameter(Identifier("k"), LogicalType::INTEGER);
	RegisterWithReference(loader, ScalarFunction("sequence_dna_composition", {sequence}, CompositionType("T"),
	                                             SequenceCompositionFunction<DNA_COMPOSITION_TABLE, DNA_TYPE>));
	RegisterWithReference(loader, ScalarFunction("sequence_rna_composition", {sequence}, CompositionType("U"),
	                                             SequenceCompositionFunction<RNA_COMPOSITION_TABLE, RNA_TYPE>));
	RegisterGc(loader, SEQUENCE_DNA_GC, SequenceGcFunction<DNA_COMPOSITION_TABLE, DNA_TYPE, SEQUENCE_DNA_GC>);
	RegisterGc(loader, SEQUENCE_RNA_GC, SequenceGcFunction<RNA_COMPOSITION_TABLE, RNA_TYPE, SEQUENCE_RNA_GC>);
	RegisterWithReference(
	    loader, ScalarFunction("sequence_dna_kmer_counts", {sequence, k}, KmerCountsType(),
	                           SequenceKmerCountsFunction<DNA_COMPOSITION_TABLE, DNA_TYPE, SEQUENCE_DNA_KMER_COUNTS>));
	RegisterWithReference(
	    loader, ScalarFunction("sequence_rna_kmer_counts", {sequence, k}, KmerCountsType(),
	                           SequenceKmerCountsFunction<RNA_COMPOSITION_TABLE, RNA_TYPE, SEQUENCE_RNA_KMER_COUNTS>));
}

} // namespace duckdb
