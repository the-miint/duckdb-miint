#include "sra_run.hpp"

#include "sra_codecs.hpp"
#include "sra_column.hpp"
#include "sra_name.hpp"
#include "QualScore.hpp"

#include <algorithm>
#include <cstring>
#include <optional>

namespace miint {
namespace sra {

namespace {

// The columns the reader takes reads, qualities, read boundaries and spot names from. Only their
// encodings must be supported; a run may store other columns (454 signal, say) any way it likes.
const std::set<std::string> &ColumnsRead() {
	static const std::set<std::string> COLUMNS = {"READ",     "ALTREAD",   "QUALITY", "ORIGINAL_QUALITY", "READ_START",
	                                              "READ_LEN", "READ_TYPE", "NAME",    "NAME_FMT",         "SPOT_NAME",
	                                              "RAW_NAME", "X",         "Y"};
	return COLUMNS;
}

// Sequence-table types whose decoding has been checked against fasterq-dump; the version after
// '#' may vary.
bool SupportedTableType(const std::string &type) {
	static const std::set<std::string> TYPES = {"NCBI:SRA:Illumina:tbl:phred:v2", "NCBI:SRA:GenericFastq:sequence",
	                                            "NCBI:SRA:GenericFastq:sequence_nanopore", "NCBI:align:tbl:seq"};
	return TYPES.count(type.substr(0, type.find('#'))) > 0;
}

bool Has(const std::vector<std::string> &v, const std::string &x) {
	return std::find(v.begin(), v.end(), x) != v.end();
}

} // namespace

RunFacts GatherRunFacts(const SraTable &table) {
	RunFacts f;
	f.in_database = table.InDatabase();
	f.database_tables = table.DatabaseTables();
	f.table_type = table.TableType();
	f.delite = table.Metadata().Find("SOFTWARE/delite") != nullptr ||
	           (table.DatabaseMetadata() && table.DatabaseMetadata()->Find("SOFTWARE/delite") != nullptr);
	for (const auto &name : table.PhysicalColumns()) {
		f.physical_columns.insert(name);
		std::string md_path = table.ColumnDir(name) + "/" + KDB_METADATA;
		std::string expr = "(no schema)";
		if (table.Archive().Find(md_path) != nullptr) {
			MetadataNode md = ParseMetadata(table.Archive().ReadFile(md_path));
			if (const MetadataNode *schema = md.Find("schema")) {
				auto it = schema->attrs.find("expr");
				expr = it == schema->attrs.end() ? std::string() : it->second;
			}
		}
		f.encodings[name] = expr;
	}
	for (const auto &kv : table.StaticColumns()) {
		f.static_columns.insert(kv.first);
	}
	if (const StaticColumn *pai = table.Static("PRIMARY_ALIGNMENT_ID")) {
		f.static_primary_alignment_id = pai->row;
	}
	return f;
}

void ClassifyRun(const RunFacts &f) {
	// Aligned data (cSRA): reads stored against a reference must be restored from alignments.
	for (const char *t : {"PRIMARY_ALIGNMENT", "SECONDARY_ALIGNMENT", "REFERENCE"}) {
		if (Has(f.database_tables, t)) {
			throw SraUnsupportedError(std::string("cSRA (aligned reads, with a ") + t + " table) is not supported");
		}
	}
	if (f.physical_columns.count("CMP_READ") || f.physical_columns.count("PRIMARY_ALIGNMENT_ID") ||
	    f.static_primary_alignment_id.find_first_not_of('\0') != std::string::npos) {
		throw SraUnsupportedError("cSRA (reads stored against alignments) is not supported");
	}
	// Native PacBio and Nanopore consensus databases keep their reads elsewhere than SEQUENCE.
	for (const char *t : {"CONSENSUS", "ZMW_METRICS", "PASSES"}) {
		if (Has(f.database_tables, t)) {
			throw SraUnsupportedError(std::string("a PacBio or Nanopore database with a ") + t +
			                          " table (consensus or polymerase reads) is not supported");
		}
	}
	if (f.in_database && !Has(f.database_tables, "SEQUENCE")) {
		throw SraUnsupportedError("the database has no SEQUENCE table");
	}
	// SRA Lite replaces original qualities with synthesized ones.
	auto has_column = [&](const char *c) {
		return f.physical_columns.count(c) || f.static_columns.count(c);
	};
	if (f.delite || (!has_column("QUALITY") && !has_column("ORIGINAL_QUALITY"))) {
		throw SraUnsupportedError("SRA Lite (no original qualities) is not supported");
	}
	if (!SupportedTableType(f.table_type)) {
		throw SraUnsupportedError("table type '" + f.table_type + "' is not supported");
	}
	for (const auto &kv : f.encodings) {
		if (ColumnsRead().count(kv.first) && !ParseEncoding(kv.second)) {
			throw SraUnsupportedError("column '" + kv.first + "' uses encoding '" + kv.second +
			                          "', which is not supported");
		}
	}
}

// ---------------------------------------------------------------------------------------------
// Spots

namespace {

// One logical column of the table, from its directory or from a static cell, with the decoded
// blob of the last row read kept for the next.
class ColumnSource {
public:
	ColumnSource(const SraTable &table, const std::string &name, const std::string &expected_type) : name_(name) {
		std::string type;
		if (table.HasPhysical(name)) {
			physical_ = std::make_unique<PhysicalColumn>(table, name);
			type = physical_->Type();
		} else {
			static_ = table.Static(name);
			type = static_->type;
		}
		if (type != expected_type) {
			throw SraUnsupportedError("column '" + name + "' stores '" + type + "', not '" + expected_type + "'");
		}
		type_ = ElementTypeOf(type);
		if (static_) {
			const uint64_t row_bits = uint64_t(static_->row.size()) * BITS_PER_BYTE;
			uint64_t bits = static_->size_bits ? *static_->size_bits : row_bits;
			if (bits % type_.bits != 0 || bits > row_bits) {
				throw SraFormatError("static column '" + name + "' has a cell of " + std::to_string(bits) + " bits");
			}
			static_count_ = bits / type_.bits;
		}
	}

	static bool Exists(const SraTable &table, const std::string &name) {
		return table.HasPhysical(name) || table.Static(name) != nullptr;
	}

	// The row ids the column covers.
	void Range(int64_t &first, uint64_t &count) const {
		if (static_) {
			first = static_->start_id;
			count = static_->row_count;
			return;
		}
		const auto &blobs = physical_->Index().blobs;
		if (blobs.empty()) {
			first = 1;
			count = 0;
			return;
		}
		// ColumnIndex checked that the last blob's end is representable; the span is taken
		// unsigned, which holds any difference of two row ids.
		first = blobs.front().start_id;
		count = uint64_t(blobs.back().start_id) + blobs.back().id_count - uint64_t(first);
	}

	// The row's elements: `count` elements of the column's width, starting `offset` elements
	// into `data` (bit-packed below 8 bits).
	void Cell(int64_t row, const uint8_t *&data, uint64_t &offset, uint64_t &count) {
		if (static_) {
			if (row < static_->start_id || uint64_t(row) - uint64_t(static_->start_id) >= static_->row_count) {
				throw SraFormatError("static column '" + name_ + "' has no row " + std::to_string(row));
			}
			data = reinterpret_cast<const uint8_t *>(static_->row.data());
			offset = 0;
			count = static_count_;
			return;
		}
		if (current_ == nullptr || row < current_->start_id ||
		    row >= current_->start_id + int64_t(current_->id_count)) {
			// current_ names the decoded blob only once it is decoded, so a failed decode leaves
			// no stale pairing behind.
			const BlobLoc &loc = physical_->Index().Locate(row);
			current_ = nullptr;
			blob_ = DecodeBlob(physical_->ReadVdbBlob(loc), physical_->Encoding(), type_);
			current_ = &loc;
			run_hint_ = 0;
		}
		uint32_t length;
		blob_.page_map.Row(uint64_t(row - current_->start_id), length, offset, run_hint_);
		data = blob_.data.data();
		count = length;
	}

	void PrefetchRows(int64_t first, int64_t end) const {
		if (physical_) {
			physical_->PrefetchRows(first, end);
		}
	}

	// The row's cell as text (an ascii column).
	std::string Text(int64_t row) {
		const uint8_t *data;
		uint64_t offset, count;
		Cell(row, data, offset, count);
		return std::string(reinterpret_cast<const char *>(data) + offset, count);
	}

	// The first element of an I32 cell, or nothing when the cell is empty.
	std::optional<int32_t> FirstInt(int64_t row) {
		const uint8_t *data;
		uint64_t offset, count;
		Cell(row, data, offset, count);
		if (count == 0) {
			return std::nullopt;
		}
		int32_t v;
		std::memcpy(&v, data + offset * sizeof(v), sizeof(v));
		return v;
	}

	template <typename T>
	void Values(int64_t row, std::vector<T> &out) {
		const uint8_t *data;
		uint64_t offset, count;
		Cell(row, data, offset, count);
		out.resize(count);
		if (count) {
			std::memcpy(out.data(), data + offset * sizeof(T), count * sizeof(T));
		}
	}

private:
	std::string name_;
	ElementType type_;
	const StaticColumn *static_ = nullptr;
	uint64_t static_count_ = 0;
	std::unique_ptr<PhysicalColumn> physical_;
	const BlobLoc *current_ = nullptr;
	DecodedBlob blob_;
	size_t run_hint_ = 0; // the page-map run of the row read last
};

// INSDC 4na: each bit a base (A=1, C=2, G=4, T=8), so an ambiguity code is the OR of its bases.
// The text of each code is INSDC_dna_4na_map_CHARSET from ncbi-vdb's interfaces/insdc/insdc.h.
constexpr char FOUR_NA_TEXT[] = ".ACMGRSVTWYHKDBN";
constexpr uint8_t FOUR_NA_MASK = 0xf; // four bits, one per base
static_assert(sizeof(FOUR_NA_TEXT) - 1 == FOUR_NA_MASK + 1, "a character for every 4na code");
// 2na: two bits a base, packed most significant first.
constexpr int TWO_NA_BITS = 2;
constexpr uint8_t TWO_NA_MASK = 3;

} // namespace

namespace {
bool StartsWith(const std::string &s, const std::string &prefix) {
	return s.compare(0, prefix.size(), prefix) == 0;
}
} // namespace

struct SpotReader::Impl {
	std::shared_ptr<const SraTable> table;
	std::unique_ptr<ColumnSource> read, altread, quality, read_start, read_len, read_type;

	// How the schema names spots (NAME = _out_name, its first alternative whose inputs exist).
	enum class Naming {
		None,     // no alternative resolves: fasterq-dump prints no $sn
		NoCoord,  // format_spot_name_no_coord(fmt): align tables
		Coord,    // format_spot_name(fmt, X, Y [, spot_name]): skeyname tables
		SpotName, // the stored name verbatim
	};
	Naming naming = Naming::None;
	std::string fixed_format;               // align tables without RAW_NAME: '$R'
	std::unique_ptr<ColumnSource> name_fmt; // NAME_FMT, or RAW_NAME on align:tbl:seq#2
	std::shared_ptr<const SkeyIndex> skey;  // projects a format for rows with an empty NAME_FMT
	uint32_t skey_ord = 0;                  // the ordinal of the last key projected, and the key
	std::string skey_key;
	std::unique_ptr<ColumnSource> x, y;      // coordinates
	std::unique_ptr<ColumnSource> spot_name; // SPOT_NAME, or RAW_NAME

	void ResolveNaming(const SraTable &t, const Impl *share_from);
	int64_t first = 1;
	uint64_t count = 0;
	std::vector<uint8_t> bases4na;
};

SpotReader::SpotReader(std::shared_ptr<const SraTable> table, const SpotReader *share_from)
    : impl_(std::make_unique<Impl>()) {
	Impl &m = *impl_;
	m.table = std::move(table);
	const SraTable &t = *m.table;
	auto need = [&](const char *name, const char *type) {
		if (!ColumnSource::Exists(t, name)) {
			throw SraUnsupportedError(std::string("the table has no ") + name + " column");
		}
		return std::make_unique<ColumnSource>(t, name, type);
	};
	m.read = need("READ", "INSDC:2na:packed");
	if (ColumnSource::Exists(t, "ALTREAD")) {
		m.altread = std::make_unique<ColumnSource>(t, "ALTREAD", "INSDC:4na:bin");
	}
	// The schemas read original qualities first; older tables have only QUALITY.
	const char *qual = ColumnSource::Exists(t, "ORIGINAL_QUALITY") ? "ORIGINAL_QUALITY" : "QUALITY";
	m.quality = need(qual, "INSDC:quality:phred");
	m.read_start = need("READ_START", "INSDC:coord:zero");
	m.read_len = need("READ_LEN", "INSDC:coord:len");
	if (ColumnSource::Exists(t, "READ_TYPE")) {
		m.read_type = std::make_unique<ColumnSource>(t, "READ_TYPE", "INSDC:SRA:xread_type");
	}
	if (const MetadataNode *rna = t.Metadata().Find("RNA_FLAG")) {
		if (rna->value == "1") {
			throw SraUnsupportedError("RNA_FLAG is set (bases would print T as U), which no public run surveyed did");
		}
	}
	// fasterq-dump iterates over the rows of READ.
	m.read->Range(m.first, m.count);
	m.ResolveNaming(t, share_from ? share_from->impl_.get() : nullptr);
}

// Chooses how spots are named, as VDB resolves the schema's alternatives when a cursor opens:
//   align:tbl:seq    out_name_fmt = .RAW_NAME | '$R' (#2), '$R' (#1.x); no coordinates
//   skeyname tables  out_name_fmt = idx:text:project<'skey'>(.NAME_FMT), X = .X, Y = .Y,
//                    out_spot_name = .SPOT_NAME | .RAW_NAME
//   _out_name = format_spot_name(fmt, X, Y, spot_name) | format_spot_name(fmt, X, Y)
//             | format_spot_name_no_coord(fmt) | out_spot_name
void SpotReader::Impl::ResolveNaming(const SraTable &t, const Impl *share_from) {
	Impl &m = *this;
	auto ascii = [&](const char *name) {
		return ColumnSource::Exists(t, name) ? std::make_unique<ColumnSource>(t, name, "ascii") : nullptr;
	};
	const std::string type = t.TableType();
	if (StartsWith(type, "NCBI:align:tbl:seq")) {
		m.naming = Naming::NoCoord;
		bool raw_name_format = !StartsWith(type, "NCBI:align:tbl:seq#1");
		m.name_fmt = raw_name_format ? ascii("RAW_NAME") : nullptr;
		if (!m.name_fmt) {
			m.fixed_format = "$R";
		}
		return;
	}
	m.spot_name = ascii("SPOT_NAME");
	if (!m.spot_name) {
		m.spot_name = ascii("RAW_NAME");
	}
	// The format exists only through the index: without it, VDB cannot build the projection and
	// names fall back to the stored spot name, whatever NAME_FMT holds.
	std::string skey_path = t.Prefix() + "idx/skey";
	if (t.Archive().Find(skey_path) != nullptr) {
		m.name_fmt = ascii("NAME_FMT");
		if (!m.name_fmt) {
			throw SraUnsupportedError("an skey index without a NAME_FMT column (an older spot-name schema, which no "
			                          "public run surveyed had)");
		}
		if (share_from && share_from->table == table && share_from->skey) {
			m.skey = share_from->skey;
		} else {
			m.skey = std::make_shared<const SkeyIndex>(t.Archive().ReadFile(skey_path));
		}
	}
	if (m.name_fmt) {
		if (ColumnSource::Exists(t, "X") && ColumnSource::Exists(t, "Y")) {
			m.x = std::make_unique<ColumnSource>(t, "X", "INSDC:coord:val");
			m.y = std::make_unique<ColumnSource>(t, "Y", "INSDC:coord:val");
			m.naming = Naming::Coord;
		} else {
			m.naming = Naming::NoCoord;
			m.spot_name.reset(); // format_spot_name_no_coord takes the format only
		}
	} else if (m.spot_name) {
		m.naming = Naming::SpotName;
	}
}

SpotReader::~SpotReader() = default;

void SpotReader::PrefetchRows(int64_t first, int64_t end) {
	Impl &m = *impl_;
	for (auto *col : {m.read.get(), m.altread.get(), m.quality.get(), m.read_start.get(), m.read_len.get(),
	                  m.read_type.get(), m.name_fmt.get(), m.x.get(), m.y.get(), m.spot_name.get()}) {
		if (col) {
			col->PrefetchRows(first, end);
		}
	}
}

int64_t SpotReader::FirstRow() const {
	return impl_->first;
}

uint64_t SpotReader::RowCount() const {
	return impl_->count;
}

void SpotReader::Read(int64_t row_id, Spot &out) {
	Impl &m = *impl_;
	out.row_id = row_id;
	// Built only for an error: Read runs once per spot.
	auto where = [row_id] {
		return "spot " + std::to_string(row_id);
	};

	// READ = 2na bases, two bits each, most significant first, widened to 4na and ORed with the
	// right-aligned ALTREAD (ambiguity codes): bit_or<ALIGN_RIGHT> in the schema.
	const uint8_t *data;
	uint64_t offset, n;
	m.read->Cell(row_id, data, offset, n);
	m.bases4na.resize(n);
	for (uint64_t i = 0; i < n; i++) {
		uint64_t bit = (offset + i) * TWO_NA_BITS;
		const int from_top = BITS_PER_BYTE - TWO_NA_BITS - int(bit % BITS_PER_BYTE);
		uint8_t two_na = (data[bit / BITS_PER_BYTE] >> from_top) & TWO_NA_MASK;
		m.bases4na[i] = uint8_t(1u << two_na);
	}
	if (m.altread) {
		const uint8_t *alt;
		uint64_t alt_off, alt_n;
		m.altread->Cell(row_id, alt, alt_off, alt_n);
		if (alt_n > n) {
			throw SraFormatError(where() + ": ALTREAD is longer than READ");
		}
		for (uint64_t j = 0; j < alt_n; j++) {
			m.bases4na[n - alt_n + j] |= alt[alt_off + j];
		}
	}
	out.bases.resize(n);
	for (uint64_t i = 0; i < n; i++) {
		out.bases[i] = FOUR_NA_TEXT[m.bases4na[i] & FOUR_NA_MASK];
	}

	m.quality->Values(row_id, out.quality);
	m.read_start->Values(row_id, out.read_start);
	m.read_len->Values(row_id, out.read_len);
	out.has_read_type = m.read_type != nullptr;
	if (m.read_type) {
		m.read_type->Values(row_id, out.read_type);
	} else {
		out.read_type.clear();
	}

	// The spot's name.
	using Naming = Impl::Naming;
	out.has_name = m.naming != Naming::None;
	out.name.clear();
	if (m.naming == Naming::SpotName) {
		out.name = m.spot_name->Text(row_id);
	} else if (m.naming != Naming::None) {
		std::string fmt = m.name_fmt ? m.name_fmt->Text(row_id) : m.fixed_format;
		if (fmt.empty() && m.skey) {
			uint32_t ord = m.skey->Ordinal(row_id);
			if (ord != m.skey_ord) {
				m.skey_key = m.skey->KeyOfOrdinal(ord);
				m.skey_ord = ord;
			}
			fmt = m.skey_key;
		}
		std::string stored = m.spot_name ? m.spot_name->Text(row_id) : std::string();
		if (m.naming == Naming::Coord) {
			out.name = FormatSpotName(fmt, m.x->FirstInt(row_id), m.y->FirstInt(row_id), row_id, stored);
		} else {
			out.name = FormatSpotNameNoCoord(fmt, row_id, stored);
		}
	}

	if (out.has_name) {
		CheckSpotName(out.name, row_id);
	}

	// fasterq-dump's per-spot checks (fq_seq_ua_iter.c); each stops the run.
	if (out.read_start.size() != out.read_len.size()) {
		throw SraFormatError(where() + ": READ_START has " + std::to_string(out.read_start.size()) +
		                     " reads but READ_LEN has " + std::to_string(out.read_len.size()));
	}
	for (size_t i = 0; i < out.read_len.size(); i++) {
		if (out.read_start[i] < 0 || uint64_t(out.read_start[i]) + out.read_len[i] > n) {
			throw SraFormatError(where() + ": read " + std::to_string(i + 1) + " runs past the spot's " +
			                     std::to_string(n) + " bases");
		}
	}
	if (out.quality.size() != n) {
		throw SraFormatError(where() + ": " + std::to_string(n) + " bases but " + std::to_string(out.quality.size()) +
		                     " qualities");
	}
}

void SpotReader::ReadLayout(int64_t row_id, Spot &out) {
	Impl &m = *impl_;
	out.row_id = row_id;
	m.read_len->Values(row_id, out.read_len);
	out.has_read_type = m.read_type != nullptr;
	if (m.read_type) {
		m.read_type->Values(row_id, out.read_type);
	} else {
		out.read_type.clear();
	}
}

namespace {
constexpr uint8_t READ_TYPE_BIOLOGICAL = 1;

void Emit(const Spot &spot, uint32_t read_number, uint32_t destination, size_t start, size_t len,
          std::vector<SraRead> &out) {
	SraRead r;
	r.spot = spot.row_id;
	r.read_number = read_number;
	r.destination = destination;
	r.has_name = spot.has_name;
	r.name = spot.name;
	r.bases = spot.bases.substr(start, len);
	r.quality.resize(len);
	// fasterq-dump prints every score from MAX_PHRED_QUALITY up as '~'.
	for (size_t i = 0; i < len; i++) {
		r.quality[i] = std::min(spot.quality[start + i], MAX_PHRED_QUALITY);
	}
	out.push_back(std::move(r));
}

bool Biological(const Spot &spot, size_t i) {
	return (spot.read_type[i] & READ_TYPE_BIOLOGICAL) == READ_TYPE_BIOLOGICAL;
}
} // namespace

namespace {
// A read fasterq-dump writes: its index in the spot (0-based) and the file it goes to.
struct PlannedRead {
	uint32_t index;
	uint32_t destination;
};

// Which of a spot's reads fasterq-dump writes, and where (tbl_join.c), from its read lengths and
// types and, for a one-read spot, its whole length. Appends to out.
void PlanSpot(const Spot &spot, uint64_t spot_len, SplitMode mode, bool include_technical,
              std::vector<PlannedRead> &out) {
	// split-3 always skips technical reads (perform_fastq_split_3_join).
	bool skip_tech = mode == SplitMode::Split3 || !include_technical;
	auto where = [&spot] {
		return "spot " + std::to_string(spot.row_id);
	};
	bool use_types = skip_tech && spot.has_read_type;
	if (use_types && spot.read_type.size() != spot.read_len.size()) {
		throw SraFormatError(where() + ": READ_TYPE has " + std::to_string(spot.read_type.size()) +
		                     " reads but READ_LEN has " + std::to_string(spot.read_len.size()));
	}
	const size_t reads = spot.read_len.size();

	// A one-read spot is written whole, tested on its whole length (filter1).
	if (reads == 1) {
		if (spot_len == 0) {
			return;
		}
		if (use_types && !spot.read_type.empty() && !Biological(spot, 0)) {
			return;
		}
		out.push_back({0, UNPAIRED_FILE});
		return;
	}

	if (mode == SplitMode::Spot) {
		// print_fastq_n_reads_split: every non-empty read that passes the filter, in place.
		for (size_t i = 0; i < reads; i++) {
			if (spot.read_len[i] == 0 || (use_types && !Biological(spot, i))) {
				continue;
			}
			out.push_back({uint32_t(i), UNPAIRED_FILE});
		}
		return;
	}

	// print_fastq_n_reads_split_3, the routing of sra-tools' fasterq-dump (tools/external/fasterq-dump/
	// tbl_join.c; public domain, THIRD_PARTY_LICENSES.md), as is the one-read filter1 path above:
	// mates are numbered by the reads written, and a spot with fewer than two non-empty biological
	// reads goes to the unpaired file.
	if (!spot.has_read_type) {
		throw SraUnsupportedError("split-3 needs READ_TYPE, which this table lacks");
	}
	uint32_t valid_reads = 0, valid_bio_reads = 0;
	for (size_t i = 0; i < reads; i++) {
		if (spot.read_len[i] > 0) {
			valid_reads++;
			if (Biological(spot, i)) {
				valid_bio_reads++;
			}
		}
	}
	if (valid_reads == 0) {
		return;
	}
	uint32_t write_id = MATE_1_FILE;
	for (size_t i = 0; i < reads; i++) {
		if (spot.read_len[i] == 0 || !Biological(spot, i)) {
			continue;
		}
		if (valid_bio_reads < 2) {
			write_id = UNPAIRED_FILE;
		}
		out.push_back({uint32_t(i), write_id});
		if (write_id != UNPAIRED_FILE) {
			write_id++;
		}
	}
}
} // namespace

void RouteSpot(const Spot &spot, SplitMode mode, bool include_technical, std::vector<SraRead> &out) {
	std::vector<PlannedRead> plan;
	PlanSpot(spot, spot.bases.size(), mode, include_technical, plan);
	for (const PlannedRead &p : plan) {
		if (spot.read_len.size() == 1) {
			Emit(spot, 1, p.destination, 0, spot.bases.size(), out);
		} else {
			Emit(spot, p.index + 1, p.destination, size_t(spot.read_start[p.index]), spot.read_len[p.index], out);
		}
	}
}

uint64_t RowsOfSpot(const Spot &layout, SplitMode mode, bool include_technical) {
	uint64_t spot_len = 0;
	for (uint32_t len : layout.read_len) {
		spot_len += len;
	}
	std::vector<PlannedRead> plan;
	PlanSpot(layout, spot_len, mode, include_technical, plan);
	if (mode == SplitMode::Spot) {
		return plan.size();
	}
	return plan.empty() ? 0 : 1;
}

void RowsForSpot(std::vector<SraRead> &reads, SplitMode mode, std::vector<SraRow> &out) {
	if (reads.empty()) {
		return;
	}
	if (mode == SplitMode::Spot) {
		for (auto &r : reads) {
			SraRow row;
			row.spot = r.spot;
			row.read_number = r.read_number;
			row.read1 = std::move(r);
			out.push_back(std::move(row));
		}
		return;
	}
	// split-3 writes one spot's reads either all to the unpaired file (at most one read: the only
	// non-empty biological one) or to files 1, 2, ...
	SraRow row;
	row.spot = reads[0].spot;
	row.read_number = reads[0].read_number;
	for (auto &r : reads) {
		if (r.destination > MATE_2_FILE) {
			throw SraUnsupportedError("spot " + std::to_string(r.spot) +
			                          " has a third biological read, which a split_3 row cannot hold; "
			                          "use split => 'spot'");
		}
	}
	if (reads[0].destination == UNPAIRED_FILE) {
		if (reads.size() != 1) {
			throw SraFormatError("spot " + std::to_string(row.spot) + " routes " + std::to_string(reads.size()) +
			                     " reads to the unpaired file");
		}
		row.read1 = std::move(reads[0]);
	} else {
		if (reads.size() != 2 || reads[0].destination != MATE_1_FILE || reads[1].destination != MATE_2_FILE) {
			throw SraFormatError("spot " + std::to_string(row.spot) + " does not route to mates 1 and 2");
		}
		row.read1 = std::move(reads[0]);
		row.read2 = std::move(reads[1]);
		row.paired = true;
	}
	out.push_back(std::move(row));
}

} // namespace sra
} // namespace miint
