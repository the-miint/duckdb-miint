#include "Minimap2Aligner.hpp"
#include <minimap2/bseq.h>
#include <minimap2/minimap.h>
#include <minimap2/mmpriv.h>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <stdexcept>

// When MIINT_USE_JEMALLOC is defined, minimap2 is compiled with malloc/free
// redirected to duckdb_je_* (jemalloc). Our C++ code must free minimap2-allocated
// memory through the same allocator. On builds without jemalloc (musl, macOS),
// minimap2 uses system malloc and we use system free.
#ifdef MIINT_USE_JEMALLOC
#include "duckdb_je_decl.h"
#define MM_FREE(ptr) duckdb_je_free(ptr)
#else
#define MM_FREE(ptr) free(ptr)
#endif

namespace miint {

// Custom deleters
void Minimap2IndexDeleter::operator()(mm_idx_t *idx) const {
	if (idx) {
		mm_idx_destroy(idx);
	}
}

void Minimap2TbufDeleter::operator()(mm_tbuf_t *tbuf) const {
	if (tbuf) {
		mm_tbuf_destroy(tbuf);
	}
}

// SharedMinimap2Index implementation
SharedMinimap2Index::SharedMinimap2Index(const std::string &index_path, const Minimap2Config &config) : mopt_() {
	mm_idxopt_t iopt;
	Minimap2Aligner::InitOptions(config, iopt, mopt_);
	mm_idx_t *raw_idx = nullptr;
	Minimap2Aligner::LoadIndexFromFile(index_path, iopt, raw_idx, subject_names_);
	index_.reset(raw_idx);
	mm_mapopt_update(&mopt_, index_.get());
}

SharedMinimap2Index::SharedMinimap2Index(Minimap2IndexPtr idx, const mm_mapopt_t &mopt,
                                         std::vector<std::string> subject_names)
    : index_(std::move(idx)), mopt_(mopt), subject_names_(std::move(subject_names)) {
}

SharedMinimap2Index::~SharedMinimap2Index() = default;

const mm_idx_t *SharedMinimap2Index::index() const {
	return index_.get();
}

const mm_mapopt_t &SharedMinimap2Index::mapopt() const {
	return mopt_;
}

const std::vector<std::string> &SharedMinimap2Index::subject_names() const {
	return subject_names_;
}

// Static helper: initialize indexing and mapping options from config
void Minimap2Aligner::InitOptions(const Minimap2Config &config, mm_idxopt_t &iopt, mm_mapopt_t &mopt) {
	// Initialize with default values first (required before mm_set_opt)
	mm_idxopt_init(&iopt);
	mm_mapopt_init(&mopt);

	// Apply preset-specific options
	if (mm_set_opt(config.preset.c_str(), &iopt, &mopt) != 0) {
		throw std::runtime_error("Unknown minimap2 preset: " + config.preset);
	}

	// Validate preset set valid k and w values
	if (iopt.k <= 0 || iopt.k > 28) {
		throw std::runtime_error("Preset '" + config.preset + "' set invalid k-mer size: " + std::to_string(iopt.k));
	}
	if (iopt.w <= 0 || iopt.w >= 256) {
		throw std::runtime_error("Preset '" + config.preset + "' set invalid window size: " + std::to_string(iopt.w));
	}

	// Override k and w if specified
	if (config.k > 0) {
		if (config.k > 28) {
			throw std::runtime_error("k-mer size must be <= 28 (got " + std::to_string(config.k) + ")");
		}
		iopt.k = static_cast<short>(config.k);
	}
	if (config.w > 0) {
		if (config.w >= 256) {
			throw std::runtime_error("Window size must be < 256 (got " + std::to_string(config.w) + ")");
		}
		iopt.w = static_cast<short>(config.w);
	}

	// Enable CIGAR output
	mopt.flag |= MM_F_CIGAR;

	// Enable EQX mode (=/X instead of M)
	if (config.eqx) {
		mopt.flag |= MM_F_EQX;
	}

	// Enable MD tag output
	mopt.flag |= MM_F_OUT_MD;

	// Set max secondary alignments
	// best_n controls how many chains go to DP alignment and how many
	// secondary alignments are retained. Match minimap2 command-line
	// behavior: -N sets best_n directly (default 5).
	mopt.best_n = config.max_secondary;

	// Coverage pre-filter threshold
	mopt.min_chain_coverage = config.min_chain_coverage;

	// High-occurrence minimizer filter (-f). Applied after mm_set_opt so it overrides the
	// preset -- `sr` sets mid_occ=1000, max_occ=5000, which masks nearly every minimizer in a
	// set of near-identical homologous sequences (#187). The three values were already put into
	// minimap2's own representation at bind, so this is a straight assignment; mid_occ <= 0 is
	// what makes mm_mapopt_update derive the threshold from mid_occ_frac.
	if (config.occ_filter_set) {
		mopt.mid_occ_frac = config.occ_mid_frac;
		mopt.mid_occ = config.occ_mid;
		if (config.occ_max >= 0) {
			mopt.max_occ = config.occ_max;
		}
	}
}

// True if another index part starts at `reader`'s current file position.
//
// Peeks only the 4-byte MM_IDX_MAGIC header that mm_idx_dump writes at the start
// of every part (index.c), then rewinds — it never decodes the part, which for a
// multi-GB index would mean holding two whole parts just to answer "is there
// another?".
//
// Preferred over mm_idx_reader_eof, whose file-position heuristic (feof ||
// ftell == the whole-file size captured at open) reports "not eof" for a
// single-part file that merely has trailing bytes (a padded transfer, an
// appended sidecar), hard-failing a load minimap2 itself accepts. mm_idx_load
// requires this exact magic as its first 4 bytes and rejects anything else, so a
// false positive here (trailing junk that happens to start with the magic) fails
// no differently than a full confirming read would.
//
// `reader` always wraps a validated .mmi file on every path that reaches here
// (Bind rejects anything is_index_file() doesn't accept), so this is always the
// FILE*-backed (is_idx) branch of mm_idx_reader_t and fp.idx is the member in
// play. fgetpos/fsetpos (fpos_t), not ftell/fseek (long): a first part at or
// beyond 2GiB would silently wrap or fail ftell's 32-bit `long` on an LLP64
// platform (Windows), landing the rewind mid-part-2 instead of at its start.
static bool NextPartExists(mm_idx_reader_t *reader) {
	fpos_t rewind_pos;
	if (fgetpos(reader->fp.idx, &rewind_pos) != 0) {
		throw std::runtime_error("Failed to read index file position while probing for a next part");
	}
	char magic[4];
	const size_t n = fread(magic, 1, sizeof(magic), reader->fp.idx);
	const bool exists = (n == sizeof(magic)) && (strncmp(magic, MM_IDX_MAGIC, sizeof(magic)) == 0);
	if (fsetpos(reader->fp.idx, &rewind_pos) != 0) {
		throw std::runtime_error("Failed to rewind index file position after probing for a next part");
	}
	return exists;
}

// Copy out a loaded index's reference names, rejecting an index that carries an
// unnamed sequence. Shared by the single-part loader and the part reader so the
// invariant, and the message when it is violated, are stated once.
static std::vector<std::string> ExtractSubjectNames(const mm_idx_t &idx, const std::string &source) {
	std::vector<std::string> names;
	names.reserve(idx.n_seq);
	for (uint32_t i = 0; i < idx.n_seq; i++) {
		if (!idx.seq[i].name) {
			throw std::runtime_error("Index contains unnamed sequence at position " + std::to_string(i) +
			                         " in file: " + source);
		}
		names.push_back(std::string(idx.seq[i].name));
	}
	return names;
}

// Static helper: load index from .mmi file
void Minimap2Aligner::LoadIndexFromFile(const std::string &path, const mm_idxopt_t &iopt, mm_idx_t *&out_idx,
                                        std::vector<std::string> &out_names) {
	// Both table functions load prebuilt indexes through Minimap2PartCursor now.
	// This loader remains for callers that require a single part and have no
	// way to stream (Minimap2Aligner::load_index, SharedMinimap2Index(path,
	// config)), which is why it rejects a multi-part file rather than reading
	// part 1 and silently dropping the rest.
	//
	// RAII for both the reader and each part: every throw below (the multi-part
	// rejection, an unnamed sequence, a failed probe) would otherwise have to
	// remember to close and destroy by hand.
	std::unique_ptr<mm_idx_reader_t, decltype(&mm_idx_reader_close)> reader(
	    mm_idx_reader_open(path.c_str(), &iopt, nullptr), mm_idx_reader_close);
	if (!reader) {
		throw std::runtime_error("Cannot open index file: " + path);
	}

	Minimap2IndexPtr idx(mm_idx_reader_read(reader.get(), 1));
	if (!idx) {
		throw std::runtime_error("Failed to load index from: " + path);
	}

	// Detect a second part by peeking its header, never by decoding it: a
	// multi-part index is by definition one that may not fit in memory, so
	// reading part 2 in full just to reject it can bad_alloc on what is supposed
	// to be a clean "single-part only" error.
	if (NextPartExists(reader.get())) {
		throw std::runtime_error(
		    "Index file '" + path +
		    "' has multiple parts (built with 'minimap2 -I <batch_size>' smaller than the reference set). This "
		    "loader only supports single-part indexes. align_minimap2(index_path := ...) streams multi-part "
		    "indexes automatically; other callers of a prebuilt index require a single part.");
	}

	out_names = ExtractSubjectNames(*idx, path);
	out_idx = idx.release();
}

// Minimap2IndexReader implementation.
Minimap2IndexReader::Minimap2IndexReader(const std::string &index_path, const Minimap2Config &config, int n_threads)
    : index_path_(index_path), n_threads_(n_threads < 1 ? 1 : n_threads) {
#ifdef __EMSCRIPTEN__
	// minimap2 would start its threads with pthread_create: in wasm a thread is a
	// Web Worker that may not start while the thread that asked for it waits on it,
	// and a build without -pthread has none.
	n_threads_ = 1;
#endif
	mm_idxopt_t iopt;
	Minimap2Aligner::InitOptions(config, iopt, mopt_template_);
	reader_ = mm_idx_reader_open(index_path.c_str(), &iopt, nullptr);
	if (!reader_) {
		throw std::runtime_error("Cannot open index file: " + index_path);
	}
}

Minimap2IndexReader::~Minimap2IndexReader() {
	if (reader_) {
		mm_idx_reader_close(reader_);
	}
}

bool Minimap2IndexReader::AtEof() {
	return !NextPartExists(reader_);
}

std::shared_ptr<SharedMinimap2Index> Minimap2IndexReader::ReadNextPart() {
	// For a prebuilt .mmi, n_threads_ build the part's hash tables (the
	// is_idx path of mm_idx_reader_read, in miint's minimap2).
	//
	// Wrapped in the RAII deleter immediately: this is the exact memory-pressure
	// regime (a multi-part index is only in play when a whole reference doesn't
	// fit) where make_shared's control-block allocation below can throw
	// bad_alloc. A raw mm_idx_t* held across that throw would leak a whole
	// index part with nothing left to free it.
	Minimap2IndexPtr idx(mm_idx_reader_read(reader_, n_threads_));
	if (!idx) {
		return nullptr;
	}

	std::vector<std::string> names = ExtractSubjectNames(*idx, index_path_);

	// mm_mapopt_update derives mid_occ from the loaded index's own minimizer
	// distribution, so it must run against THIS part — reusing an earlier
	// part's mopt would carry over the wrong high-occurrence filter threshold.
	mm_mapopt_t mopt = mopt_template_;
	mm_mapopt_update(&mopt, idx.get());

	return std::make_shared<SharedMinimap2Index>(std::move(idx), mopt, std::move(names));
}

// Constructor
Minimap2Aligner::Minimap2Aligner(const Minimap2Config &config)
    : config_(config), iopt_(std::make_unique<mm_idxopt_t>()), mopt_(std::make_unique<mm_mapopt_t>()),
      tbuf_(mm_tbuf_init()) {
	InitOptions(config_, *iopt_, *mopt_);
}

// Destructor
Minimap2Aligner::~Minimap2Aligner() {
	MM_FREE(md_buf_);
}

// Move constructor
Minimap2Aligner::Minimap2Aligner(Minimap2Aligner &&other) noexcept
    : config_(std::move(other.config_)), iopt_(std::move(other.iopt_)), mopt_(std::move(other.mopt_)),
      index_(std::move(other.index_)), subject_names_(std::move(other.subject_names_)), tbuf_(std::move(other.tbuf_)),
      shared_index_(std::move(other.shared_index_)), md_buf_(other.md_buf_), md_max_len_(other.md_max_len_) {
	other.md_buf_ = nullptr;
	other.md_max_len_ = 0;
}

// Move assignment
Minimap2Aligner &Minimap2Aligner::operator=(Minimap2Aligner &&other) noexcept {
	if (this != &other) {
		config_ = std::move(other.config_);
		iopt_ = std::move(other.iopt_);
		mopt_ = std::move(other.mopt_);
		index_ = std::move(other.index_);
		subject_names_ = std::move(other.subject_names_);
		tbuf_ = std::move(other.tbuf_);
		shared_index_ = std::move(other.shared_index_);
		MM_FREE(md_buf_);
		md_buf_ = other.md_buf_;
		md_max_len_ = other.md_max_len_;
		other.md_buf_ = nullptr;
		other.md_max_len_ = 0;
	}
	return *this;
}

void Minimap2Aligner::attach_shared_index(std::shared_ptr<SharedMinimap2Index> shared_idx) {
	// Clear owned index (mutually exclusive)
	index_.reset();
	subject_names_.clear();
	shared_index_ = std::move(shared_idx);
}

void Minimap2Aligner::detach_shared_index() {
	shared_index_.reset();
}

mm_idx_t *Minimap2Aligner::BuildRawIndex(const std::vector<AlignmentSubject> &subjects, const mm_idxopt_t &iopt,
                                         std::vector<std::string> &out_names) {
	if (subjects.empty()) {
		throw std::runtime_error("Cannot build index from empty subject list");
	}

	std::vector<const char *> seqs;
	std::vector<const char *> names;

	seqs.reserve(subjects.size());
	names.reserve(subjects.size());
	out_names.clear();
	out_names.reserve(subjects.size());

	for (const auto &subject : subjects) {
		if (subject.sequence.empty()) {
			throw std::runtime_error("Cannot build index: sequence '" + subject.read_id + "' is empty");
		}
		seqs.push_back(subject.sequence.c_str());
		names.push_back(subject.read_id.c_str());
		out_names.push_back(subject.read_id);
	}

	mm_idx_t *idx = mm_idx_str(iopt.w, iopt.k, iopt.flag & 1, iopt.bucket_bits, static_cast<int>(subjects.size()),
	                           seqs.data(), names.data());

	if (!idx) {
		throw std::runtime_error("Failed to build minimap2 index");
	}

	return idx;
}

std::shared_ptr<SharedMinimap2Index> Minimap2Aligner::BuildSharedIndex(const std::vector<AlignmentSubject> &subjects,
                                                                       const Minimap2Config &config) {
	mm_idxopt_t iopt;
	mm_mapopt_t mopt;
	InitOptions(config, iopt, mopt);

	std::vector<std::string> subject_names;
	Minimap2IndexPtr idx(BuildRawIndex(subjects, iopt, subject_names));
	mm_mapopt_update(&mopt, idx.get());

	return std::make_shared<SharedMinimap2Index>(std::move(idx), mopt, std::move(subject_names));
}

const mm_idx_t *Minimap2Aligner::active_index() const {
	if (shared_index_) {
		return shared_index_->index();
	}
	return index_.get();
}

const mm_mapopt_t *Minimap2Aligner::active_mapopt() const {
	if (shared_index_) {
		return &shared_index_->mapopt();
	}
	return mopt_.get();
}

const std::vector<std::string> &Minimap2Aligner::active_subject_names() const {
	if (shared_index_) {
		return shared_index_->subject_names();
	}
	return subject_names_;
}

void Minimap2Aligner::build_index(const std::vector<AlignmentSubject> &subjects) {
	index_.reset(BuildRawIndex(subjects, *iopt_, subject_names_));
	mm_mapopt_update(mopt_.get(), index_.get());
}

void Minimap2Aligner::build_single_index(const AlignmentSubject &subject) {
	std::vector<AlignmentSubject> subjects = {subject};
	build_index(subjects);
}

Minimap2Aligner::MappedHits::~MappedHits() {
	for (int j = 0; j < n; j++) {
		MM_FREE(regs[j].p);
	}
	MM_FREE(regs);
}

// A read's name for an error message. any_mapped() may be given no name.
static std::string ReadName(const char *read_id) {
	return read_id ? read_id : "";
}

int Minimap2Aligner::QueryLength(size_t length, const char *read_id) {
	if (length > static_cast<size_t>(INT_MAX)) {
		throw std::runtime_error("read '" + ReadName(read_id) + "' is " + std::to_string(length) +
		                         " bases long; minimap2 maps a read of at most " + std::to_string(INT_MAX) + " bases");
	}
	return static_cast<int>(length);
}

void Minimap2Aligner::align(const SequenceRecordBatch &queries, SAMRecordBatch &output) {
	if (queries.empty()) {
		return;
	}

	require_index();

	// Heuristic: ~3 alignments per query (primary + secondaries)
	output.reserve(output.size() + queries.size() * 3);

	// Process each query
	for (size_t i = 0; i < queries.size(); i++) {
		// Check if this query is actually paired (has non-empty sequence2)
		// is_paired flag just means the column exists, not that all rows have data
		bool actually_paired = queries.is_paired && i < queries.sequences2.size() && !queries.sequences2[i].empty();

		if (actually_paired) {
			align_paired(queries.read_ids[i], queries.sequences1[i], queries.sequences2[i], output);
		} else {
			align_single(queries.read_ids[i], queries.sequences1[i], output);
		}
	}
}

void Minimap2Aligner::align_single(const std::string &read_id, const std::string &sequence, SAMRecordBatch &output) {
	const size_t rows_before = output.size();

	// Skip empty query sequences (minimap2 requires len > 0)
	if (sequence.empty()) {
		if (config_.include_unmapped) {
			append_unmapped(read_id, -1, false, false, -1, 0, output);
		}
		return; // No alignments for empty query
	}

	MappedHits hits;
	map_single(sequence, read_id.c_str(), hits);

	int secondary_count = 0;

	// Process alignments (minimap2 returns them sorted by score, best first)
	for (int j = 0; j < hits.n; j++) {
		mm_reg1_t *reg = &hits.regs[j];

		// Bounds check for reference ID before using it
		if (!known_reference(reg->rid)) {
			continue; // Skip alignments with invalid reference ID
		}

		// Check if this is primary or secondary
		bool is_primary = (reg->parent == reg->id);
		bool is_secondary = !is_primary;

		// Limit secondary alignments
		if (is_secondary) {
			if (secondary_count >= config_.max_secondary) {
				continue;
			}
			secondary_count++;
		}

		// Convert to SAM record
		reg_to_sam(reg, read_id, sequence, output,
		           -1,    // segment_idx: -1 for single-end
		           false, // mate_mapped
		           false, // mate_rev
		           -1,    // mate_rid
		           0,     // mate_pos
		           0      // tlen
		);
	}

	// Comparing against the row count taken on entry catches every way a query can end up with no
	// row -- no seed chain, the min_chain_coverage prefilter, or every reg rejected by the rid
	// bounds check above -- rather than just testing hits.n == 0 and missing the other two.
	if (config_.include_unmapped && output.size() == rows_before) {
		append_unmapped(read_id, -1, false, false, -1, 0, output);
	}
}

void Minimap2Aligner::align_paired(const std::string &read_id, const std::string &sequence1,
                                   const std::string &sequence2, SAMRecordBatch &output) {
	MappedHits hits[2];
	map_pair(sequence1, sequence2, read_id.c_str(), hits);

	// Find each segment's primary record, the one written without 0x100 or 0x800. Pairing can make
	// a hit other than the first listed the primary (mm_pair, pe.c), so it is found by sam_pri, as
	// minimap2 finds it (get_sam_pri, format.c).
	mm_reg1_t *primary[2] = {nullptr, nullptr};
	for (int seg = 0; seg < 2; seg++) {
		for (int j = 0; j < hits[seg].n; j++) {
			mm_reg1_t *reg = &hits[seg].regs[j];
			// Bounds check for reference ID
			if (!known_reference(reg->rid)) {
				continue;
			}
			if (reg->sam_pri) {
				primary[seg] = reg;
				break;
			}
		}
	}

	// Determine mate information
	bool mate_mapped[2] = {primary[1] != nullptr, primary[0] != nullptr};
	bool mate_rev[2] = {primary[1] ? (primary[1]->rev != 0) : false, primary[0] ? (primary[0]->rev != 0) : false};
	int32_t mate_rid[2] = {primary[1] ? primary[1]->rid : -1, primary[0] ? primary[0]->rid : -1};
	int32_t mate_pos[2] = {primary[1] ? (primary[1]->rs + 1) : 0, // 1-based
	                       primary[0] ? (primary[0]->rs + 1) : 0};

	// Process alignments for each segment
	for (int seg = 0; seg < 2; seg++) {
		const std::string &query_seq = (seg == 0) ? sequence1 : sequence2;
		const size_t seg_rows_before = output.size();
		int secondary_count = 0;

		for (int j = 0; j < hits[seg].n; j++) {
			mm_reg1_t *reg = &hits[seg].regs[j];

			// Bounds check for reference ID
			if (!known_reference(reg->rid)) {
				continue;
			}

			bool is_primary = (reg->parent == reg->id);
			bool is_secondary = !is_primary;

			if (is_secondary) {
				if (secondary_count >= config_.max_secondary) {
					continue;
				}
				secondary_count++;
			}

			// TLEN per record, as minimap2 writes it (mm_write_sam3, format.c): from this record's 5'
			// end to the 5' end of its mate's primary record, counting both ends, and 0 when the two
			// lie on different references
			const mm_reg1_t *mate = primary[1 - seg];
			int32_t tlen = 0;
			if (mate && mate->rid == reg->rid) {
				const int32_t this_pos5 = reg->rev ? reg->re - 1 : reg->rs;
				const int32_t mate_pos5 = mate->rev ? mate->re - 1 : mate->rs;
				tlen = mate_pos5 - this_pos5;
				if (tlen > 0) {
					tlen++;
				} else if (tlen < 0) {
					tlen--;
				}
			}

			reg_to_sam(reg, read_id, query_seq, output, seg, mate_mapped[seg], mate_rev[seg], mate_rid[seg],
			           mate_pos[seg], tlen);
		}

		// Per segment, not per query: R1 can align while R2 does not, and SAM represents that as
		// two rows. mate_mapped[seg] is already computed from the other segment's primary, so the
		// synthetic row's mate-unmapped bit stays truthful.
		if (config_.include_unmapped && output.size() == seg_rows_before) {
			append_unmapped(read_id, seg, mate_mapped[seg], mate_rev[seg], mate_rid[seg], mate_pos[seg], output);
		}
	}
}

bool Minimap2Aligner::any_mapped(std::string_view sequence1, std::string_view sequence2, const char *qname) {
	require_index();
	// align() emits a row for each region whose reference it knows; that is the whole test.
	const auto any_known = [this](const MappedHits &hits) {
		for (int j = 0; j < hits.n; j++) {
			if (known_reference(hits.regs[j].rid)) {
				return true;
			}
		}
		return false;
	};

	// Routed as align() routes: an empty sequence2 is a single-end read.
	if (sequence2.empty()) {
		if (sequence1.empty()) {
			return false; // align_single never calls minimap2 on an empty query
		}
		MappedHits hits;
		map_single(sequence1, qname, hits);
		return any_known(hits);
	}

	MappedHits hits[2];
	map_pair(sequence1, sequence2, qname, hits);
	return any_known(hits[0]) || any_known(hits[1]);
}

void Minimap2Aligner::map_single(std::string_view sequence, const char *qname, MappedHits &hits) {
	const int qlen = QueryLength(sequence.length(), qname);
	hits.regs = mm_map(active_index(), qlen, sequence.data(), &hits.n, tbuf_.get(), active_mapopt(), qname);
}

bool Minimap2Aligner::known_reference(int32_t rid) const {
	return rid >= 0 && static_cast<size_t>(rid) < active_subject_names().size();
}

void Minimap2Aligner::require_index() const {
	if (!active_index()) {
		throw std::runtime_error("No index built. Call build_index() or attach_shared_index() first.");
	}
}

void Minimap2Aligner::map_pair(std::string_view sequence1, std::string_view sequence2, const char *qname,
                               MappedHits hits[2]) {
	// align() and any_mapped() map a row with an empty sequence2 single-end, so a pair always has
	// mate 2 here. Without mate 1 the row is not a pair that was sequenced, so it is refused rather
	// than mapped. Mapped, a segment of length 0 fails minimap2's arena-leak assert in
	// mm_map_frag_core and ends the process.
	if (sequence1.empty()) {
		throw std::runtime_error("read '" + ReadName(qname) +
		                         "': sequence1 is empty but sequence2 is not; a read pair needs both mates");
	}
	mm_mapopt_t mopt = *active_mapopt();
	mopt.flag |= MM_F_FRAG_MODE;

	// minimap2 wants both segments of a pair on one strand: it pairs their hits by strand
	// (mm_pair, pe.c), and unless the preset sets MM_F_WEAK_PAIRING (splice:sr), which
	// maps each alone first (mm_map_frag, map.c), it also chains the seeds of both as one
	// fragment. pe_ori names the segments read from the other
	// strand (the second, for the presets that pair forward-reverse: sr, short and
	// splice:sr); minimap2 reverse-complements those before mapping, and flips their hits
	// back after (worker_for, map.c).
	const bool flip[2] = {((mopt.pe_ori >> 1) & 1) != 0, (mopt.pe_ori & 1) != 0};
	// minimap2 adds the mates' lengths into an int (mm_map_frag_core, map.c), so the pair
	// together has to fit as well as each mate.
	const size_t pair_length = sequence1.length() + sequence2.length();
	if (pair_length > static_cast<size_t>(INT_MAX)) {
		throw std::runtime_error("read '" + ReadName(qname) + "': its two mates are " + std::to_string(pair_length) +
		                         " bases long together; minimap2 maps a pair of at most " + std::to_string(INT_MAX) +
		                         " bases");
	}
	const std::string_view given[2] = {sequence1, sequence2};
	int qlens[2];
	const char *seqs[2];
	for (int seg = 0; seg < 2; seg++) {
		const std::string_view seq = given[seg];
		qlens[seg] = QueryLength(seq.length(), qname);
		seqs[seg] = seq.data();
		if (flip[seg]) {
			// Complemented with minimap2's own table (bseq.h), as minimap2 complements
			// it. Every byte is indexed unsigned, so a byte above 0x7F reads inside the
			// table; mm_revcomp_bseq indexes some bytes signed.
			auto &flipped = flipped_[seg];
			flipped.resize(seq.length());
			for (size_t i = 0; i < seq.length(); i++) {
				flipped[seq.length() - 1 - i] = static_cast<char>(seq_comp_table[static_cast<uint8_t>(seq[i])]);
			}
			seqs[seg] = flipped.c_str();
		}
	}

	int n_regs[2] = {0, 0};
	mm_reg1_t *regs[2] = {nullptr, nullptr};
	mm_map_frag(active_index(), 2, qlens, seqs, n_regs, regs, tbuf_.get(), &mopt, qname);
	for (int seg = 0; seg < 2; seg++) {
		hits[seg].regs = regs[seg];
		hits[seg].n = n_regs[seg];
	}

	for (int seg = 0; seg < 2; seg++) {
		if (!flip[seg]) {
			continue;
		}
		for (int j = 0; j < hits[seg].n; j++) {
			mm_reg1_t *reg = &hits[seg].regs[j];
			const int32_t qs = reg->qs;
			reg->qs = qlens[seg] - reg->qe;
			reg->qe = qlens[seg] - qs;
			reg->rev = !reg->rev;
			// As worker_for does; nothing in miint reads trans_strand.
			if (reg->p) {
				if (reg->p->trans_strand == 1) {
					reg->p->trans_strand = 2;
				} else if (reg->p->trans_strand == 2) {
					reg->p->trans_strand = 1;
				}
			}
		}
	}
}

void Minimap2Aligner::append_unmapped(const std::string &read_id, int segment_idx, bool mate_mapped, bool mate_rev,
                                      int32_t mate_rid, int32_t mate_pos, SAMRecordBatch &batch) {
	const bool is_paired = (segment_idx >= 0);

	uint16_t flags = 0x4; // Unmapped -- OutputSAMRecordBatch keys the NULL columns on this bit
	if (is_paired) {
		flags |= 0x1;                              // Paired
		flags |= (segment_idx == 0) ? 0x40 : 0x80; // First / second in pair
		if (!mate_mapped) {
			flags |= 0x8; // Mate unmapped
		} else if (mate_rev) {
			// 0x20 is only meaningful when the mate actually mapped; reg_to_sam sets it the same way
			flags |= 0x20; // Mate reverse strand
		}
	}

	// Field order and count must match reg_to_sam exactly: SAMRecordBatch is a set of parallel
	// vectors, so a missed push_back desynchronizes every later row rather than failing loudly.
	// The placeholder values here are mostly not user-visible -- OutputSAMRecordBatch replaces
	// reference/position/stop_position/mapq/cigar with SQL NULL for unmapped rows -- but they keep
	// the vectors aligned and keep the batch valid if it is ever written out as SAM, where '*'
	// and 0 are the correct sentinels.
	batch.read_ids.push_back(read_id);
	batch.flags.push_back(flags);
	batch.references.push_back("*");
	batch.positions.push_back(0);
	batch.stop_positions.push_back(0);
	batch.mapqs.push_back(0);
	batch.cigars.push_back("*");

	// A paired record whose mate IS mapped must carry the mate's RNEXT/PNEXT. Leaving '*'/0 there
	// makes the record invalid -- Picard's ValidateSamFile rejects it ("MRNM should be set for
	// paired reads") -- and destroys pair reconstruction after a coordinate sort, which relies on
	// the unmapped mate sitting at its partner's coordinates.
	if (is_paired && mate_mapped && mate_rid >= 0) {
		batch.mate_references.push_back(get_reference_name(mate_rid));
		batch.mate_positions.push_back(mate_pos);
	} else {
		batch.mate_references.push_back("*");
		batch.mate_positions.push_back(0);
	}

	// TLEN is 0 by definition when either end is unplaced (SAM spec), which is always the case here.
	batch.template_lengths.push_back(0);

	// -1 is this batch's "tag absent" sentinel; SetAlignResultInt64Nullable turns it into NULL.
	batch.tag_as_values.push_back(-1);
	batch.tag_xs_values.push_back(-1);
	batch.tag_ys_values.push_back(-1);
	batch.tag_xn_values.push_back(-1);
	batch.tag_xm_values.push_back(-1);
	batch.tag_xo_values.push_back(-1);
	batch.tag_xg_values.push_back(-1);
	batch.tag_nm_values.push_back(-1);

	// Likewise "" is the sentinel the nullable string setter reads as NULL.
	batch.tag_yt_values.push_back(is_paired ? "UP" : "UU");
	batch.tag_md_values.push_back("");
	batch.tag_sa_values.push_back("");
}

void Minimap2Aligner::reg_to_sam(const mm_reg1_t *reg, const std::string &read_id, const std::string &query_seq,
                                 SAMRecordBatch &batch, int segment_idx, bool mate_mapped, bool mate_rev,
                                 int32_t mate_rid, int32_t mate_pos, int32_t tlen) {
	bool is_paired = (segment_idx >= 0);
	bool is_unmapped = (reg->rid < 0);

	// NOTE: both callers `continue` on rid < 0, so is_unmapped is currently always false and the
	// branches keyed on it below are unreachable. Left in place per Rule 3, but be aware it is
	// load-bearing for something else now: OutputSAMRecordBatch nulls reference/position/cigar for
	// any row with FLAG 0x4, on the premise that only include_unmapped's synthetic rows carry that
	// bit. Relaxing either caller's rid check would extend those NULLs to ordinary output.

	uint16_t flags = calculate_flags(reg, is_paired, segment_idx, mate_mapped, mate_rev, is_unmapped);
	batch.read_ids.push_back(read_id);
	batch.flags.push_back(flags);

	// Compute CIGAR string and alignment stats in a single pass
	AlignmentStats stats;
	if (is_unmapped) {
		batch.references.push_back("*");
		batch.positions.push_back(0);
		batch.stop_positions.push_back(0);
		batch.mapqs.push_back(0);
		batch.cigars.push_back("*");
	} else {
		batch.references.push_back(get_reference_name(reg->rid));
		batch.positions.push_back(reg->rs + 1); // Convert to 1-based
		batch.stop_positions.push_back(calculate_stop_position(reg->rs + 1, reg));
		batch.mapqs.push_back(static_cast<uint8_t>(reg->mapq));
		batch.cigars.push_back(cigar_string(reg, static_cast<int32_t>(query_seq.length()), flags, &stats));
	}

	// Mate reference
	if (is_paired && mate_mapped && mate_rid >= 0) {
		const std::string &mate_ref = get_reference_name(mate_rid);
		if (!is_unmapped && mate_ref == batch.references.back()) {
			batch.mate_references.push_back("=");
		} else {
			batch.mate_references.push_back(mate_ref);
		}
		batch.mate_positions.push_back(mate_pos);
	} else if (is_paired && !is_unmapped) {
		// The mate did not map: minimap2 places it at this record's position, and points this
		// record there
		batch.mate_references.push_back("=");
		batch.mate_positions.push_back(reg->rs + 1);
	} else {
		batch.mate_references.push_back("*");
		batch.mate_positions.push_back(0);
	}

	batch.template_lengths.push_back(tlen);

	// Tags
	batch.tag_as_values.push_back(is_unmapped ? -1 : (reg->p ? reg->p->dp_score : -1));
	batch.tag_xs_values.push_back(reg->subsc > 0 ? reg->subsc : -1);
	batch.tag_ys_values.push_back(-1);                                   // Not available from minimap2
	batch.tag_xn_values.push_back(-1);                                   // Not available from minimap2
	batch.tag_xm_values.push_back(is_unmapped ? -1 : stats.mismatches);  // XM: mismatches
	batch.tag_xo_values.push_back(is_unmapped ? -1 : stats.gap_opens);   // XO: gap opens
	batch.tag_xg_values.push_back(is_unmapped ? -1 : stats.gap_extends); // XG: gap extensions

	// NM: minimap2's own formula from the hit's lengths, rather than a walk of the CIGAR
	int64_t nm = reg->blen - reg->mlen + (reg->p ? reg->p->n_ambi : 0);
	batch.tag_nm_values.push_back(is_unmapped ? -1 : nm);

	// YT tag (pair type)
	std::string yt;
	if (!is_paired) {
		yt = "UU"; // Unpaired
	} else if (mate_mapped && !is_unmapped && reg->proper_frag) {
		yt = "CP"; // Concordant pair
	} else if (mate_mapped && !is_unmapped) {
		yt = "DP"; // Discordant pair
	} else {
		yt = "UP"; // Unpaired (one unmapped)
	}
	batch.tag_yt_values.push_back(yt);

	// MD tag: minimap2's temporary buffers come from the thread buffer's arena, and md_buf_ is kept
	// across calls (grown when a longer tag needs it) rather than allocated and freed per call
	std::string md_tag;
	if (reg->p && !is_unmapped) {
		int md_len =
		    mm_gen_MD(mm_tbuf_get_km(tbuf_.get()), &md_buf_, &md_max_len_, active_index(), reg, query_seq.c_str());
		if (md_len > 0 && md_buf_) {
			md_tag = std::string(md_buf_, md_len);
		}
		// Do NOT free md_buf_ here — reused across calls, freed in destructor
	}
	batch.tag_md_values.push_back(md_tag);

	// SA tag (supplementary alignments) - not implemented yet
	batch.tag_sa_values.push_back("");
}

std::string Minimap2Aligner::cigar_string(const mm_reg1_t *reg, int32_t query_len, uint16_t sam_flags,
                                          AlignmentStats *stats_out) const {
	if (!reg->p || reg->p->n_cigar == 0) {
		return "*";
	}

	// Bounds validation: qs/qe must be within [0, query_len]
	if (reg->qs < 0 || reg->qe < 0 || reg->qs > query_len || reg->qe > query_len || reg->qs > reg->qe) {
		return "*";
	}

	// Compute clip lengths from query start/end, accounting for strand
	// (matches minimap2 format.c:490-491)
	int clip_front = reg->rev ? (query_len - reg->qe) : reg->qs;
	int clip_back = reg->rev ? reg->qs : (query_len - reg->qe);

	// Supplementary (0x800) → hard clip; primary/secondary → soft clip.
	char clip_char = (sam_flags & 0x800) ? 'H' : 'S';

	// Pre-size: each CIGAR op is at most 10 digits + 1 char, plus 2 clips
	std::string result;
	result.reserve((reg->p->n_cigar + 2) * 11);

	auto append_int = [&result](uint32_t val) {
		char buf[10];
		int len = 0;
		do {
			buf[len++] = '0' + (val % 10);
			val /= 10;
		} while (val);
		for (int i = len - 1; i >= 0; --i) {
			result.push_back(buf[i]);
		}
	};

	if (clip_front > 0) {
		append_int(clip_front);
		result.push_back(clip_char);
	}

	for (uint32_t i = 0; i < reg->p->n_cigar; i++) {
		uint32_t op = reg->p->cigar[i] & 0xf;
		uint32_t len = reg->p->cigar[i] >> 4;
		append_int(len);
		result.push_back(MM_CIGAR_STR[op]);
		if (stats_out) {
			switch (op) {
			case MM_CIGAR_X_MISMATCH:
				stats_out->mismatches += len;
				break;
			case MM_CIGAR_INS:
			case MM_CIGAR_DEL:
				stats_out->gap_opens += 1;
				stats_out->gap_extends += (len > 1) ? (len - 1) : 0;
				break;
			default:
				break;
			}
		}
	}

	if (clip_back > 0) {
		append_int(clip_back);
		result.push_back(clip_char);
	}

	return result;
}

int64_t Minimap2Aligner::calculate_stop_position(int64_t start_pos, const mm_reg1_t *reg) const {
	// minimap2 uses 0-based half-open coordinates: [rs, re)
	// stop_position uses 1-based half-open coordinates: position + ref_length
	// Convert: 0-based exclusive end → 1-based exclusive end = re + 1
	// Example: rs=0, re=50 → position=1, stop_position=51, length=50
	return reg->re + 1;
}

uint16_t Minimap2Aligner::calculate_flags(const mm_reg1_t *reg, bool is_paired, int segment_idx, bool mate_mapped,
                                          bool mate_rev, bool is_unmapped) const {
	uint16_t flags = 0;

	if (is_paired) {
		flags |= 0x1; // Paired

		if (segment_idx == 0) {
			flags |= 0x40; // First in pair
		} else {
			flags |= 0x80; // Second in pair
		}

		if (reg->proper_frag && mate_mapped && !is_unmapped) {
			flags |= 0x2; // Proper pair
		}

		if (!mate_mapped) {
			flags |= 0x8; // Mate unmapped
		}

		if (mate_rev) {
			flags |= 0x20; // Mate reverse strand
		}
	}

	if (is_unmapped) {
		flags |= 0x4; // Unmapped
	} else {
		if (reg->rev) {
			flags |= 0x10; // Reverse strand
		}
	}

	// Secondary/supplementary detection (matches minimap2 format.c:546-547)
	if (reg->parent != reg->id) {
		flags |= 0x100; // Secondary alignment
	} else if (!reg->sam_pri) {
		flags |= 0x800; // Supplementary alignment
	}

	return flags;
}

const std::string &Minimap2Aligner::get_reference_name(int32_t rid) const {
	auto &names = active_subject_names();
	if (rid < 0 || static_cast<size_t>(rid) >= names.size()) {
		static const std::string unknown = "*";
		return unknown;
	}
	return names[rid];
}

void Minimap2Aligner::load_index(const std::string &index_path) {
	mm_idx_t *idx = nullptr;
	LoadIndexFromFile(index_path, *iopt_, idx, subject_names_);

	// Store index and update mapping options
	index_.reset(idx);
	mm_mapopt_update(mopt_.get(), index_.get());

	// Clear shared index (owned and shared are mutually exclusive)
	shared_index_.reset();
}

void Minimap2Aligner::save_index(const std::string &output_path) const {
	// Validate index exists
	if (!index_) {
		throw std::runtime_error("No index to save. Build or load an index first.");
	}

	// Open output file
	FILE *fp = fopen(output_path.c_str(), "wb");
	if (!fp) {
		throw std::runtime_error("Cannot create index file: " + output_path);
	}

	// Write index using minimap2 API
	mm_idx_dump(fp, index_.get());

	// Check for write errors after dump
	if (ferror(fp)) {
		fclose(fp);
		throw std::runtime_error("Write error while saving index to: " + output_path);
	}

	// Close and check for errors (fclose flushes, so check return value)
	if (fclose(fp) != 0) {
		throw std::runtime_error("Error closing index file: " + output_path);
	}
}

bool Minimap2Aligner::is_index_file(const std::string &path) {
	// Use minimap2's built-in check function
	// Returns file size if valid index, 0 if not
	int64_t file_size = mm_idx_is_idx(path.c_str());
	return file_size > 0;
}

} // namespace miint
