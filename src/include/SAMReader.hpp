#pragma once
#include <cstdint>
#include <vector>
#include <string>
#include <memory>
#include <unordered_map>
#include "SAMRecord.hpp"
#include "hfile_ptr.hpp"
#include <htslib-1.22.1/htslib/sam.h>
#include <htslib-1.22.1/htslib/hts_log.h>
#include <htslib-1.22.1/htslib/hfile.h>

namespace miint {
struct SAMFileDeleter {
	void operator()(samFile *fp) const {
		if (fp) {
			sam_close(fp);
		}
	}
};

struct SAMHeaderDeleter {
	void operator()(sam_hdr_t *hdr) const {
		if (hdr) {
			sam_hdr_destroy(hdr);
		}
	}
};

struct BAMRecordDeleter {
	void operator()(bam1_t *aln) const {
		if (aln) {
			bam_destroy1(aln);
		}
	}
};

// Type aliases for smart pointers
using SAMFilePtr = std::unique_ptr<samFile, SAMFileDeleter>;
using SAMHeaderPtr = std::unique_ptr<sam_hdr_t, SAMHeaderDeleter>;
using BAMRecordPtr = std::unique_ptr<bam1_t, BAMRecordDeleter>;

// SAMReader: reads SAM/BAM/CRAM files using htslib
// Thread safety: Multiple SAMReader instances can safely read different files concurrently.
// A single SAMReader instance is NOT thread-safe for concurrent calls on the same instance.
class SAMReader {
public:
	// Constructor for SAM files with headers
	// require_references: if true (default), throws when header has no @SQ lines (n_targets == 0)
	//                     if false, accepts headers without @SQ lines (e.g., uBAM files)
	explicit SAMReader(const std::string &filename, bool include_seq_qual = false, bool require_references = true);

	// Constructor for headerless SAM files
	// Creates a synthetic header from the provided reference map
	// Note: Cannot validate that all references in the data are in the reference map due to htslib limitations
	explicit SAMReader(const std::string &filename, const std::unordered_map<std::string, uint64_t> &references,
	                   bool include_seq_qual = false);

	// Constructor for reading SAM/BAM via a pre-opened hFILE (e.g., DuckDB FileHandle for remote files).
	// Takes ownership of the hFILE, from an owner, so that it is closed however construction ends.
	// require_references: if true (default), throws when header has no @SQ lines
	explicit SAMReader(HFilePtr hf, const std::string &name, bool include_seq_qual = false,
	                   bool require_references = true);

	// Constructor for reading headerless SAM via a pre-opened hFILE.
	// Creates a synthetic header from the provided reference map.
	explicit SAMReader(HFilePtr hf, const std::string &name,
	                   const std::unordered_map<std::string, uint64_t> &references, bool include_seq_qual = false);

#ifndef _WIN32
	// Constructor for reading SAM from a file descriptor (e.g., pipe from subprocess)
	// Takes ownership of the file descriptor - it will be closed when the reader is destroyed
	// The SAM stream must include a header (POSIX only).
	explicit SAMReader(int fd, const std::string &name, bool include_seq_qual = false);
#endif

	// Read up to n records into a batch of at most max_bytes, unless it holds one record; n and max_bytes are positive.
	// A record counts the variable-length part of its BAM record as htslib holds it, without its bases and qualities:
	// its name with its terminating NUL, padded to a multiple of 4 bytes, 4 bytes a CIGAR operation, and every tag in
	// BAM's binary encoding. With include_seq_qual it also counts a byte a base for its bases, and one for its
	// qualities when it has them (none for a QUAL of '*'). The record that would take the batch past max_bytes is held
	// back, as hold_back() does. The default max_bytes reads by rows alone.
	SAMRecordBatch read(const int n, const uint64_t max_bytes = UINT64_MAX);

	// Read the next raw record into the reader's internal buffer. Returns a pointer to it
	// (valid only until the next read_raw()/read() call) or nullptr at end of file. For
	// consumers that decode fields directly into their own output instead of via the
	// SAMRecordBatch SOA. Reuses the record buffer, which htslib grows for a longer record.
	// Shares the same fp/aln as read(); a held-back record is returned first.
	const bam1_t *read_raw();

	// Hold back the record the last read_raw() returned, for a caller that stops before it: the next read_raw() or
	// read() returns it first. Valid only while that record is the last one read.
	void hold_back() {
		held = true;
	}

	// Enable multi-threaded BGZF block decompression for this reader (n worker threads).
	// Must be called before the first read(). No-op if n <= 1 or on uncompressed input.
	// HTSlib decodes blocks in order, so results are identical to the single-threaded
	// path -- just faster on BGZF-compressed (BAM / bgzipped SAM) input.
	void set_threads(int n);

	// Number of reference sequences in the header (@SQ lines).
	// Returns 0 if no references (headerless/uBAM without synthetic header).
	int n_targets() const {
		return hdr ? hdr->n_targets : 0;
	}

	// Detect format (true if BAM, false if SAM/other).
	bool is_bam() const {
		if (!fp) {
			return false;
		}
		const htsFormat *fmt = hts_get_format(fp.get());
		return (fmt && fmt->format == bam);
	}

private:
	SAMFilePtr fp;
	SAMHeaderPtr hdr;
	BAMRecordPtr aln;
	bool include_seq_qual;
	// aln holds a held-back record (hold_back()), which the next read() or read_raw() returns first.
	bool held = false;
};
}; // namespace miint
