<!-- manual:kind copy -->
<!-- manual:names sam bam -->
###  SAM and BAM

<!-- manual:summary -->
Write query results to SAM or BAM format files. Requires all mandatory SAM columns from `read_alignments` output.

**Required columns:**

| Column | Type | Description |
| --- | --- | --- |
| `read_id` | VARCHAR, BIGINT, or UUID | Query template name |
| `flags` | USMALLINT | Bitwise flags |
| `reference` | VARCHAR, BIGINT, or UUID | Reference sequence name |
| `position` | BIGINT | 1-based leftmost mapping position |
| `mapq` | UTINYINT | Mapping quality |
| `cigar` | VARCHAR | CIGAR string |
| `mate_reference` | VARCHAR, BIGINT, or UUID | Reference name of mate/next read |
| `mate_position` | BIGINT | Position of mate/next read |
| `template_length` | BIGINT | Observed template length |

**Identifier-column types (`read_id`, `reference`, `mate_reference`):**

- Each column is independently `VARCHAR`, `BIGINT`, or `UUID`. The three need not match. Other numeric types are rejected at bind time with the message `Column '<name>' must be VARCHAR, BIGINT, or UUID`.
- `BIGINT` values are stringified to decimal on write; `UUID` values are stringified to their canonical 36-char lowercase form. The on-disk SAM/BAM record always carries text.
- A NULL in any of these three columns is written as the SAM `*` sentinel, whatever the column's type. So a single-end record can carry `NULL` (or `'*'`) for `mate_reference` interchangeably.
- Round-trip through `read_alignments` / `read_sam` returns these columns as `VARCHAR` regardless of how they were written; the `BIGINT`/`UUID` type is not preserved on disk.
- HTSlib normalises `RNEXT` to `=` when it equals `RNAME` at the reference-tid level. This applies to all id types — a `BIGINT`/`UUID` mate_reference that matches `reference` still appears as `=` when the file is read back.

**NULL handling in the required columns:** a NULL is rejected in `flags`, `mate_position` and `template_length` (`NULL value in <name> column (read_id '<id>')`), because it has no SAM spelling and no defensible default. `read_id`, `reference` and `mate_reference` accept NULL and write the `*` sentinel, as above. `position`, `mapq` and `cigar` depend on the unmapped flag — see below. (`stop_position` is not consulted by the writer at all.) An error about a record's data names its `read_id` (`read_id 'r1'`), or `read_id NULL` for a NULL one, which is written as `*`.

**`cigar`, `position`, `mapq`:** whether a record may omit these depends on its unmapped flag (`0x4`):

- **Unmapped** (`0x4` set): none of them is expected. `cigar` may be `'*'`, `''` or NULL and is written as `*`; `position` and `mapq` may be NULL and are written as 0. Nothing can be lost, since there is no alignment to describe. This is what lets `align_minimap2(…, include_unmapped := true)` output — which carries NULL in exactly these columns — be written directly.
- **Mapped** (`0x4` clear): a CIGAR is required, and `position`/`mapq` must be present. A missing CIGAR (`'*'` or `''`) is rejected with `Mapped record read_id '<id>' has no CIGAR (flags=<n>)`, and a NULL one with `NULL value in cigar column (read_id '<id>')`.

The mapped case is refused rather than written because htslib cannot represent it: samtools reads such a record back and silently rewrites it as unmapped (`[W::sam_parse1] mapped query must have a CIGAR; treated as unmapped`, `FLAG` 0 → 4). A CIGAR dropped by a bad join would otherwise become a mapped record with no alignment, and the COPY would report success. If you genuinely mean "did not align", set the `0x4` flag.

`read_alignments` / `read_sam` return `''` for a record whose on-disk CIGAR is `*`, so both spellings occur naturally and `COPY (SELECT * FROM read_alignments(...))` round-trips unmapped reads unchanged. One consequence worth knowing: a **mapped** record with no CIGAR — which older BAM files can contain, since `bam_read1` accepts `n_cigar == 0` without the rewrite `sam_parse1` applies — was previously copied through and is now rejected. Set `0x4` on such records, or filter them.

BAM stores POS, PNEXT and TLEN in 32 bits, so a record past that range (or with a CIGAR of more than 65,535 operations spanning 2^28 bases or more) cannot be written as BAM and is refused with an error naming the column, its value and the read, such as `Column 'position' is 2147483649 for read_id 'r5', past 2147483648, the largest a BAM record holds (SAM text holds it)`; SAM text writes it. A `read_id` that is empty (htslib would write it as `*`) or longer than 254 bytes is refused in SAM and BAM alike, as for [UBAM](#ubam). A `SEQUENCE_DATA` read whose qualities do not match its bases is refused as FORMAT FASTQ words it, with the table named.

A data error fails the COPY. The writer raises it before it writes any of the batch the record is in, but earlier batches may be written by then; DuckDB then removes the file the COPY created (each of them, with `PARTITION_BY` or `PER_THREAD_OUTPUT`), and a file that was already there keeps its old contents. A failed write, as on a full disk, does the same, with an error naming the format and the file, such as `COPY FORMAT BAM: cannot write 'out.bam': sam_close failed: File too large` (the end of a file is written when it is closed). Over an existing file, DuckDB writes to a temporary file beside it, `tmp_out.bam`, and the error names that.

**Optional columns:**

- `tag_as`, `tag_xs`, `tag_ys`, `tag_xn`, `tag_xm`, `tag_xo`, `tag_xg`, `tag_nm` (BIGINT): Optional integer tags
- `tag_yt`, `tag_md`, `tag_sa` (VARCHAR): Optional string tags

A tag column of another type is refused before anything is written (`Column 'tag_as' must be BIGINT`). A NULL writes no tag. An integer tag is a 32-bit signed value in SAM and BAM alike, so a value outside that range is an error naming the read (`Column 'tag_as' is 2147483648 for read_id 'r1', outside the 32-bit signed range of a SAM integer tag`), not a value cut to 32 bits.

SAM and BAM are written to local files only; a remote target (`s3://...`) is refused.

**Parameters:**

- `INCLUDE_HEADER` (default: true): Include header with reference sequences
    - **Note:** BAM format requires `INCLUDE_HEADER=true` (headers are mandatory in BAM files)
- `REFERENCE_LENGTHS` (VARCHAR, required if INCLUDE_HEADER=true): Table or view name containing reference sequences. Must have at least 2 columns: first column = reference name (VARCHAR, BIGINT or UUID, as `reference` takes, matched as its text (BIGINT in decimal, UUID in the lowercase hyphenated form)), second column = reference length (INTEGER/BIGINT). Column names don't matter. Views are fully supported and can include computed columns. Duplicate reference names are collapsed, keeping the first occurrence.

**`@SQ` order, and how to write a coordinate-sorted BAM:**

`@SQ` lines are emitted **sorted by reference name**, in the name column's own order (numeric for BIGINT names), regardless of the order of rows in `REFERENCE_LENGTHS`. This matters because a reference's index in the `@SQ` list *is* its TID, and a BAM is coordinate-sorted by **TID**, not by reference name — so the header order determines what "sorted" means.

Because the order is name-sorted, sorting your records the obvious way produces a genuinely coordinate-sorted file, as long as the name column and `reference` have the same type (a VARCHAR `reference` sorts `'10'` before `'2'`, a BIGINT name column puts 2 first) and VARCHAR names are compared with the default binary collation:

<!-- manual:example -->
```sql
COPY (SELECT * FROM aln ORDER BY reference, position)
TO 'sorted.bam' (FORMAT BAM, REFERENCE_LENGTHS 'refs');
-- samtools index sorted.bam   -> succeeds
```

The `ORDER BY` is what sorts the file: without it the records come out in no fixed order, and `PRESERVE_ORDER false` drops it (see "Threads, order and memory" below).

Two consequences worth knowing:

- The order does **not** depend on how `REFERENCE_LENGTHS` was built (ASC, DESC or shuffled all give the same header), and it does not depend on `PRAGMA threads`. This is deliberate: DuckDB does not guarantee the row order of a parallel table scan, so the table's own row order could not be a reproducible contract.
- The header is readable back from SQL with `read_alignment_header('file.bam')`, which exposes `@SQ` as `(tid, reference, length)` — see [Reading](reading.md#read_alignment_headerpath). That is the only way to observe `tid`, and therefore the only way to check this ordering contract on a BAM.
- **Karyotype order is not expressible**: `'chr10'` sorts before `'chr2'`, so a human-genome BAM will be ordered `chr1, chr10, chr11, …, chr2` rather than `chr1, chr2, …, chr10`. The file is still internally consistent and indexable; it simply won't match a reference-order convention that isn't lexicographic. Sorting your records by `reference` keeps them aligned with whatever the header says.

With `INCLUDE_HEADER=false` no `@SQ` lines are written at all, so the ordering above does not apply; each record's RNAME is written verbatim from its `reference` value. A `REFERENCE_LENGTHS` given with it is still read and checked (an empty table, a NULL name or length, or a negative length fails the COPY), but changes nothing in the file. (This mode is SAM-only — BAM requires a header.)

> **`REFERENCE_LENGTHS` must be exhaustive when a header is written.** Supplying the table asserts it is the complete reference set, so a record whose `reference` (or `mate_reference`) is absent from it is rejected: `Column 'reference' is 'ctg000002' for read_id 'r2', which is not in the REFERENCE_LENGTHS table`. The header is serialized before the records are, so it cannot gain `@SQ` lines afterwards — a missing reference has no representation in the file being written, and earlier versions lost such records silently (SAM read the name back as `*`, BAM dropped the record). Derive the table from the same relation you are writing, e.g. `SELECT DISTINCT reference … FROM aln`. With `INCLUDE_HEADER=false` there are no `@SQ` lines to be exhaustive about, so any reference is accepted and written verbatim.

- `SEQUENCE_DATA` (VARCHAR, optional): Table or view name containing original read sequences from `read_fastx`. When provided, writes actual SEQ and QUAL fields into the output instead of `*`. See [Sequence Data](#sequence-data) below.
- `COMPRESSION` (default: auto): Enable gzip compression for SAM (auto-detected from `.gz` extension); values as for the other text formats, [above](#writing-files). BAM is always BGZF-compressed: it accepts `'gzip'` or `'gz'`, in any case, and refuses any other value, which it would ignore; `COMPRESSION_LEVEL 0` writes its BGZF blocks uncompressed.
- `COMPRESSION_LEVEL` (BAM, and gzip SAM): BGZF compression level 0-9 (default: 6). Higher = better compression, slower speed. Refused for uncompressed SAM, as for FASTQ, FASTA and NEWICK.
- `ROW_GROUP_SIZE`, `ROW_GROUP_SIZE_BYTES` (defaults: 64 and `'8MB'`): how DuckDB batches the records it hands the writer; see "Threads, order and memory" below.

A COPY reads `REFERENCE_LENGTHS` and `SEQUENCE_DATA` once, when it runs, so a COPY that writes several files gives every file the same `@SQ` lines and the same sequences.

**Threads, order and memory:**

- **No record order, by default.** Unless an `ORDER BY` sorts the rows written (as for [FASTQ](#fastq)), records are formatted (SAM) or built (BAM) on all of DuckDB's threads, and follow the header in an order that can change from run to run; a pair's records need not stay next to each other. A tool that needs a pair's records together, reading name-grouped input (`samtools fixmate`, for one), needs `ORDER BY read_id`.
- **A sorted file needs an `ORDER BY`.** `ORDER BY reference, position` writes a coordinate-sorted file ([above](#sam-and-bam)), on one thread (the sort still uses all threads). Alignments at the same position tie, so the file is the same whatever `threads` is set to only with columns that tell them apart, such as `ORDER BY reference, position, read_id, flags`.
- **`PRESERVE_ORDER true` keeps the order the rows come in**, without sorting: converting a coordinate-sorted BAM keeps it sorted only with this (or an `ORDER BY`). Records are written in the query's order, on one thread, and, as for [FASTQ](#fastq), the file is the same whatever `threads` is set to only when that order is fixed; work behind a sort, an aggregate or a join's build side still uses all threads.
- **`PRESERVE_ORDER false` drops an `ORDER BY`**, and a BAM meant to be sorted comes out unsorted. `SET preserve_insertion_order` makes no difference here either, as for [FASTQ](#fastq).
- BAM and gzip SAM compress their blocks on all threads whatever the order, which does not change the bytes.
- `PARTITION_BY` and `PER_THREAD_OUTPUT` always use all threads, and name their files `data_0.sam` (`data_0.sam.gz` with gzip) or `data_0.bam`.
- **Batches.** As for [FASTQ](#fastq): `ROW_GROUP_SIZE 64` and `ROW_GROUP_SIZE_BYTES '8MB'` are added unless the COPY sets them, and `FORMAT _miint_sam` and `FORMAT _miint_bam`, the writers behind `FORMAT SAM` and `FORMAT BAM`, add no defaults. `ROW_GROUP_SIZE_BYTES` measures the rows the query hands the writer, which do not hold the reads `SEQUENCE_DATA` adds, so a batch of long reads can make far more than 8 MB of records.
- **Memory.** The records of a batch, once built, sit outside DuckDB's `memory_limit` until written: up to 64 MiB a batch; the rest of a larger batch is built as it is written. The rows themselves are held by DuckDB and counted against it. `SEQUENCE_DATA` is held in memory whole ([below](#sequence-data)).

**SAM Format Examples:**
```sql
-- Create reference table (recommended for reuse, especially with large reference sets)
CREATE TABLE ref_table AS
  SELECT 'genome1' AS name, 248956422 AS length
  UNION ALL SELECT 'genome2', 242193529;

-- Basic SAM output with header
COPY (SELECT * FROM read_alignments('input.sam'))
TO 'output.sam' (FORMAT SAM, REFERENCE_LENGTHS 'ref_table');

-- Headerless SAM output (no reference lengths needed)
COPY (SELECT * FROM read_alignments('input.sam'))
TO 'output.sam' (FORMAT SAM, INCLUDE_HEADER false);

-- Compressed SAM output with header
COPY (SELECT * FROM read_alignments('input.sam'))
TO 'output.sam.gz' (FORMAT SAM, COMPRESSION gzip, REFERENCE_LENGTHS 'ref_table');

-- Filter and write high-quality alignments (headerless)
COPY (
  SELECT * FROM read_alignments('input.sam')
  WHERE mapq >= 30 AND NOT alignment_is_unmapped(flags)
) TO 'filtered.sam' (FORMAT SAM, INCLUDE_HEADER false);
```

**BAM Format Examples:**
```sql
-- Basic BAM output (always includes header)
COPY (SELECT * FROM read_alignments('input.sam'))
TO 'output.bam' (FORMAT BAM, REFERENCE_LENGTHS 'ref_table');

-- BAM with maximum compression
COPY (SELECT * FROM read_alignments('input.bam'))
TO 'compressed.bam' (FORMAT BAM, COMPRESSION_LEVEL 9, REFERENCE_LENGTHS 'ref_table');

-- BAM with no compression (fastest)
COPY (SELECT * FROM read_alignments('input.bam'))
TO 'uncompressed.bam' (FORMAT BAM, COMPRESSION_LEVEL 0, REFERENCE_LENGTHS 'ref_table');

-- Convert SAM to BAM (records in no fixed order)
COPY (SELECT * FROM read_alignments('input.sam'))
TO 'output.bam' (FORMAT BAM, REFERENCE_LENGTHS 'ref_table');

-- Convert BAM to SAM, keeping the input's record order (a sorted input stays sorted)
COPY (SELECT * FROM read_alignments('input.bam'))
TO 'output.sam' (FORMAT SAM, REFERENCE_LENGTHS 'ref_table', PRESERVE_ORDER true);

-- Filter alignments and write to BAM
COPY (
  SELECT * FROM read_alignments('input.bam')
  WHERE mapq >= 30 AND alignment_is_primary(flags)
) TO 'filtered.bam' (FORMAT BAM, REFERENCE_LENGTHS 'ref_table');

-- A coordinate-sorted BAM, ready for samtools index
COPY (SELECT * FROM read_alignments('input.bam') WHERE mapq >= 30 ORDER BY reference, position)
TO 'sorted.bam' (FORMAT BAM, REFERENCE_LENGTHS 'ref_table');

-- Write BAM with sequence data (SEQ and QUAL populated from FASTQ)
CREATE TABLE sequences AS SELECT * FROM read_fastx('reads_R1.fastq', sequence2 = 'reads_R2.fastq');

COPY (SELECT * FROM read_alignments('input.bam'))
TO 'with_seq.bam' (FORMAT BAM, REFERENCE_LENGTHS 'ref_table', SEQUENCE_DATA 'sequences');
```

<!-- manual:notes -->
#### Sequence Data

The `SEQUENCE_DATA` parameter allows writing actual SEQ and QUAL fields into SAM/BAM output by looking up original read sequences from a table or view. Without this parameter, SEQ and QUAL are written as `*`.

This design avoids duplicating immutable sequence data across alignment records. The original FASTQ sequences are stored once and joined at write time.

**Required columns in the SEQUENCE_DATA table:**

- `read_id` (VARCHAR, BIGINT or UUID): Read identifier, matched as its text (BIGINT in decimal, UUID in the lowercase hyphenated form) against the alignment's read_id values, so a BIGINT or UUID read_id needs no cast
- `sequence1` (VARCHAR): Forward-strand DNA sequence for read 1
- `qual1` (LIST(UTINYINT)): Phred quality scores for read 1 (raw values 0-93, no ASCII offset)

**Optional columns (for paired-end):**

- `sequence2` (VARCHAR): Forward-strand DNA sequence for read 2
- `qual2` (LIST(UTINYINT)): Phred quality scores for read 2

These columns match the output schema of `read_fastx`, so the typical workflow is:

```sql
-- Load sequences
CREATE TABLE sequences AS SELECT * FROM read_fastx('R1.fastq', sequence2 = 'R2.fastq');

-- Load alignments
CREATE TABLE alignments AS SELECT * FROM read_alignments('aligned.bam');

-- Write with sequences
COPY (SELECT * FROM alignments)
TO 'output.bam' (FORMAT BAM, REFERENCE_LENGTHS 'ref_table', SEQUENCE_DATA 'sequences');
```

**Behavior:**

- **Paired-end reads**: Uses SAM flag bit 0x80 (second in pair) to select `sequence2`/`qual2` vs `sequence1`/`qual1`
- **Reverse strand**: When flag bit 0x10 is set, the sequence is reverse-complemented and quality scores are reversed
- **Hard clipping**: CIGAR H operations trim the original sequence accordingly (leading H trims from start, trailing H from end)
- **CIGAR validation**: After hard clipping, sequence length must match the sum of query-consuming CIGAR operations (M, I, S, =, X)
- **NULL quality**: If `qual1`/`qual2` is NULL, sequence is written but quality is marked as missing
- **Missing reads**: An error is thrown if any alignment's `read_id` is not found in the SEQUENCE_DATA table; a NULL `read_id` is never found, even when the table holds a read named `*`

**Notes:**

- The SEQUENCE_DATA table is loaded entirely into memory at initialization. For very large datasets, ensure sufficient RAM is available.
- Reference lengths must be provided explicitly when writing headers - they cannot be inferred from the data
- All optional tags present in the input are preserved in the output
- BAM files always require headers (binary format specification)
