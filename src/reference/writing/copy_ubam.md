<!-- manual:kind copy -->
<!-- manual:names ubam -->
### UBAM

<!-- manual:summary -->
Write query results to an **unaligned reads BAM** (uBAM): reads with SEQ/QUAL and no reference alignment.

This is the BAM counterpart of `FORMAT FASTQ` — it takes the same `read_id`/`sequence1`/`qual1` columns — and exists for tools that require a BAM (rather than FASTQ) input for unaligned reads, e.g. PacBio's `lima`, which selects CCS-vs-CLR demultiplexing from the input **format**.

Every record is written unmapped (`FLAG=4`), with no `@SQ` header and no reference table. `read_id` is the record name (QNAME), written unchanged: the writer makes no assumption about its contents, but refuses an empty one and one longer than 254 bytes, which a BAM record cannot hold. Output is always BAM (block-gzip).

**Required columns:**

| Column | Type | Description |
| --- | --- | --- |
| `read_id` | VARCHAR, BIGINT, or UUID | Record name (QNAME), written unchanged; empty or longer than 254 bytes is an error. `BIGINT`/`UUID` are stringified as for FASTQ. |
| `sequence1` | VARCHAR | Read sequence. |
| `qual1` | UTINYINT[] | Phred quality scores, raw values 0–93 (no ASCII offset) — exactly what `read_fastx` / `read_sequences_sam` emit. Must be the same length as `sequence1`; a score past 93 is refused. |

Single-end only (no `sequence2`/`qual2`). Any additional projected columns are ignored unless referenced by `TAGS`.

UBAM is written to local files only; a remote target is refused.

**Parameters:**

- `READ_GROUP` (STRUCT, optional): Emits an `@RG` header line and a per-record `RG:Z` tag. An `ID` field is required; any other fields (`PL`, `DS`, `SM`, `LB`, `PU`, `CN`, …) are passed through. Field names are case-insensitive (upper-cased to the SAM codes). Example: `READ_GROUP {ID: 'qiita', PL: 'PACBIO', DS: 'READTYPE=CCS'}`. `DS:READTYPE=CCS` is the field `lima` keys on to treat the input as CCS.
- `TAGS` (STRUCT, optional): Maps a 2-character BAM aux tag to a projected **integer** column, written as a signed 32-bit (`i`) tag per record. A NULL cell omits the tag for that record. Example: `TAGS {zm: 'zmw'}` writes `zm:i:<zmw>` (PacBio ZMW hole number). Non-integer columns are rejected at bind. Note: struct keys are lower-cased unless quoted, so an uppercase tag needs a quoted key (e.g. `TAGS {'NM': 'edit_distance'}`), and two tags whose names differ only in case, such as `XU` and `xu`, cannot both be given (DuckDB refuses a struct with both keys); the `RG` tag is reserved for `READ_GROUP`.
- `COMPRESSION_LEVEL` (0–9, optional): BAM compression level (default: HTSlib's level 6).
- `ROW_GROUP_SIZE`, `ROW_GROUP_SIZE_BYTES` (defaults: 64 and `'8MB'`): how DuckDB batches the reads it hands the writer; see "Threads, order and memory" below.

`REFERENCE_LENGTHS` is **not** accepted — a uBAM's header has no `@SQ` lines, as its reads are unaligned. Use `FORMAT BAM` for aligned records.

An error about a record's data names its `read_id`, as FORMAT FASTQ's do: a NULL `sequence1` or `qual1` (a NULL `read_id` has no name to give); a NULL quality score; a quality length that does not match the sequence; an empty `sequence1` (a record without bases reads as one whose sequence was left out); a score past 93, the highest SAM text can show (a first score of 255 would mark the record as having none); a `read_id` longer than 254 bytes, the longest a BAM record holds (`Column 'read_id' is 300 bytes for read '…', past 254, the longest a BAM record holds`), or empty, which a BAM record cannot hold (htslib would write `*`); and a `TAGS` value outside the 32-bit signed range of a SAM integer tag, from any integer type `TAGS` takes (`Column 'zmw' (tag 'zm') is 2147483648 for read 'm1/7/ccs', outside the 32-bit signed range of a SAM integer tag`). A data error or a failed write fails the COPY as for [SAM and BAM](#sam-and-bam): DuckDB removes the file the COPY created, and a file that was already there keeps its old contents. A failed write names the format and the file, such as `COPY FORMAT UBAM: cannot write 'out.bam': sam_close failed: File too large`.

**Threads, order and memory:**

- **No record order, by default.** Unless an `ORDER BY` sorts the rows written (as for [FASTQ](#fastq)), records are built on all of DuckDB's threads and come out in an order that can change from run to run.
- **Keep a ZMW's reads together when a tool reads them as a group**, as `ccs` does with a subreads BAM: sort by the ZMW column (`ORDER BY zmw`), or, when the input is already grouped, keep its order with `PRESERVE_ORDER true`. A ZMW's reads tie on `ORDER BY zmw`, so the file is the same whatever `threads` is set to only with a column that tells them apart, such as `ORDER BY zmw, read_id`.
- **`PRESERVE_ORDER true` keeps the order the rows come in**, without sorting, on one thread, and, as for [FASTQ](#fastq), the file is the same whatever `threads` is set to only when that order is fixed; work behind a sort, an aggregate or a join's build side still uses all threads.
- **`PRESERVE_ORDER false` drops an `ORDER BY`.** `SET preserve_insertion_order` makes no difference here either, as for [FASTQ](#fastq).
- BGZF blocks are compressed on all threads whatever the order, which does not change the bytes.
- `PARTITION_BY` and `PER_THREAD_OUTPUT` always use all threads, and name their files `data_0.bam`; `EXPORT DATABASE … (FORMAT UBAM)` names each table's file `<table>.bam`. A `.bam` path with no `FORMAT` is written as aligned BAM (`FORMAT BAM`), never as uBAM.
- **Batches.** As for [FASTQ](#fastq): `ROW_GROUP_SIZE 64` and `ROW_GROUP_SIZE_BYTES '8MB'` are added unless the COPY sets them, and `FORMAT _miint_ubam`, the writer behind `FORMAT UBAM`, adds no defaults. `ROW_GROUP_SIZE_BYTES` measures the rows, about 2 bytes a base (the sequence and its qualities); a record holds about 1.5.
- **Memory.** As for [SAM and BAM](#sam-and-bam): the records of a batch, once built, sit outside DuckDB's `memory_limit` until written, up to 64 MiB a batch; the rest of a larger batch is built as it is written.

**Examples:**
<!-- manual:example -->
```sql
-- CCS reads from the lake -> a uBAM lima will accept. zmw is a projected
-- integer column carrying the ZMW hole number for the zm tag.
COPY (SELECT read_id, sequence1, qual1, zmw FROM reads)
TO 'out.bam' (
  FORMAT UBAM,
  READ_GROUP {ID: 'qiita', PL: 'PACBIO', DS: 'READTYPE=CCS'},
  TAGS {zm: 'zmw'}
);

-- Minimal uBAM (no @RG, no tags), records in no fixed order.
COPY (SELECT read_id, sequence1, qual1 FROM read_fastx('input.fastq'))
TO 'reads.bam' (FORMAT UBAM);

-- Each ZMW's reads together, the same file at any thread count (read_id is
-- unique within a ZMW).
COPY (SELECT read_id, sequence1, qual1, zmw FROM reads ORDER BY zmw, read_id)
TO 'by_zmw.bam' (FORMAT UBAM, READ_GROUP {ID: 'qiita', PL: 'PACBIO'}, TAGS {zm: 'zmw'});
```

Round-trip via `read_sequences_sam('out.bam')` returns `read_id`/`sequence1`/`qual1` (with `read_id` as VARCHAR, as for the FASTQ writer).
