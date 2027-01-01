# Reading files

MIINT supports reading FASTA, FASTQ, SAM, BAM, PAF, GFA, SFF, SRA, BIOM, mzML, mzXML, GFF, jplace, Newick and HMMER profile HMMs, and the output directory of the myloasm assembler.  

A reader expands each path it is given as DuckDB's own readers do: a `file:` URI names the local path it spells (`file:///p`, `file://localhost/p` and `file:/p` name `/p`; on Windows, `file:///C:/p` names `C:/p`), and a leading `~` names the directory of DuckDB's `home_directory` setting (by default your home directory). This holds for a single path, for each path in a list (a list's paths are literal paths, never globs), and for the files a glob matches. Index and database paths given to aligners and classifiers are passed to their libraries as given, so give those as plain paths.

## Table of contents

- [Reading a file by its name](#reading-a-file-by-its-name) - `FROM 'reads.fq.gz'`, as DuckDB reads `FROM 'x.parquet'`.
- [FASTA / FASTQ](#fasta-and-fastq) - FASTA and FASTQ sequence files.
- [SAM / BAM](#sam-and-bam) - SAM and BAM alignment files.
    - [`read_alignment_header(path)`](#read_alignment_headerpath) - A header's `@SQ` lines as `(tid, reference, length)`.
    - [`read_sequences_sam(filename)`](#read_sequences_samfilename) - The reads of SAM, BAM and uBAM files, in `read_fastx`'s schema.
- [PAF](#paf) - PAF pairwise alignment files, as written by minimap2 and other long-read tools.
- [GFA](#gfa) - GFA 1 assembly graphs.
    - [`read_gfa_segments(filename)`](#read_gfa_segmentsfilename) - A graph's segments as typed columns.
    - [`read_gfa_links(filename)`](#read_gfa_linksfilename) - A graph's links as typed columns.
- [myloasm](#myloasm) - A myloasm assembly's output directory as tables.
    - [`read_myloasm_contigs(dir)`](#read_myloasm_contigsdir) - Contigs, with dereplication status, lengths and depths.
    - [`read_myloasm_layout(dir)`](#read_myloasm_layoutdir) - The read slices each contig is built from.
    - [`read_myloasm_mappings(dir)`](#read_myloasm_mappingsdir) - Every read's mappings to the contigs.
    - [`read_myloasm_links(dir)`](#read_myloasm_linksdir) - The contig graph's edges.
    - [`read_myloasm_splits(dir)`](#read_myloasm_splitsdir) - Where chimeric reads were split.
    - [`read_myloasm_run(dir)`](#read_myloasm_rundir) - Each invocation's version, command, k and c.
- [SFF](#sff) - SFF sequence files.
- [SRA](#sra) - NCBI SRA archives (`.sra`), read as fasterq-dump reads them.
- [mzML / mzXML](#mzml-and-mzxml) - mzML and mzXML files.
- [BIOM](#biom) - BIOM-Format v2.1 files.
    - [`read_biom_ids(path)`](#read_biom_idspath) - A table's sample and observation ids in its file's order.
- [jplace](#jplace) - jplace formatted files.
- [Newick](#newick) - Phylogenies in Newick.
- [GFFv3](#gff) - GFF formatted annotation data.
- [HMMER profile HMMs](#hmmer-profile-hmms) - Profile HMM files as HMMER writes them (HMMER3 and HMMER2), one row per model.
- [Coordinate conventions](#coordinate-conventions) - How positions on references and on reads are reported, and how each format is converted.

### Reading a file by its name

Load miint, then put a supported filename in `FROM`. DuckDB chooses the reader from the suffix. For example, `FROM 'reads.fq.gz'` calls `read_fastx('reads.fq.gz')`.

```sql
LOAD miint;
SELECT * FROM 'reads.fq.gz';
SELECT * FROM 'alignments/*.bam';  -- a glob, which the reader expands
SELECT * FROM tree.nwk;            -- a name made of plain words needs no quotes
```

| Suffix | Reader | Also read compressed as |
|---|---|---|
| `.fa` `.fasta` `.fna` `.faa` `.ffn` `.frn` `.fq` `.fastq` | `read_fastx` | `.gz` |
| `.sam` | `read_alignments` | `.gz` |
| `.bam` | `read_alignments` | |
| `.nwk` `.newick` `.tre` `.tree` | `read_newick` | `.gz` |
| `.paf` | `read_paf` | `.gz` |
| `.gfa` | `read_gfa` | `.gz` |
| `.jplace` | `read_jplace` | `.gz`, `.zst` |
| `.gff` `.gff3` | `read_gff` | `.gz`, `.zst` |
| `.mzML` | `read_mzml` | |
| `.mzXML` | `read_mzxml` | |
| `.sff` | `read_sequences_sff` | |
| `.biom` | `read_biom`, in a build with [`MIINT_ENABLE_HDF5`](installation.md#optional-feature-flags) | |
| `.hmm` | `read_hmm`, in a build with [`MIINT_ENABLE_HMMER`](installation.md#optional-feature-flags) | `.gz` |

- The format's suffix is matched in any case, so `.mzML` and `.mzml` are both read by `read_mzml`. The compression suffix must be lower case: `.gz` or `.zst`.
- Only the path is passed. For any other parameter, such as `sequence2` for paired-end reads or `include_filepath`, call the reader.
- A compressed form the table does not list is not read, so DuckDB reports its own error (that no extension can read the file, or for a missing file that there is no such table) rather than the reader failing on bytes it cannot parse.
- `.tre` and `.tree` are read as Newick. A NEXUS file under those names fails as a Newick parse error naming the file.
- A table or view of the same name is read instead of the file, as for DuckDB's own formats. A name that matches no table is read as a file, so a mistyped `results.tree` reports a missing file rather than a missing table.
- Without quotes, each dotted part of the name must be a plain identifier (`tree.nwk`, `reads.fq.gz`). Quote any other path.
- A single file's result is named after the file up to its first `.`, so `SELECT reads.read_id FROM 'reads.fq.gz'` works.
- DuckDB autoloads only its own extensions by file name, so a session must `LOAD miint` first.

<!-- BEGIN REFERENCE: read_fastx -->
### FASTA and FASTQ

Read FASTA and FASTQ files, including paired-end reads. Pass a path, a glob, or a list of literal paths.

After [loading miint](#reading-a-file-by-its-name), read a file directly by name. DuckDB calls `read_fastx` for these suffixes.

```sql
SELECT * FROM 'sequences.fasta';
SELECT * FROM 'reads.fastq.gz';
```

Use the [file suffix table](#reading-a-file-by-its-name) to see which names DuckDB recognizes. Call `read_fastx` when you need to pass options, read from stdin, or use a path with an unrecognized suffix.

#### Read paired FASTQ or several files

```sql
SELECT * FROM read_fastx('R1.fastq', sequence2 = 'R2.fastq');
```

```sql
SELECT * FROM 'samples/*.fastq';

SELECT * FROM read_fastx('samples/*.fastq', include_filepath = true)
ORDER BY filepath, sequence_index;
```

Reads are paired by position. Each pair must have matching read IDs after removing mate suffixes such as `/1` and `/2`.

#### Read one file that holds both mates

```sql
SELECT * FROM read_fastx('both_mates.fastq', interleaved_shuffled = true);
```

Reads are paired by read ID within each file, wherever the two mates are. Every read ID must end in `/1` or `/2`. The `/1` read goes in `sequence1` and `qual1`, the `/2` read in `sequence2` and `qual2`, and `comment` is the `/1` read's. A read with no mate in the file, `/1` or `/2`, is a single-end row, in `sequence1` and `qual1`. The `mate` column, present only in this mode, says which mate it was. One `COPY ... (FORMAT FASTQ)` or `(FORMAT FASTA)` cannot write pairs and single-end rows together, so write them separately, selecting pairs with `WHERE mate IS NULL`.

Rows come out in no particular order, and `sequence_index` numbers them as they come. Reads wait in memory, outside DuckDB's `memory_limit`, until their mate is read. A read with no mate waits until the end of its file, so a file with many of them holds them all. Mates that are close together add little, but if all the `/1` reads come first, half the file waits. Allow roughly 0.5 KB for each waiting short read. A read ID that repeats while the first copy waits for its mate fails the query, but a repeat after the pair is complete is not detected and gives an extra row.

#### Parameters

| Parameter | Type | Default | Purpose |
| --- | --- | --- | --- |
| `filename` | `VARCHAR` or `VARCHAR[]` | Required | Path, glob, or list of paths for a single-end input, R1, or a file with both mates. |
| `sequence2` | `VARCHAR` or `VARCHAR[]` | Omitted | R2 path, glob, or list of paths. |
| `include_filepath` | `BOOLEAN` | `false` | Include the source path. |
| `qual_offset` | `INTEGER` | `33` | Decode quality scores using Phred+33 or Phred+64. |
| `allow_empty` | `BOOLEAN` | `false` | Accept empty files as zero records. A pair with exactly one empty mate fails. |
| `interleaved_shuffled` | `BOOLEAN` | `false` | Pair the `/1` and `/2` reads of each file by read ID, in any order. Cannot be used with `sequence2`. `NULL` means `false`. |
| `max_batch_bytes` | `VARCHAR` | `'64MiB'` | Set the soft limit on the bytes of the records produced at a time. See [Memory and parallel reads](#memory-and-parallel-reads). |

#### Output columns

| Column | Type | Meaning |
| --- | --- | --- |
| `sequence_index` | `BIGINT` | 1-based record index, starting over for each file. |
| `read_id` | `VARCHAR` | Sequence ID without the leading `@` or `>`, and without a mate suffix (`/1` to `/9`), in single-end reads too. |
| `comment` | `VARCHAR` | Comment after the ID, or `NULL` if absent. |
| `sequence1` | `VARCHAR` | Sequence, or R1 for paired reads. |
| `sequence2` | `VARCHAR` | R2 sequence, or `NULL` for single-end reads. |
| `qual1` | `UINT8[]` | Integer quality scores for R1, or `NULL` for FASTA. A FASTQ record with no bases has an empty list. |
| `qual2` | `UINT8[]` | Integer quality scores for R2, or `NULL` for FASTA or single-end reads. A FASTQ record with no bases has an empty list. |
| `mate` | `UTINYINT` | `1` or `2` for a read with no mate in the file, `NULL` for a pair. Included only with `interleaved_shuffled = true`. |
| `filepath` | `VARCHAR` | Source path, included only with `include_filepath = true`. |

#### Paths and file pairing

A single path containing `*`, `?`, or `[` is expanded and sorted alphabetically. List elements are literal paths. For paired-end reads, give the same number of files on each side. If R1 is a glob, R2 must also be a glob. Each glob is expanded and sorted independently, then files are paired by position.

```sql
SELECT * FROM read_fastx(['sample1.fastq', 'sample2.fastq']);

SELECT * FROM read_fastx(
    ['sample1_R1.fastq', 'sample2_R1.fastq'],
    sequence2 = ['sample1_R2.fastq', 'sample2_R2.fastq']
);

SELECT * FROM read_fastx('samples/*_R1.fastq', sequence2 = 'samples/*_R2.fastq');
```

#### Formats, compression, and invalid input

Detects FASTA (`>` headers) or FASTQ (`@` headers) from the file's first header, whatever its extension. Every record of a FASTA file has a `NULL` `qual1`, and every record of a FASTQ file has a list, even a record with no bases. A file that mixes the two formats fails the query, naming its first record of the other format. Both files of a pair must use the same format. A FASTA file paired with a FASTQ file fails the query.

Reads gzip-compressed files. The reader detects gzip from content for local files and from the `.gz` suffix for remote files (`s3://`, `https://`) and for every file in WASM.

Supports stdin input using `-` or `/dev/stdin` (single file only, no `sequence2`).

Each FASTQ record takes four lines: header, sequence, `+`, and quality. The quality and sequence must have the same length. Blank or whitespace-only lines before the first record and between records are ignored. FASTA sequences may span multiple lines, and text before the first FASTA header is skipped. Wrapped FASTQ records fail.

A malformed record, a file that ends inside a FASTQ record, a truncated or corrupt gzip file, or NUL bytes where a record should start (such as the zero-filled block a crash can leave) fail the query rather than returning the records before it. The error names the file, and either the malformed record or how many records were read before the read failed; for damaged gzip data that count can stop short of the damage, since the data is inflated in blocks. A remote `.gz` file whose bytes are not gzip at all, such as an HTML error page or an empty response, fails with `'<url>' is not gzip data` instead of as truncated gzip ([Read ENA Sequences](insdc_ena.md#read-ena-sequences)).

#### Memory and parallel reads

With `interleaved_shuffled = true`, `max_batch_bytes` still limits each group of rows, but not the reads waiting for their mate, and rows do not keep the file's order. See [Read one file that holds both mates](#read-one-file-that-holds-both-mates).

The reader streams records from each file rather than loading it whole. Rows come out in groups of up to 2,048 records. `max_batch_bytes`, a positive formatted byte size such as `'256MiB'` or `'2GB'`, also closes a group early: a record that would take the group's bytes past it waits for the next group, so only a group of one record passes the limit. `NULL` takes the default, 64 MiB. Here a record counts the uncompressed bytes of its read IDs, comments, sequences and qualities. Other readers that take `max_batch_bytes` group their rows the same way, and their sections say what a record counts. This bounds memory for large records such as assembled genomes. With short reads, a group reaches 2,048 records long before the cap.

The reader uses one thread per file or file pair, up to DuckDB's `threads` setting. It reads stdin on one thread.

Under the default `preserve_insertion_order`, rows come out file by file, in the order the files are given (a glob's sorted by name), and each file's records in order. `CREATE TABLE ... AS`, `INSERT`, and `COPY` to CSV or Parquet keep that order and still read the files in parallel. `COPY ... (FORMAT FASTQ)` and `(FORMAT FASTA)` do not keep it unless asked. By default they read and write on all threads, in no fixed order. With `PRESERVE_ORDER true` they keep it, writing on one thread and reading on it too. See [Writing](writing.md).

Reading several files in parallel with insertion order kept costs memory. Each file is read whole by one thread, and the rows of later files wait in memory until the files before them are done. For a few large files, that is most of the input. A consumer that keeps the order, such as `CREATE TABLE ... AS`, holds whole groups until the ones before them arrive, so its memory also follows `max_batch_bytes`. DuckDB bounds the wait by holding back the later files once it passes a share of `memory_limit`, and the read then slows toward one thread's speed. The [engine notes](internals/duckdb-engine-notes.md#output-order-costs-threads-and-memory) have the measurements. Where record order does not matter, `SET preserve_insertion_order = false` (or `PRESERVE_ORDER false` on a `COPY`) avoids the wait, as a FASTQ or FASTA `COPY` with no `ORDER BY` does by default. A single file is read on one thread, so nothing waits.

Each local regular file can be decompressed and parsed on a thread of its own, ahead of the rows being produced. This is decided once for the whole scan: it happens only if every file in the scan, each taking one of DuckDB's threads plus one more thread (two for a pair), fits in `threads` at once. With `SET threads = 8` that is up to four single-end files or two pairs. The count covers every file even when DuckDB reads them one at a time, as it does for `COPY ... (FORMAT FASTQ)` with insertion order kept. Each read-ahead stops once it holds 4 MiB of records, or `max_batch_bytes` if that is smaller, passing it by about a record (by up to sixteen where record lengths jump). Remote files and pipes (stdin from a pipe included) are read without it, as is everything in DuckDB-Wasm.

#### Remote reads and retries

An `http://` or `https://` file whose connection drops while it opens or partway through is retried by DuckDB's HTTP settings, `http_retries`, `http_retry_wait_ms` and `http_retry_backoff`. A retried read asks for the same byte range again, not the whole file. An HTTP error status DuckDB does not treat as transient, such as a 404, or a file whose ETag changed since it opened, fails at once. DuckDB also limits retries per host. After many failures on one host, a later drop can fail immediately.

The default retry settings give up within a few seconds. Raise them for a long download if needed.

```sql
SET http_retries = 8;
SET http_retry_wait_ms = 500;
SET http_retry_backoff = 2;
```

#### More SQL examples

```sql
-- Include source filepath for tracking (recommended for multiple files)
-- Note: sequence_index resets to 1 for each file
SELECT * FROM read_fastx(['batch1.fastq', 'batch2.fastq'], include_filepath=true)
ORDER BY filepath, sequence_index;

-- Read from stdin
SELECT * FROM read_fastx('-');

-- Specify quality offset for older Illumina data (Phred+64)
SELECT * FROM read_fastx('old_illumina.fastq', qual_offset=64);

-- Get basic statistics
SELECT COUNT(*) as num_reads,
       AVG(LENGTH(sequence1)) as avg_length,
       MIN(LENGTH(sequence1)) as min_length,
       MAX(LENGTH(sequence1)) as max_length
FROM read_fastx('reads.fastq');

-- Filter by sequence length
SELECT * FROM read_fastx('reads.fastq')
WHERE LENGTH(sequence1) >= 100 AND LENGTH(sequence1) <= 150;

-- Count reads per file
SELECT filepath, COUNT(*) as read_count
FROM read_fastx(['file1.fastq', 'file2.fastq', 'file3.fastq'], include_filepath=true)
GROUP BY filepath;

-- Extract sequence IDs
SELECT read_id FROM read_fastx('reads.fastq')
ORDER BY sequence_index;

-- Quality control: check average quality scores
SELECT read_id,
       CAST(AVG(q) AS INTEGER) as avg_qual
FROM (
    SELECT read_id, UNNEST(qual1) as q
    FROM read_fastx('reads.fastq')
)
GROUP BY read_id
HAVING AVG(q) >= 30;
```
<!-- END REFERENCE: read_fastx -->

<!-- BEGIN REFERENCE: read_alignments -->
### SAM and BAM

Read SAM and BAM alignment records. Use `include_seq_qual` to return sequence and quality scores.

```sql
SELECT * FROM 'alignments.sam';
SELECT * FROM 'alignments.bam';
```

DuckDB uses `read_alignments` for these [file suffixes](#reading-a-file-by-its-name). Use the function to pass options, read stdin, or open a file with a different suffix.

#### Read sequence data or track source files

```sql
SELECT read_id, sequence, qual FROM read_alignments('alignments.sam', include_seq_qual = true);
```

```sql
SELECT * FROM read_alignments('samples/*.bam', include_filepath = true);
SELECT * FROM read_alignments(['file1.sam', 'file2.bam'], include_filepath = true);
```

Use [`read_sequences_sam`](#read_sequences_samfilename) when you want sequence rows compatible with `read_fastx`. Use [`read_alignment_header`](#read_alignment_headerpath) to inspect the reference dictionary.

#### SAM and BAM parameters

| Parameter | Type | Default | Purpose |
| --- | --- | --- | --- |
| `filename` | `VARCHAR` or `VARCHAR[]` | Required | Path, glob, list of literal paths, or `-` / `/dev/stdin` for standard input. |
| `reference_lengths` | `VARCHAR` | Omitted | Name of a table or view supplying reference names and lengths for headerless SAM. |
| `include_filepath` | `BOOLEAN` | `false` | Include the source path. |
| `include_seq_qual` | `BOOLEAN` | `false` | Include the SAM sequence and Phred scores. |
| `max_batch_bytes` | `VARCHAR` | `'64MiB'` | Set the soft byte limit for each group of rows. See [Memory and parallel reads](#memory-and-parallel-reads). |

#### SAM and BAM output columns

| Column | Type | Meaning |
| --- | --- | --- |
| `read_id` | `VARCHAR` | Query name (QNAME). |
| `flags` | `USMALLINT` | SAM bit flags (FLAG). |
| `reference` | `VARCHAR` | Reference name (RNAME), or `*` if unavailable. |
| `position` | `BIGINT` | 1-based start (POS), or 0 if unavailable. |
| `stop_position` | `BIGINT` | 1-based exclusive end from the CIGAR, or 0 for an unmapped record. See [Coordinate conventions](#coordinate-conventions). |
| `mapq` | `UTINYINT` | Mapping quality (MAPQ). |
| `cigar` | `VARCHAR` | CIGAR string, or an empty string when the SAM field is `*`. |
| `mate_reference` | `VARCHAR` | Mate reference (RNEXT), `=` for the same reference, or `*` if unavailable. |
| `mate_position` | `BIGINT` | 1-based mate start (PNEXT), or 0 if unavailable. |
| `template_length` | `BIGINT` | Signed template length (TLEN). |
| `tag_as` | `BIGINT` | `AS:i`, score assigned to the reported alignment by the aligner. |
| `tag_xs` | `BIGINT` | `XS:i`, suboptimal alignment score. |
| `tag_ys` | `BIGINT` | `YS:i`, mate alignment score. |
| `tag_xn` | `BIGINT` | `XN:i`, count of ambiguous reference bases. |
| `tag_xm` | `BIGINT` | `XM:i`, mismatch count. |
| `tag_xo` | `BIGINT` | `XO:i`, gap opening count. |
| `tag_xg` | `BIGINT` | `XG:i`, gap extension count. |
| `tag_nm` | `BIGINT` | `NM:i`, edit distance to the reference, counting mismatches and inserted or deleted bases. |
| `tag_yt` | `VARCHAR` | `YT:Z`, pairing status. `UU` denotes an unpaired read, `CP` a concordant pair, `DP` a discordant pair, and `UP` a pair with neither a concordant nor a discordant alignment. |
| `tag_md` | `VARCHAR` | `MD:Z`, runs of matches and the reference bases at mismatches and deletions. |
| `tag_sa` | `VARCHAR` | `SA:Z`, list of the other segments of a chimeric alignment. |
| `sequence` | `VARCHAR` | SEQ, returned with `include_seq_qual = true`. |
| `qual` | `UTINYINT[]` | Phred scores (0–93), returned with `include_seq_qual = true`. Missing qualities produce an empty list. |
| `filepath` | `VARCHAR` | Source path, returned with `include_filepath = true`. |

`read_alignments` reads these tags by name from SAM or BAM produced by any aligner. Missing tags return `NULL`. The [SAM optional fields specification](https://samtools.github.io/hts-specs/SAMtags.pdf) defines `AS`, `NM`, `MD`, and `SA` and reserves tags starting with `X` or `Y` for custom use. The `X` and `Y` rows describe conventions documented by [Bowtie 2](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml#sam-output). [BWA](https://bio-bwa.sourceforge.net/bwa.shtml) uses several of the same `X` tags, and MIINT's `align_minimap2` uses the same `YT` codes. Check the producing tool's documentation for the custom tags in a particular file.

#### Paths, compression, and parallel reads

The reader detects SAM or BAM from the file contents and supports gzip-compressed SAM. A glob's matches are sorted alphabetically. List entries are literal paths. Files can be read in parallel, with one thread per file up to DuckDB's `threads` setting. `read_sam` is a compatibility alias for `read_alignments`.

Rows come out in groups of up to 2,048 records. `max_batch_bytes` can close a group early, with the same grouping, output order, and memory tradeoffs as [`read_fastx`](#memory-and-parallel-reads). See [Writing](writing.md) for which `COPY` formats preserve that order.

A record counts its NUL-terminated name padded to a multiple of four bytes, four bytes per CIGAR operation, and all tags in BAM's binary encoding, including tags that have no output column. With `include_seq_qual`, it also counts one byte per base and one byte per quality score when qualities are present. Large per-base tags, such as PacBio kinetics, can close a group early even when `include_seq_qual` is off.

#### Headerless SAM and standard input

For headerless SAM, pass a reference table or view. The first column contains reference names as `VARCHAR`, `BIGINT`, or `UUID`. Matching uses the text representation, including decimal integers and lowercase hyphenated UUIDs. The second column contains lengths as `INTEGER` or `BIGINT`. Column names are arbitrary and views may compute the columns. When reading multiple local files, all inputs must agree on whether they contain reference dictionary entries (`@SQ`).

```sql
CREATE TABLE my_refs AS
  SELECT 'chr1' AS name, 248956422 AS length
  UNION ALL SELECT 'chr2', 242193529;
SELECT * FROM read_alignments('headerless.sam', reference_lengths = 'my_refs');
```

Read stdin with `-` or `/dev/stdin` as the only input. It uses one thread. Apply the same header and reference-table rules to stdin.

```sql
SELECT * FROM read_alignments('/dev/stdin');
```

Use [`read_sequences_sam`](#read_sequences_samfilename) to read sequences from an unaligned BAM with no reference dictionary.

#### Missing sequence and malformed records

With `include_seq_qual = true`, primary and unmapped records must carry SEQ. On reverse-strand alignments, SEQ is the sequence as stored in SAM, reverse-complemented relative to the original read. Hard-clipped bases are absent.

A record htslib cannot parse, such as a malformed field, truncated record, or out-of-range reference ID, raises `Failed to read SAM/BAM record: the file is truncated or malformed`. The error includes the line number for text SAM. A BGZF file truncated at a block boundary can look like a clean end of file to htslib. `samtools quickcheck <file>` can detect a missing BGZF EOF marker.

<!-- END REFERENCE: read_alignments -->

<!-- BEGIN REFERENCE: read_sequences_sam -->
#### `read_sequences_sam(filename)`

Read SAM, BAM, and uBAM sequences in the same column layout as `read_fastx`.

```sql
SELECT read_id, sequence1, qual1 FROM read_sequences_sam('reads.bam');
```

```sql
SELECT * FROM read_sequences_sam('samples/*.bam', include_filepath = true);
```

Combine these rows with FASTQ reads using `UNION ALL`, or write them with `COPY ... (FORMAT FASTQ)`. The reader also accepts files written by [`COPY ... (FORMAT UBAM)`](writing.md#ubam).

| Parameter | Type | Default | Purpose |
| --- | --- | --- | --- |
| `filename` | `VARCHAR` or `VARCHAR[]` | Required | Path, glob, list of literal paths, or `-` / `/dev/stdin` as the only input. |
| `include_filepath` | `BOOLEAN` | `false` | Include the source path. |
| `max_batch_bytes` | `VARCHAR` | `'64MiB'` | Set the soft byte limit for each group of rows. See [Memory and parallel reads](#memory-and-parallel-reads). |

| Column | Type | Meaning |
| --- | --- | --- |
| `sequence_index` | `BIGINT` | 1-based record index within each file. |
| `read_id` | `VARCHAR` | Query name (QNAME). |
| `comment`, `sequence2` | `VARCHAR` | Always `NULL`. |
| `sequence1` | `VARCHAR` | Sequence as stored in the alignment record. |
| `qual1` | `UTINYINT[]` | Phred scores, or `NULL` if absent. |
| `qual2` | `UTINYINT[]` | Always `NULL`. |
| `filepath` | `VARCHAR` | Source path, returned with `include_filepath = true`. |

Each alignment record produces one row. Mates remain separate records even when they share a query name. Primary and unmapped records must carry SEQ. A secondary or supplementary record with SEQ of `*` has an empty `sequence1` and `NULL` for `qual1`. Reverse-strand records return the reverse-complemented sequence and reversed qualities as stored. Hard-clipped bases are absent. Use `read_alignments` for flags, coordinates, or alignment tags.

Rows come out in groups of up to 2,048 records. `max_batch_bytes` can close a group early, with the same grouping, output order, and memory tradeoffs as [`read_fastx`](#memory-and-parallel-reads). A record counts the bytes in its read ID and sequence plus one byte per quality score when present. See [Writing](writing.md) for which `COPY` formats preserve that order.

The reader uses one DuckDB thread per file, up to `threads`, and reads stdin on one thread. For a single file other than stdin, it also uses an htslib pool with `threads` minus one workers, capped at four, when `threads` is at least three.

<!-- END REFERENCE: read_sequences_sam -->

<!-- BEGIN REFERENCE: read_alignment_header -->
#### `read_alignment_header(path)`

Read the reference names and lengths from a local SAM or BAM header in header order.

```sql
SELECT tid, reference, length FROM read_alignment_header('reads.bam') ORDER BY tid;
```

| Parameter | Type | Default | Purpose |
| --- | --- | --- | --- |
| `path` | `VARCHAR` | Required | Single local SAM or BAM path. |

| Column | Type | Meaning |
| --- | --- | --- |
| `tid` | `INTEGER` | 0-based index in the `@SQ` list, which is the BAM record's on-disk `refID`. |
| `reference` | `VARCHAR` | Reference name (`SN:`). |
| `length` | `BIGINT` | Reference length (`LN:`), which can exceed 2³¹. |

The function reads only the header. An intact header remains readable if a record is malformed. A header with no `@SQ` lines returns zero rows, as is common for unaligned BAM files written with `COPY … (FORMAT UBAM)`. Use `read_alignments` to stream alignment records from remote storage.

BAM coordinate sort uses `tid` as its reference sort key. `read_alignments` exposes the reference names resolved from the file's own header. To verify the [SAM and BAM writer's reference order](writing.md#sam-and-bam), compare each `tid` to the index produced by sorting the reference names.

```sql
SELECT COUNT(*) = 0 AS header_is_name_sorted FROM (
  SELECT tid, ROW_NUMBER() OVER (ORDER BY reference) - 1 AS expected_tid
  FROM read_alignment_header('sorted.bam')
) WHERE tid != expected_tid;
```

<!-- END REFERENCE: read_alignment_header -->

<!-- BEGIN REFERENCE: read_paf -->
### PAF

Read Pairwise Mapping Format (PAF) alignment records with 1-based half-open query and target intervals.

```sql
SELECT * FROM 'alignments.paf';
SELECT * FROM 'alignments.paf.gz';
```

DuckDB uses `read_paf` for these [file suffixes](#reading-a-file-by-its-name). Call the function to pass options or open a file with a different suffix.

#### Read several PAF files

```sql
SELECT * FROM read_paf('samples/*.paf.gz', include_filepath = true);
```

#### PAF parameters

| Parameter | Type | Default | Purpose |
| --- | --- | --- | --- |
| `filename` | `VARCHAR` or `VARCHAR[]` | Required | Path, glob, or list of literal paths. |
| `include_filepath` | `BOOLEAN` | `false` | Include the source path. |

#### PAF output columns

Each row is one PAF record.

| Column | Type | Meaning |
| --- | --- | --- |
| `read_id` | `VARCHAR` | Query sequence name. |
| `query_length` | `BIGINT` | Query sequence length. |
| `query_start` | `BIGINT` | 1-based start of the aligned query block. |
| `query_stop` | `BIGINT` | Exclusive end of the aligned query block. |
| `strand` | `VARCHAR` | `+` or `-`, or `*` for an unmapped record. |
| `reference` | `VARCHAR` | Target sequence name, or `*` for an unmapped record. |
| `reference_length` | `BIGINT` | Target sequence length. |
| `position` | `BIGINT` | 1-based start of the aligned target block. |
| `stop_position` | `BIGINT` | Exclusive end of the aligned target block. |
| `residue_matches` | `BIGINT` | Number of matching bases. |
| `block_length` | `BIGINT` | Alignment block length. |
| `mapq` | `UTINYINT` | Mapping quality, with 255 indicating a missing value. |
| `tags` | `MAP(VARCHAR, VARCHAR)` | Optional fields without a dedicated column, keyed by tag name. |
| `filepath` | `VARCHAR` | Source path, returned with `include_filepath = true`. |

#### PAF coordinates and unmapped records

Both intervals use MIINT's [1-based half-open convention](#coordinate-conventions). The reader adds 1 to both ends of each mapped interval. The target interval matches `read_alignments`, so `stop_position - position` is the aligned target length, and `query_stop - query_start` is the aligned query length. The query interval is on the [read as sequenced](#reads), including on the reverse strand.

An unmapped record, such as one produced by `minimap2 --paf-no-hit`, has `*` for `strand` and `reference` and 0 for all four interval endpoints.

#### Optional PAF tags

Minimap2's PAF tags have typed columns. An absent tag is `NULL`. Minimap2 writes the `SA` tag only in SAM.

| Column | Type | Tag |
|---|---|---|
| `tag_tp` | VARCHAR | `tp:A`, alignment type (`P` primary, `S` secondary, `I` / `i` inversion) |
| `tag_cm` | BIGINT | `cm:i`, minimizers on the chain |
| `tag_s1` | BIGINT | `s1:i`, chaining score |
| `tag_s2` | BIGINT | `s2:i`, chaining score of the best secondary chain |
| `tag_nm` | BIGINT | `NM:i`, mismatches and gaps in the alignment |
| `tag_md` | VARCHAR | `MD:Z`, for regenerating the reference sequence of the alignment |
| `tag_as` | BIGINT | `AS:i`, DP alignment score |
| `tag_ms` | BIGINT | `ms:i`, DP score of the best-scoring segment |
| `tag_nn` | BIGINT | `nn:i`, ambiguous bases in the alignment |
| `tag_ts` | VARCHAR | `ts:A`, transcript strand (splice mode) |
| `tag_cg` | VARCHAR | `cg:Z`, CIGAR |
| `tag_cs` | VARCHAR | `cs:Z`, difference string |
| `tag_dv` | DOUBLE | `dv:f`, approximate per-base divergence |
| `tag_de` | DOUBLE | `de:f`, gap-compressed per-base divergence |
| `tag_rl` | BIGINT | `rl:i`, length of query regions with repetitive seeds |
| `tag_zd` | BIGINT | `zd:i`, Z-drop break (bit 1 left, bit 2 right) |

The reader converts `NM:i:3` to the integer `tag_nm = 3`. For tags without a dedicated column, it validates the type letter against the value and stores only the text value. For example, `zz:i:7` becomes `tags['zz'] = '7'`. Cast map values when you need numbers.

Float tags (`f`) accept `nan`, `inf`, and `infinity` in any case with an optional sign. Values outside the finite `DOUBLE` range overflow to infinity. The reader also accepts untyped `key:value` fields. When a key has a dedicated column, the reader converts the value to that column's type.

#### PAF paths, compression, and parallel reads

A glob's matches are sorted alphabetically. Lists contain literal paths. The reader decompresses gzip files, including multi-member (bgzip) files, and opens remote paths such as `s3://` and `https://` through DuckDB's file system. Files are read in parallel, one thread per file, up to DuckDB's `threads` setting. Rows come out in groups of up to 2,048 records, closed early once a group's lines reach 16 MiB. Under the default `preserve_insertion_order`, the output order, file by file and each file's records in line order, and the memory it costs to keep that order while reading several files, are as for `read_fastx` ([Memory and parallel reads](#memory-and-parallel-reads)), with this fixed cap in place of `max_batch_bytes`. Empty files return zero rows. PAF input must be a file path, glob, or list of paths.

#### Malformed PAF records

A malformed record fails the scan. The error identifies the file, line, and defect.

- fewer than 12 fields, or a blank line
- an empty query or target name
- a fractional, negative, or non-numeric value in one of the first 12 fields that requires an integer, or a mapping quality above 255
- an interval that runs backwards or past its sequence's length
- a strand other than `+` or `-`, except `*` on an unmapped record
- `*` as only one of strand and target name, or an unmapped record with a non-zero query or target start or end
- a query or target end too large to take the `+ 1`
- a malformed tag, or a tag that appears twice on one line
- one of minimap2's tags with a type letter other than the one in the table, or a value that does not fit its column (an integer beyond 64 bits)

#### Filter and summarize PAF alignments

```sql
-- Primary alignments of reads with at most 2% divergence
SELECT read_id, reference, position, stop_position
FROM read_paf('reads.paf.gz')
WHERE tag_tp = 'P' AND tag_de <= 0.02;

-- Fraction of each read covered by its alignments, pooling fragments on the read
SELECT read_id, query_length,
       list_sum([iv.stop - iv.start FOR iv IN compress_intervals(query_start, query_stop)]) / query_length
           AS fraction_aligned
FROM read_paf('reads.paf')
WHERE reference <> '*'
GROUP BY read_id, query_length;

-- Unaligned reads
SELECT read_id FROM read_paf('reads.paf') WHERE reference = '*';
```

<!-- END REFERENCE: read_paf -->

<!-- BEGIN REFERENCE: read_gfa -->
### GFA

Read GFA 1 assembly graphs (GFA 1.0–1.2), the format most assemblers use for their contig graphs.

`read_gfa` returns every record as it is written; `read_gfa_segments` and `read_gfa_links` give typed views of the two record types every graph has.

**Basic example:**

```sql
SELECT * FROM 'assembly_graph.gfa';
```

#### `read_gfa(filename)`

##### `read_gfa` parameters

- `filename` (VARCHAR or VARCHAR[]): Path to GFA file(s), or a glob pattern (e.g., `'graphs/*.gfa'`)
    - **Glob patterns**: When a single VARCHAR contains glob characters (`*`, `?`, `[`), files are expanded and sorted alphabetically
    - **Arrays**: VARCHAR[] elements are treated as literal paths (no glob expansion)
- `include_filepath` (BOOLEAN, optional, default false): Add a `filepath` column to the output

##### `read_gfa` output columns

- `line_number` (BIGINT): 1-based line of the record in its file. Comment lines are counted, so this matches what an editor shows; it is also the record order, which matters for records such as myloasm's read placements
- `record_type` (VARCHAR): The first field: `H`, `S`, `L`, `C`, `P`, `W`, `J`, or any other printable text as written
- `fields` (VARCHAR[]): The record type's mandatory positional fields, verbatim (table below). For a record type GFA 1 does not define, every field after the type
- `tags` (MAP(VARCHAR, VARCHAR), nullable): Optional `TAG:TYPE:VALUE` fields as `tag → value`. Empty for a known record with no tags; NULL for an unknown record type, whose fields are never split into positional fields and tags
- `filepath` (VARCHAR, optional): File path when `include_filepath=true`

| Record type | Positional fields |
|---|---|
| `H` header | none |
| `S` segment | name, sequence (`*` when not stored) |
| `L` link | from, from orientation, to, to orientation, overlap (CIGAR or `*`) |
| `C` containment | container, container orientation, contained, contained orientation, position, overlap |
| `P` path | path name, segment names, overlaps |
| `W` walk | sample, haplotype index, sequence name, start, end, walk |
| `J` jump | from, from orientation, to, to orientation, distance (or `*`) |

##### How `read_gfa` reads a file

- Lines starting with `#` are comments and produce no row.
- `fields` are the file's own text. No coordinate conversion is applied: a `W` walk's start and end, and a `C` containment's position, stay 0-based as GFA writes them. See [Coordinate conventions](#coordinate-conventions).
- Tags must be typed (`TAG:TYPE:VALUE`); the type letter is validated and dropped. `read_gfa` keeps every record type, and each type has its own tags, so they stay in one text map: cast values when you need numbers, `tags['LN']::BIGINT`. `read_gfa_segments` and `read_gfa_links` type the specification's tags as columns. A float (`f`) may also be `nan`, `inf` or `infinity`, in any case and with an optional sign, as htslib reads one. A tag name may be any identifier (letters, digits and `_`, not starting with a digit), not only the specification's two characters: assemblers write longer ones, such as myloasm's `MEDIAN_DP1:f:33.0`.
- A header that declares a version other than GFA 1 (`VN:Z:1` or `VN:Z:1.x`) is rejected rather than read as GFA 1. GFA 2 (`VN:Z:2.0`) redefines the record types.
- gzip-compressed files (`.gz`) are decompressed transparently, including multi-member (bgzip) files. Remote paths are read through DuckDB's file system.
- Reads files in parallel, one thread per file, up to DuckDB's `threads` setting. Rows come out in groups of up to 2,048 records, closed early once a group's record lines reach 16 MiB (comments do not count), so segments that carry long sequences are not held thousands at a time. Under the default `preserve_insertion_order`, the output order, file by file and each file's records in `line_number` order, and the memory it costs to keep that order while reading several files, are as for `read_fastx` ([Memory and parallel reads](#memory-and-parallel-reads)), with this fixed cap in place of `max_batch_bytes`. `read_gfa_segments` and `read_gfa_links` read the same way.
- An empty file returns no rows. stdin is not supported.

**Malformed records fail the scan.** The error names the file, the line and the defect: a blank line, an empty record type, a record type that is not printable text (as when a gzipped file is named without `.gz`), a known record type with fewer positional fields than it needs, an `L`, `C` or `J` orientation other than `+` or `-`, a malformed or untyped tag, or a tag that appears twice on one line.

##### `read_gfa` examples

```sql
-- Which record types a graph contains
SELECT record_type, count(*) AS n FROM read_gfa('assembly_graph.gfa') GROUP BY ALL;

-- Paths as lists of oriented segments
SELECT fields[1] AS path_name, string_split(fields[2], ',') AS steps
FROM read_gfa('assembly_graph.gfa')
WHERE record_type = 'P';
```
<!-- END REFERENCE: read_gfa -->

<!-- BEGIN REFERENCE: read_gfa_segments -->
#### `read_gfa_segments(filename)`

Read the `S` (segment) records of a GFA file, with the specification's tags as typed columns.

##### `read_gfa_segments` parameters

- `path` (VARCHAR or VARCHAR[]): The paths `read_gfa` accepts: a path, a glob, or a list. For a `filepath` column, query `read_gfa` directly.

##### `read_gfa_segments` output columns

- `segment_id` (VARCHAR): Segment name
- `sequence` (VARCHAR, nullable): Segment sequence; NULL when the file stores `*`
- `tag_ln`, `tag_rc`, `tag_fc`, `tag_kc` (BIGINT, nullable): The specification's `LN` (segment length), `RC` (read count), `FC` (fragment count) and `KC` (k-mer count) tags
- `tag_sh` (VARCHAR, nullable): `SH`, the sequence's SHA-256 checksum, in hex
- `tag_ur` (VARCHAR, nullable): `UR`, a URI or path for the sequence
- `tags` (MAP(VARCHAR, VARCHAR)): The segment's other tags, e.g. an assembler's depth tags

A tag column is NULL when the segment does not carry the tag. An integer tag column (`tag_ln`, `tag_rc`, `tag_fc`, `tag_kc`) read with a value that is not a 64-bit integer (a file may give `LN` a type other than `i`) is an error naming the record.

##### How `read_gfa_segments` reads a file

`read_gfa_segments` reads through `read_gfa`, so a malformed record of any type fails it, as it fails `read_gfa`.

##### `read_gfa_segments` example

```sql
-- Segment lengths, from the sequence when it is stored and from the LN tag otherwise
SELECT segment_id, coalesce(length(sequence), tag_ln) AS length
FROM read_gfa_segments('assembly_graph.gfa');
```
<!-- END REFERENCE: read_gfa_segments -->

<!-- BEGIN REFERENCE: read_gfa_links -->
#### `read_gfa_links(filename)`

Read the `L` (link) records of a GFA file, with the specification's tags as typed columns.

##### `read_gfa_links` parameters

- `path` (VARCHAR or VARCHAR[]): The paths `read_gfa` accepts: a path, a glob, or a list. For a `filepath` column, query `read_gfa` directly.

##### `read_gfa_links` output columns

- `from_segment` (VARCHAR), `from_orientation` (VARCHAR): The link's source segment and its orientation, `+` or `-`
- `to_segment` (VARCHAR), `to_orientation` (VARCHAR): The link's target segment and its orientation
- `overlap` (VARCHAR, nullable): The overlap CIGAR; NULL when the file stores `*`
- `tag_mq`, `tag_nm`, `tag_rc`, `tag_fc`, `tag_kc` (BIGINT, nullable): The specification's `MQ` (mapping quality), `NM` (mismatches and gaps), `RC` (read count), `FC` (fragment count) and `KC` (k-mer count) tags
- `tag_id` (VARCHAR, nullable): `ID`, the link's identifier
- `tags` (MAP(VARCHAR, VARCHAR)): The link's other tags

A tag column is NULL when the link does not carry the tag. An integer tag column (`tag_mq`, `tag_nm`, `tag_rc`, `tag_fc`, `tag_kc`) read with a value that is not a 64-bit integer is an error naming the record.

##### How `read_gfa_links` reads a file

`read_gfa_links` reads through `read_gfa`, so a malformed record of any type fails it, as it fails `read_gfa`. The functions named `_miint_gfa_*` in `duckdb_functions()` are internal helpers.

##### `read_gfa_links` example

```sql
-- Every segment linked to one segment, in either direction
SELECT DISTINCT CASE WHEN from_segment = 'contig_1' THEN to_segment ELSE from_segment END AS neighbour
FROM read_gfa_links('assembly_graph.gfa')
WHERE 'contig_1' IN (from_segment, to_segment);
```
<!-- END REFERENCE: read_gfa_links -->

### myloasm

Read one [myloasm](https://github.com/bluenote-1577/myloasm) output directory (its `-o`) as tables: which reads each contig is built from, where each mapped read maps, how contigs connect, and where chimeric reads were split. Each function takes the directory and reads only the files it needs:

| Function | Reads | One row per |
|---|---|---|
| [`read_myloasm_contigs(dir)`](#read_myloasm_contigsdir) | `assembly_primary.fa`, `alternate_assemblies/assembly_alternate.fa`, `alternate_assemblies/duplicated_contigs.fa`, `final_contig_graph.gfa` | contig |
| [`read_myloasm_layout(dir)`](#read_myloasm_layoutdir) | `final_contig_graph.gfa` (`a` lines), breakpoint logs | read slice in a contig's backbone |
| [`read_myloasm_mappings(dir)`](#read_myloasm_mappingsdir) | `3-mapping/map_to_unitigs.paf.gz`, breakpoint logs | alignment of a read to a contig |
| [`read_myloasm_links(dir)`](#read_myloasm_linksdir) | `final_contig_graph.gfa` (`L` lines) | contig graph edge |
| [`read_myloasm_splits(dir)`](#read_myloasm_splitsdir) | `0-cleaning_and_unitigs/read_coverages.txt.gz`, `0-cleaning_and_unitigs/remap_temp/read_coverages.txt.gz` | chimera breakpoint |
| [`read_myloasm_run(dir)`](#read_myloasm_rundir) | `myloasm*.log` | myloasm invocation |

The formats were verified against myloasm 0.6.0's and 0.7.0's source and their real output; another version may write them differently. The two versions differ only in the GFA's `L` lines (see `read_myloasm_links`). What the values mean (the depth tiers, thresholds and split conditions below) comes from myloasm's source. No function returns sequences. Contig sequences, alternates included, are in the FASTA files: join `read_fastx` on `fasta_id`.

myloasm tells strains apart with **SNPmers**: k-mers that span a variable site. Two reads, or a read and a contig, that share many SNPmers and contradict few come from the same strain.

**Coordinates.** Every interval is 1-based half-open, as everywhere in miint ([Coordinate conventions](#coordinate-conventions)). Contig intervals (`position`, `stop_position`) are on the **unpolished** contig: the coordinates of the GFA and the PAF. Polishing shifts positions slightly, and trims the overlapping ends of a circular contig, whose unpolished length then exceeds its polished length by the overlap. Use the polished FASTA for which contig a read belongs to, not for positions in it. Read intervals (`query_start`, `query_stop`) are on the **original read as sequenced**. myloasm writes every interval 0-based half-open, and its read intervals on something other than the read, so these functions convert them:

- For a `-` alignment, myloasm writes the query interval on the reverse complement of the read. It is flipped back.
- myloasm splits reads it judges chimeric and renames each piece `<read>+split<i>`. A second cleaning round can split a piece again, giving `<read>+split<i>+split<j>`. Coordinates are written relative to the piece. `read_id` is the read's own name, `split_suffix` keeps the suffix, `piece_offset` is the number of read bases before the piece (0 for the first), and `query_start` / `query_stop` are moved onto the read. A `+split0` suffix does not by itself mean the read was split. In each cleaning round, myloasm checks for chimeras only the reads no other read contains (its "outer" reads); each of those gets a suffix, and one with no breakpoint becomes a single full-length `+split0` piece.

See [Coordinate conventions](#coordinate-conventions).

**Contig numbers.** myloasm names a contig `u<N>ctg`, where N is the index of the contig's first read in myloasm's own read numbering. Every column that names a contig has a BIGINT column beside it holding N: `contig_num`, `secondary_to_contig_num`, `from_contig_num`, `to_contig_num`. Use it as an integer key instead of parsing the name. N and the name determine each other, and N means nothing outside its run: two runs can both have a `u491ctg`.

**Behavior:**

- Every member file a function reads is required. A missing one fails with the reader's file error, which names it.
- A directory path containing `*`, `?` or `[` is refused: the readers would expand it as a glob, so `run[1]` would read a directory named `run1`.
- Values that are not in myloasm's format fail the scan, naming the record. This covers headers, `a` lines, tags, breakpoint lines, PAF names and contig names (anything but `u<N>ctg`, with N a BIGINT written without leading zeros), as well as files that contradict each other: a FASTA contig with no `S` record, or a split piece no breakpoint creates. The checks fire whichever columns are selected.
- myloasm writes its three FASTA files even when it has no contigs for one, so an empty one is read as no contigs.
- myloasm drops reads under 1 kb and reads it finds repetitive before assembling. They appear in no output.
- A read can map to several contigs (strain variants, repeats), so `read_myloasm_mappings` does not partition the reads.
- A read whose own name ends in `+split<number>` cannot be told apart from a myloasm piece name.
- The functions named `_miint_myloasm_*` in `duckdb_functions()` are internal helpers.

<!-- BEGIN REFERENCE: read_myloasm_contigs -->
#### `read_myloasm_contigs(dir)`

Every contig in a myloasm output directory's GFA, with its FASTA header's values.

##### `read_myloasm_contigs` parameters

- `dir` (VARCHAR): The myloasm output directory, its `-o`. It cannot be NULL or contain `*`, `?` or `[`.

##### `read_myloasm_contigs` output columns

myloasm writes the GFA before its last filter, so a contig dropped after that is in the GFA and in no FASTA: `filtered`.

- `contig_id` (VARCHAR), `contig_num` (BIGINT): The contig's name, e.g. `u491ctg`, and its number, `491`
- `dereplication_status` (VARCHAR): `primary`, `alternate`, `duplicated` (which FASTA the contig is in) or `filtered` (none)
- `fasta_id` (VARCHAR, nullable): The contig's FASTA record name, which is `read_fastx`'s `read_id`
- `polished_length` (BIGINT, nullable): Length of the polished FASTA sequence
- `unpolished_length` (BIGINT): The GFA's `LN`, the length every coordinate in these tables refers to
- `circularity` (VARCHAR, nullable): `yes`, `possibly` or `no`
- `depth_identity_99`, `depth_identity_99_75`, `depth_identity_100` (DOUBLE): The contig's depth at three SNPmer-identity tiers: the median, over its reads, of each read's minimum depth counting only reads at ≥ 99%, ≥ 99.75% and 100% identity to it. These are the GFA's `DP`, `DP2` and `DP3` and the header's `depth-<d1>-<d2>-<d3>`.
- `median_depth_identity_100` (DOUBLE): The median of the reads' median depths at the 100% tier: the GFA's `MEDIAN_DP1`, although the GFA's read placements use `DP1` for the 99% tier
- `kmer_multiplicity` (DOUBLE, nullable) and `kmer_multiplicity_flag` (VARCHAR, nullable): The header's `mult=` and `duplicated-<no|possibly|yes>`: how repetitive the contig's own k-mers are (below 1.10 is `no`, below 1.50 `possibly`). **This is not the dereplication status**: a contig in `duplicated_contigs.fa` can say `duplicated-no`. myloasm computes the multiplicity from a 1-in-15 sample of the contig's canonical 21-mers, whatever the run's `-k` and `-c`. A contig of 1 kb or more with fewer than two distinct k-mers in that sample, such as a short tandem repeat, has no defined multiplicity: myloasm writes `mult=NaN` with `duplicated-yes`, read as a NULL `kmer_multiplicity` and a `yes` flag.
- `secondary_to_contig_id` (VARCHAR, nullable), `secondary_to_contig_num` (BIGINT, nullable): For an alternate or duplicated contig, the contig myloasm compared it to and kept in its place. That contig can itself be an alternate.
- `secondary_aligned_percent`, `secondary_ani_percent` (DOUBLE, nullable): The aligned fraction and ANI of that comparison, in percent

##### `read_myloasm_contigs` example

```sql
-- Primary contigs with their sequences
SELECT c.contig_id, c.depth_identity_100, f.sequence1
FROM read_myloasm_contigs('myloasm_out') c
JOIN read_fastx('myloasm_out/assembly_primary.fa') f ON f.read_id = c.fasta_id;
```
<!-- END REFERENCE: read_myloasm_contigs -->

<!-- BEGIN REFERENCE: read_myloasm_layout -->
#### `read_myloasm_layout(dir)`

The read slices each unpolished myloasm contig is built from, in order: the contig is these slices laid end to end.

Only backbone reads are listed, a small fraction of the reads; `read_myloasm_mappings` has every mapped read.

##### `read_myloasm_layout` parameters

- `dir` (VARCHAR): The myloasm output directory, its `-o`. It cannot be NULL or contain `*`, `?` or `[`.

##### `read_myloasm_layout` output columns

Intervals are 1-based half-open ([myloasm](#myloasm)): `position` and `stop_position` on the unpolished contig, `query_start` and `query_stop` on the original read as sequenced.

- `contig_id` (VARCHAR), `contig_num` (BIGINT), `layout_order` (BIGINT): The contig and the slice's 1-based place in it
- `position`, `stop_position` (BIGINT): The slice on the unpolished contig. Consecutive slices abut, and the last stops at `unpolished_length + 1`. A slice can be empty when its neighbours cover the read entirely.
- `read_id` (VARCHAR), `split_suffix` (VARCHAR, nullable), `piece_offset` (BIGINT), `piece_length` (BIGINT): The read, and the piece of it this is
- `query_start`, `query_stop` (BIGINT): The slice on the original read
- `strand` (VARCHAR): `-` when the read runs reverse-complemented along the contig
- `read_depth_identity_99`, `read_depth_identity_99_75`, `read_depth_identity_100` (DOUBLE): The read's minimum depth at each identity tier
- `next_overlap_length`, `next_shared_snpmers`, `next_differing_snpmers` (BIGINT, nullable): The overlap with the next read in the layout. NULL on a contig's last read, where myloasm writes 0.

##### `read_myloasm_layout` example

```sql
-- The backbone of one contig, read by read, in order
SELECT layout_order, read_id, split_suffix, strand, position, stop_position
FROM read_myloasm_layout('myloasm_out')
WHERE contig_id = 'u491ctg'
ORDER BY layout_order;
```
<!-- END REFERENCE: read_myloasm_layout -->

<!-- BEGIN REFERENCE: read_myloasm_mappings -->
#### `read_myloasm_mappings(dir)`

myloasm's final mapping of each mapped read, contained ones included, to the unpolished contigs.

It is the input to polishing.

##### `read_myloasm_mappings` parameters

- `dir` (VARCHAR): The myloasm output directory, its `-o`. It cannot be NULL or contain `*`, `?` or `[`.

##### `read_myloasm_mappings` output columns

Intervals are 1-based half-open ([myloasm](#myloasm)): `position` and `stop_position` on the unpolished contig, `query_start` and `query_stop` on the original read as sequenced.

- `read_id` (VARCHAR), `split_suffix` (VARCHAR, nullable), `piece_offset` (BIGINT), `piece_length` (BIGINT): The read, and the piece of it that was mapped
- `query_start`, `query_stop` (BIGINT): The aligned block on the original read
- `strand` (VARCHAR): `+` or `-`
- `contig_id` (VARCHAR), `contig_num`, `position`, `stop_position` (BIGINT): The aligned block on the unpolished contig
- `query_anchor_span`, `contig_anchor_span` (BIGINT): PAF columns 10 and 11, which myloasm fills with the distance from the first anchor's start to the last anchor's end, not residue matches and block length
- `shared_minimizers`, `shared_snpmers`, `differing_snpmers` (BIGINT): The strain-level evidence: minimizers the read shares with the contig, and SNPmers it shares and contradicts

myloasm's own SNPmer identity estimate for a mapping is `1 / (1 + differing_snpmers / shared_minimizers / c)`, with `c` from `read_myloasm_run`'s `compression`.

##### `read_myloasm_mappings` examples

```sql
-- Reads a group of contigs was assembled from, gated on strain-level agreement
SELECT DISTINCT read_id
FROM read_myloasm_mappings('myloasm_out')
WHERE contig_id IN ('u491ctg', 'u826ctg') AND differing_snpmers = 0;

-- myloasm's own SNPmer identity estimate for every mapping
SELECT read_id, contig_id,
       1 / (1 + differing_snpmers / shared_minimizers
                / (SELECT compression FROM read_myloasm_run('myloasm_out') ORDER BY started_at DESC LIMIT 1))
           AS snpmer_identity
FROM read_myloasm_mappings('myloasm_out');

-- Reads that map to no contig, e.g. to recruit against another sample's contigs
SELECT r.read_id
FROM read_fastx('reads.fastq.gz') r
ANTI JOIN read_myloasm_mappings('myloasm_out') m ON m.read_id = r.read_id;

-- The bases of each read that align, cut from the read itself
SELECT m.read_id, m.contig_id, substr(r.sequence1, m.query_start, m.query_stop - m.query_start) AS aligned
FROM read_myloasm_mappings('myloasm_out') m
JOIN read_fastx('reads.fastq.gz') r USING (read_id);
```
<!-- END REFERENCE: read_myloasm_mappings -->

<!-- BEGIN REFERENCE: read_myloasm_links -->
#### `read_myloasm_links(dir)`

The myloasm contig graph's edges, from the GFA's `L` lines.

##### `read_myloasm_links` parameters

- `dir` (VARCHAR): The myloasm output directory, its `-o`. It cannot be NULL or contain `*`, `?` or `[`.

##### `read_myloasm_links` output columns

- `from_contig_id` (VARCHAR), `from_contig_num` (BIGINT), `from_orientation` (VARCHAR), `to_contig_id` (VARCHAR), `to_contig_num` (BIGINT), `to_orientation` (VARCHAR): The edge
- `overlap_length` (BIGINT): Overlap between the two contig ends, in bases
- `shared_snpmers`, `differing_snpmers`, `shared_minimizers` (BIGINT): The overlap's evidence
- `snpmer_identity_percent` (DOUBLE, nullable): myloasm's identity estimate for the overlap; NULL when the ends share no minimizers
- `from_read_id`, `from_split_suffix`, `to_read_id`, `to_split_suffix` (VARCHAR): The reads at the two ends that meet. Leaving a contig on `+` leaves from its last read and on `-` from its first; entering on `+` enters at its first read and on `-` at its last.

myloasm 0.6.0 writes `L` lines without these tags, so for its links every column after the edge is NULL. The overlap length is unknown there, not 0: the GFA's overlap field is a `0M` placeholder in every version.

##### Links `read_myloasm_links` refuses

A link that has some of the tags but not all of them is an error, as is a tagless link whose overlap is not `0M` and a file with both tagged and tagless links.

##### `read_myloasm_links` example

```sql
-- A contig's neighbours in the assembly graph
SELECT DISTINCT CASE WHEN from_contig_id = 'u491ctg' THEN to_contig_id ELSE from_contig_id END AS neighbour
FROM read_myloasm_links('myloasm_out')
WHERE 'u491ctg' IN (from_contig_id, to_contig_id);
```
<!-- END REFERENCE: read_myloasm_links -->

<!-- BEGIN REFERENCE: read_myloasm_splits -->
#### `read_myloasm_splits(dir)`

Every breakpoint myloasm split a read at, from both cleaning rounds' logs.

Only reads with a breakpoint are listed.

##### `read_myloasm_splits` parameters

- `dir` (VARCHAR): The myloasm output directory, its `-o`. It cannot be NULL or contain `*`, `?` or `[`.

##### `read_myloasm_splits` output columns

`query_start` and `query_stop` are 1-based half-open on the original read as sequenced ([myloasm](#myloasm)).

- `read_id` (VARCHAR): The read
- `parent_split_suffix` (VARCHAR, nullable): The piece that was split, when round 2 split a round-1 piece; NULL when the read itself was split
- `cleaning_round` (INTEGER): 1 or 2
- `breakpoint_order` (BIGINT): 1-based order along the piece. Piece `+split<i>` starts at breakpoint `i`'s `query_stop` and ends at breakpoint `i + 1`'s `query_start`, or at the end of the parent. `+split0` starts with its parent. myloasm drops pieces of 1000 bases or fewer but still counts them, so the numbering can skip.
- `query_start`, `query_stop` (BIGINT): The bases myloasm discarded around the breakpoint, on the original read
- `split_condition` (INTEGER): myloasm's code for why it split there, e.g. `1` for a low-depth stretch between well-covered ones, and negative codes for a read end (`-1`/`-4` unmapped, `-2`/`-3` low depth)

##### `read_myloasm_splits` example

```sql
-- Reads split inside, not only trimmed at an end, with their breakpoints in each cleaning round
SELECT read_id, cleaning_round, count(*) AS breakpoints
FROM read_myloasm_splits('myloasm_out')
WHERE split_condition >= 0
GROUP BY ALL
ORDER BY breakpoints DESC;
```
<!-- END REFERENCE: read_myloasm_splits -->

<!-- BEGIN REFERENCE: read_myloasm_run -->
#### `read_myloasm_run(dir)`

One row per myloasm invocation, from its `myloasm*.log`; a resumed run has several.

##### `read_myloasm_run` parameters

- `dir` (VARCHAR): The myloasm output directory, its `-o`. It cannot be NULL or contain `*`, `?` or `[`.

##### `read_myloasm_run` output columns

- `log_file` (VARCHAR): The log's path
- `started_at` (TIMESTAMP): When the invocation began, in the log's local time
- `myloasm_version` (VARCHAR), `command` (VARCHAR): myloasm's version and command line
- `kmer_size` (INTEGER), `compression` (INTEGER): The run's k-mer size k, and its compression ratio c: myloasm keeps 1 in c k-mers as minimizers. myloasm logs its command line, not these, so they are derived by its own rules, checked against real runs. Without `--nano-r9`, k is `-k`/`--kmer-size` (default 21) and c is the hidden `--c` (default 11). `--nano-r9` sets k = 17 and c = 7, overriding `-k` and `--c`. `-c`/`--compression` then sets c in every case. The log's "Setting -c to N" line prints c before `-c` is applied. Arguments containing spaces cannot be told apart in the logged command line.
- `hifi` (BOOLEAN): Whether `--hifi` was given

##### `read_myloasm_run` example

```sql
-- The settings of the latest invocation
SELECT myloasm_version, kmer_size, compression, hifi
FROM read_myloasm_run('myloasm_out')
ORDER BY started_at DESC
LIMIT 1;
```
<!-- END REFERENCE: read_myloasm_run -->

**Assembling pooled reads with myloasm.** myloasm 0.7.0 sizes its Bloom filter by applying a ×1.5 gzip factor to its running total once per input file, so the estimate compounds with the number of files. By its sizing code (`seq_parse.rs`, `estimate_bf_size`), 50 GB of gzipped reads is sized at 37.5 GB as one file, about 76 GB as four, and the 200 GB cap as ten, and that size is allocated. When co-assembling reads gathered with these tables, write them to one FASTQ or set `-b` explicitly.

<!-- BEGIN REFERENCE: read_sequences_sff -->
### SFF

Read SFF (Standard Flowgram Format) files from 454/Roche sequencing platforms.

**Basic example:**

```sql
SELECT * FROM 'reads.sff';
```

#### SFF parameters

- `filename` (VARCHAR or VARCHAR[]): Path to SFF file(s) or glob pattern (e.g., `'data/*.sff'`)
    - **Glob patterns**: When a single VARCHAR contains glob characters (`*`, `?`, `[`), files are expanded and sorted alphabetically
    - **Arrays**: VARCHAR[] elements are treated as literal paths (no glob expansion)
    - **Stdin not supported**: SFF is a binary format that requires seeking, so `-` and `/dev/stdin` are not allowed
- `include_filepath` (BOOLEAN, optional, default false): Add filepath column to output
- `trim` (BOOLEAN, optional, default true): Apply quality and adapter clip positions from the SFF header to trim sequences and quality scores

#### SFF output columns

| Column | Type | Description |
| --- | --- | --- |
| `sequence_index` | BIGINT | 1-based sequential index per file (resets to 1 for each file) |
| `read_id` | VARCHAR | Read name from the SFF read header |
| `comment` | VARCHAR, nullable | Always NULL (SFF format has no comment field) |
| `sequence1` | VARCHAR | DNA sequence (trimmed by default) |
| `sequence2` | VARCHAR, nullable | Always NULL (SFF is single-end only) |
| `qual1` | UINT8[], nullable | Quality scores as array of integers (trimmed by default) |
| `qual2` | UINT8[], nullable | Always NULL (SFF is single-end only) |
| `filepath` | VARCHAR, optional | File path when include_filepath=true |

#### How SFF files are read

- Schema matches `read_fastx` for `UNION ALL` compatibility
- When `trim=true` (default), quality and adapter clip positions from the SFF header are applied. Overlapping clips produce an empty sequence
- When `trim=false`, the full untrimmed sequence and quality scores are returned
- SFF index blocks (if present) are automatically skipped
- Supports parallel processing (up to 8 threads, one per file)

#### Query SFF reads

```sql
-- Read a single SFF file
SELECT * FROM read_sequences_sff('reads.sff');

-- Read without trimming
SELECT * FROM read_sequences_sff('reads.sff', trim=false);

-- Read multiple SFF files with glob
SELECT * FROM read_sequences_sff('data/*.sff', include_filepath=true);

-- Read multiple SFF files via array
SELECT * FROM read_sequences_sff(['batch1.sff', 'batch2.sff']);

-- Combine SFF and FASTQ data (schemas match)
SELECT sequence_index, read_id, comment, sequence1, sequence2, qual1, qual2
FROM read_sequences_sff('legacy_454.sff')
UNION ALL
SELECT * FROM read_fastx('modern_illumina.fastq');

-- Filter by average quality
SELECT read_id, list_avg(qual1)::INTEGER as avg_qual
FROM read_sequences_sff('reads.sff')
WHERE list_avg(qual1) >= 30;
```

#### SFF notes

- The `comment`, `sequence2`, and `qual2` columns are always NULL for SFF files
- The `sequence_index` resets to 1 for each file. Use `include_filepath=true` to distinguish sequences from different files
- Stdin is not supported because SFF is a binary format that requires file seeking
<!-- END REFERENCE: read_sequences_sff -->

<!-- BEGIN REFERENCE: read_sra -->
### SRA

Read NCBI SRA archives (`.sra` files) with `read_sra`.

The SRA stores a run as *spots*: one spot is one sequenced fragment, with all its reads (both mates of a pair, plus any barcode or index reads). The rows are exactly what `fasterq-dump` writes for the same file: the same reads, bases, qualities, spot names and order. Rendering them back to FASTQ gives `fasterq-dump`'s files byte for byte. miint decodes the archive itself; it does not use or need the SRA Toolkit. To read runs straight from NCBI's cloud copy by accession, use [`read_ncbi_sra_sequences`](insdc_ncbi.md#read-sra-runs).

**Basic example:**

```sql
SELECT * FROM read_sra('SRR4424282.sra');
```

#### SRA parameters

- `path` (VARCHAR or VARCHAR[]): Path to `.sra` file(s) or a glob pattern
    - **Glob patterns**: a single VARCHAR containing `*`, `?` or `[` is expanded and sorted alphabetically
    - **Arrays**: VARCHAR[] elements are literal paths (no glob expansion)
    - Remote paths (`https://`, `s3://`) are read through `httpfs` by many concurrent byte-range requests, as [`read_ncbi_sra_sequences`](insdc_ncbi.md#read-sra-runs) reads a run, as many at once as DuckDB's `threads` setting allows (at most 32)
    - **Stdin not supported**: an `.sra` file is read at random positions
- `split` (VARCHAR, optional, default `'split_3'`): How reads are laid out, matching `fasterq-dump`'s modes
    - `'split_3'` (`--split-3`): one row per spot. A spot with two biological reads fills `sequence1`/`qual1` and `sequence2`/`qual2`; a spot with fewer (what `fasterq-dump` writes to its unpaired file) fills `sequence1` only. Technical reads (barcodes, indexes) are always skipped. A run described as paired, by its archive or by ENA, can hold some or only such spots, so filtering on `sequence2 IS NOT NULL` keeps the pairs and drops the rest.
    - `'spot'` (`--split-spot`): one row per read, with its position in the spot in `read_number`
- `include_technical` (BOOLEAN, optional, default false): With `split => 'spot'`, also return technical reads (`--include-technical`). Combined with `'split_3'` it is an error: `fasterq-dump` switches to another layout in that case, with only a notice on stderr.
- `include_filepath` (BOOLEAN, optional, default false): Add a `filepath` column

#### SRA output columns

The columns are `read_fastx`'s, with `read_ena_sequences`' `run_accession`, and `read_number` under `'spot'`:

- `sequence_index` (BIGINT): 1-based row number within its run, with no gaps, as in `read_fastx` and `read_ena_sequences`. It is not the spot number: a spot that yields no row leaves no gap, and under `'spot'` each read of a spot gets its own number. The spot number is in `read_id`.
- `read_id` (VARCHAR): `<run>.<spot>` (`fasterq-dump`'s `$ac.$si`), the run taken from the file name with `.sra`/`.sralite` removed
- `comment` (VARCHAR): The rest of `fasterq-dump`'s defline: the spot name, then `length=` and read 1's length (e.g. `M00763:72:000000000-KK57D:1:1101:15586:1335 length=251`). Just `length=<n>` for runs that store no names.
- `sequence1` (VARCHAR): Read 1's bases
- `sequence2` (VARCHAR, nullable): Read 2's bases under `'split_3'`; NULL for an unpaired spot and always under `'spot'`
- `qual1` (UTINYINT[]): Read 1's phred qualities, capped at 93 as `fasterq-dump` prints them
- `qual2` (UTINYINT[], nullable): Read 2's qualities, NULL when `sequence2` is
- `run_accession` (VARCHAR): The run, as at the start of `read_id`. The `.sra` file does not record the sample or experiment; join with `read_ena(...)` for those
- `read_number` (UTINYINT, `'spot'` only): The read's position in its spot, 1-based, counting technical reads (`fasterq-dump`'s `/N` suffix)
- `filepath` (VARCHAR, optional): The file each row came from, when `include_filepath => true`

#### How SRA files are read

- Runs are returned in the order given (globs sorted), spots in ascending order, decoded in parallel across threads. The unit of parallel work is a range of spots, 131072 by default; `SET miint_sra_spots_per_unit = n` changes it (0 restores the default)
- Every stored checksum is verified, and the archive's structure is checked as it is read: a blob that fails its checksum, or damage that breaks the structure, raises an `IOException` naming the run. Not every column stores checksums and the spot-name index has none, so some damage changes reads without an error, as it does for `fasterq-dump`. To check a downloaded file whole, compare its md5 with the one NCBI's SRA Data Locator gives (`https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=<run>`)
- A remote run that cannot be fetched, when it is opened or partway through, fails with httpfs's error reworded to name the run (`read_sra: <run>: ...`). The error keeps what httpfs's error carried: an HTTP failure stays an `HTTPException`, with the response's status as `status_code` in its extra info, so a caller can tell a missing object (404) from a transient failure (503) without parsing the message. In Python, `except duckdb.HTTPException as e:` gives `e.status_code`; `HTTPException` is an `IOException`, so `except duckdb.IOException` still catches it. A failure with no HTTP response, such as a refused connection, is an `IOException`
- Opening a run reads its indexes into memory, its spot-name index included, before any of its spots are returned; DuckDB's `memory_limit` does not count them
- `read_fastx` over `fasterq-dump`'s output returns the same rows: for split-3, `read_fastx('x_1.fastq', sequence2 => 'x_2.fastq')` plus the unpaired `x.fastq`

**What is read and what is refused:**

Supported are runs submitted as reads, without alignments: Illumina runs, runs loaded from FASTQ on any platform (PacBio and Nanopore included), and runs loaded from unaligned BAM. Runs stored with their alignments (cSRA) are not: they are common among SARS-CoV-2 and influenza surveillance runs, and occur among other kinds of run too. Each other kind fails with an `InvalidInputException` saying what the run is, whether or not other files are being read:

- cSRA: reads stored against alignments (a `PRIMARY_ALIGNMENT` table, or reads compressed against a reference)
- SRA Lite (`.sralite`, or a run converted to it): original qualities removed
- PacBio or Nanopore databases with a `CONSENSUS`, `ZMW_METRICS` or `PASSES` table
- Tables written by older platform-specific loaders (e.g. the 454, Ion Torrent and Helicos loaders), and storage features not seen in current public runs. Data from those platforms loaded from FASTQ or BAM is read like any other
- Archives with storage far outside what public runs use: a table of contents over 64 MiB, nesting more than 32 directories deep or holding more than 64 MiB of paths, or a block of values that would decode to more than 2 GiB
- Spot names that are not valid UTF-8 (a run storing Latin-1 names, for example)
- Under `'split_3'`, a spot with more than two biological reads, which a paired row cannot hold: use `split => 'spot'`
- A one-read spot whose stored read length is 0 although it has bases (`IOException`). `fasterq-dump` writes such a spot whole; none of the runs tested has one

#### Read and convert SRA runs

```sql
-- Paired reads of a local run
SELECT read_id, sequence1, sequence2 FROM read_sra('SRR4424282.sra');

-- Every read on its own, technical reads included
SELECT read_id, read_number, sequence1
FROM read_sra('SRR6016450.sra', split => 'spot', include_technical => true);

-- Several runs
SELECT * FROM read_sra(['SRR4424282.sra', 'DRR501055.sra'], include_filepath => true);

-- Write the pairs back out as FASTQ, one file per mate, and the unpaired spots to a third file,
-- as fasterq-dump --split-3 does. One COPY cannot take both: it refuses a mix of paired and
-- single-end rows.
COPY (SELECT * FROM read_sra('SRR24770212.sra') WHERE sequence2 IS NOT NULL)
TO 'SRR24770212_{ORIENTATION}.fastq' (FORMAT FASTQ);
COPY (SELECT * FROM read_sra('SRR24770212.sra') WHERE sequence2 IS NULL)
TO 'SRR24770212.fastq' (FORMAT FASTQ);
```

COPY's deflines carry `read_id` only, not the spot name and `length=` of `fasterq-dump`'s.

#### Citing the SRA

- Cite the SRA as: Leinonen R, Sugawara H, Shumway M. The Sequence Read Archive. *Nucleic Acids Res.* 2011;39:D19–D21. doi:10.1093/nar/gkq1019
<!-- END REFERENCE: read_sra -->

<!-- BEGIN REFERENCE: read_mzml -->
### mzML and mzXML

Read mzML and mzXML mass spectrometry spectra, one row per spectrum with its metadata and peak arrays, and mzML chromatograms with `read_mzml_chromatograms`.

**Basic example:**

```sql
SELECT * FROM 'spectra.mzML';
SELECT * FROM 'spectra.mzXML';

-- To read chromatograms, call the reader explicitly.
SELECT * FROM read_mzml_chromatograms('spectra.mzML');
```

#### mzML and mzXML parameters

Note the parameters for `read_mzml` and `read_mzxml` are the same.

- `filename` (VARCHAR or VARCHAR[]): Path to mzML file(s) or glob pattern
- `include_filepath` (BOOLEAN, default false): Add a `filepath` column

#### mzML and mzXML output columns

Note the output schema for `read_mzml` and `read_mzxml` are the same.

| Column | Type | Description |
|--------|------|-------------|
| `spectrum_index` | INTEGER | 0-based spectrum position |
| `spectrum_id` | VARCHAR | Spectrum identifier from file |
| `scan_number` | INTEGER | Scan number (extracted from spectrum_id, nullable) |
| `ms_level` | INTEGER | MS level (1, 2, ...) |
| `retention_time` | DOUBLE | Retention time in minutes (nullable) |
| `spectrum_type` | VARCHAR | "centroid" or "profile" (nullable) |
| `polarity` | VARCHAR | "positive" or "negative" (nullable) |
| `base_peak_mz` | DOUBLE | m/z of base peak (nullable) |
| `base_peak_intensity` | DOUBLE | Intensity of base peak (nullable) |
| `total_ion_current` | DOUBLE | Total ion current (nullable) |
| `lowest_mz` | DOUBLE | Lowest observed m/z (nullable) |
| `highest_mz` | DOUBLE | Highest observed m/z (nullable) |
| `default_array_length` | INTEGER | Number of peaks |
| `precursor_mz` | DOUBLE | Precursor m/z for MS2+ (nullable) |
| `precursor_charge` | INTEGER | Precursor charge state (nullable) |
| `precursor_intensity` | DOUBLE | Precursor intensity (nullable) |
| `isolation_window_target` | DOUBLE | Isolation window center (nullable) |
| `isolation_window_lower` | DOUBLE | Isolation window lower offset (nullable) |
| `isolation_window_upper` | DOUBLE | Isolation window upper offset (nullable) |
| `activation_method` | VARCHAR | "CID", "HCD", "ETD" (nullable) |
| `collision_energy` | DOUBLE | Collision energy (nullable) |
| `mz_array` | DOUBLE[] | Array of m/z values |
| `intensity_array` | DOUBLE[] | Array of intensity values |
| `filter_string` | VARCHAR | Instrument filter string (nullable) |
| `scan_window_lower` | DOUBLE | Scan window lower bound (nullable) |
| `scan_window_upper` | DOUBLE | Scan window upper bound (nullable) |
| `ms1_scan_index` | INTEGER | spectrum_index of parent MS1 scan (nullable) |

Chromatogram output schema:

| Column | Type | Description |
|--------|------|-------------|
| `chromatogram_index` | INTEGER | 0-based chromatogram position |
| `chromatogram_id` | VARCHAR | Chromatogram identifier |
| `chromatogram_type` | VARCHAR | "TIC", "BPC", "SRM", "SIC" (nullable) |
| `precursor_mz` | DOUBLE | Precursor m/z (nullable) |
| `product_mz` | DOUBLE | Product m/z (nullable) |
| `time_array` | DOUBLE[] | Array of time values |
| `intensity_array` | DOUBLE[] | Array of intensity values |

#### Query mzML and mzXML spectra

The examples below are interchangeable with `read_mzxml`. 

```sql
-- Count spectra by MS level
SELECT ms_level, COUNT(*) FROM read_mzml('sample.mzML') GROUP BY ms_level;

-- Get MS2 spectra with precursor info
SELECT scan_number, precursor_mz, precursor_charge, activation_method
FROM read_mzml('sample.mzML')
WHERE ms_level = 2;

-- Unnest peak arrays for peak-level analysis
SELECT s.spectrum_index, s.ms_level, unnest(s.mz_array) AS mz, unnest(s.intensity_array) AS intensity
FROM read_mzml('sample.mzML') s;

-- Read multiple files
SELECT * FROM read_mzml('data/mzml/*.mzML', include_filepath=true);
```

#### How mzML and mzXML files are read

**Parallel reads and memory:**

`read_mzml`, `read_mzxml` and `read_mzml_chromatograms` read files in parallel, one thread per file, up to DuckDB's `threads` setting. A glob's matches are sorted alphabetically. Rows come out in groups of up to 2,048 records (spectra or chromatograms). A group also closes early at 64 MiB of decoded arrays, counting 16 bytes for each peak (an m/z and an intensity as `DOUBLE`) or chromatogram point (a time and an intensity): a record whose arrays would take the group past 64 MiB waits for the next group, so only a group of one record passes the cap. This keeps profile-mode spectra, with many peaks each, from being held 2,048 at a time. Under the default `preserve_insertion_order`, rows come out file by file, in the order the files are given, and each file's records in `spectrum_index` (or `chromatogram_index`) order. The memory it costs to keep that order while reading several files is as for `read_fastx` ([Memory and parallel reads](#memory-and-parallel-reads)), with this fixed cap in place of `max_batch_bytes`.

**mzML Notes:**

- Stdin is not supported (mzML requires file seeking)
- Supports zlib-compressed and uncompressed binary arrays, 32-bit and 64-bit precision
- Also reads chromatograms via `read_mzml_chromatograms`
- See [Mass Spectrometry & MassQL](massql.md) for higher-level analysis macros

**mzXML Notes:**

- Handles big-endian interleaved binary data (mzXML spec)
- Supports nested `<scan>` elements (child scans emitted before parents). A nested scan's `ms1_scan_index` is the `spectrum_index` of the MS1 scan it is nested in. That index is known only once the MS1 scan closes, so the reader holds an MS1 scan's nested scans in memory until then, beyond the 64 MiB cap if need be. Usually that is one acquisition cycle; a file that nests every scan under one MS1 scan is held whole.
- `scan_number` always populated from the `<scan num>` attribute
- Supports zlib compression, 32-bit and 64-bit precision
<!-- END REFERENCE: read_mzml -->

<!-- BEGIN REFERENCE: read_biom -->
### BIOM

Read BIOM (Biological Observation Matrix) files.

Reading them needs a build that includes [HDF5 support](installation.md#optional-feature-flags).

**Basic example:**

```sql
SELECT * FROM 'observations.biom';
```

#### BIOM parameters

- `filename` (VARCHAR or VARCHAR[]): Path to BIOM file(s) or glob pattern (e.g., `'data/*.biom'`)
    - **Glob patterns**: When a single VARCHAR contains glob characters (`*`, `?`, `[`), files are expanded and sorted alphabetically
    - **Arrays**: VARCHAR[] elements are treated as literal paths (no glob expansion)
- `include_filepath` (BOOLEAN, optional, default false): Add filepath column to output
- `include_index` (BOOLEAN, optional, default false): Add `sample_index` and `feature_index`, each cell's 0-based positions in its file's sample and feature id lists (as [`read_biom_ids`](#read_biom_idspath) gives them). Only the columns a query reads are built, so selecting the indices in place of the ids skips the id text. NULL is an error

#### BIOM output columns

| Column | Type | Description |
| --- | --- | --- |
| `sample_id` | VARCHAR | Sample identifier |
| `feature_id` | VARCHAR | Feature/OGU/OTU/ASV identifier |
| `value` | DOUBLE | Abundance/count value |
| `sample_index`, `feature_index` | INTEGER, optional | Positions in the file's id lists when include_index=true |
| `filepath` | VARCHAR, optional | File path when include_filepath=true |

#### How BIOM files are read

- Reads BIOM format v2.1 files (HDF5-based)
- Returns data in sparse COO (coordinate) format: one row per (sample, feature, value) entry the file stores, as it stores it. A table biom-format writes stores only nonzero counts; an explicit zero or a cell stored twice, as another writer may store them, is returned as stored, not dropped or summed
- Reads up to 4 files at a time, one thread per file
- Supports reading multiple files which are concatenated in the output
- A missing file and a file that is not BIOM are refused (`File not found: <file>`, `File is not a BIOM file: <file>`), and so is stdin (`read_biom: stdin is not supported`): HDF5 reads a file at random offsets. A file HDF5 cannot open or read, being unreadable or damaged, is refused with the file and HDF5's reason (`read_biom: cannot read '<file>': H5Fopen failed: truncated file ...`)

#### Query BIOM tables

```sql
-- Read single BIOM file
SELECT * FROM read_biom('ogu_table.biom');

-- Read multiple BIOM files
SELECT * FROM read_biom(['sample1.biom', 'sample2.biom', 'sample3.biom']);

-- Read all BIOM files matching a glob pattern (sorted alphabetically)
SELECT * FROM read_biom('results/*.biom', include_filepath=true);

-- Glob pattern for batch processing
SELECT sample_id, SUM(value) as total_count
FROM read_biom('batches/batch_*.biom')
GROUP BY sample_id;

-- Include source filepath for each record
SELECT * FROM read_biom('ogu_table.biom', include_filepath=true);

-- Aggregate counts per sample
SELECT sample_id, SUM(value) as total_count
FROM read_biom('ogu_table.biom')
GROUP BY sample_id
ORDER BY total_count DESC;

-- Aggregate counts per feature
SELECT feature_id, SUM(value) as total_abundance
FROM read_biom('ogu_table.biom')
GROUP BY feature_id
ORDER BY total_abundance DESC
LIMIT 10;

-- Filter for specific samples
SELECT feature_id, value
FROM read_biom('ogu_table.biom')
WHERE sample_id IN ('Sample1', 'Sample2', 'Sample3')
ORDER BY value DESC;

-- Count unique features per sample
SELECT sample_id, COUNT(DISTINCT feature_id) as n_features
FROM read_biom('ogu_table.biom')
GROUP BY sample_id;

-- Join with metadata table
CREATE TABLE sample_metadata AS
SELECT 'Sample1' as sample_id, 'Control' as group
UNION ALL SELECT 'Sample2', 'Treatment'
UNION ALL SELECT 'Sample3', 'Treatment';

SELECT sm.group, b.feature_id, SUM(b.value) as group_total
FROM read_biom('ogu_table.biom') b
JOIN sample_metadata sm ON b.sample_id = sm.sample_id
GROUP BY sm.group, b.feature_id
ORDER BY sm.group, group_total DESC;

-- Round-trip: read BIOM, filter, write back to BIOM
COPY (
    SELECT sample_id, feature_id, value
    FROM read_biom('input.biom')
    WHERE value >= 10.0  -- Filter low abundance features
) TO 'filtered.biom' (FORMAT BIOM, COMPRESSION 'gzip');

-- Convert BIOM to CSV
COPY (
    SELECT * FROM read_biom('ogu_table.biom')
    ORDER BY sample_id, feature_id
) TO 'ogu_table.csv' (HEADER, DELIMITER ',');

-- Read multiple files and track source
SELECT filepath, sample_id, COUNT(*) as n_features, SUM(value) as total_count
FROM read_biom(['batch1.biom', 'batch2.biom', 'batch3.biom'], include_filepath=true)
GROUP BY filepath, sample_id
ORDER BY filepath, sample_id;
```

#### BIOM compatibility and performance

**Compatibility:**

- Reads BIOM files created by:
    - QIIME2 (FeatureTable exports)
    - biom-format Python package
    - Woltka
    - This extension's `COPY ... FORMAT BIOM`
- Follows BIOM format specification v2.1
- Only supports HDF5-based BIOM files (not JSON format)

**Performance:**

- Efficiently handles large sparse matrices
- Parallel processing enabled by default
- Only the stored entries are read, not the dense matrix
<!-- END REFERENCE: read_biom -->

<!-- BEGIN REFERENCE: read_biom_ids -->
#### `read_biom_ids(path)`

List one BIOM table's sample and observation ids in its file's order, those with no counts included.

```sql
SELECT id FROM read_biom_ids('table.biom') WHERE axis = 'sample' ORDER BY position;
```

##### `read_biom_ids` parameters

| Parameter | Type | Default | Purpose |
| --- | --- | --- | --- |
| `path` | `VARCHAR` | Required | One BIOM table, a BIOM v2.1 HDF5 file as [`read_biom`](#biom) reads. The path is expanded as `read_biom` expands one (a `file:` URI, a leading `~`, a glob), and must name one file: a glob matching several is an error. NULL and stdin are errors. |

##### `read_biom_ids` output columns

| Column | Type | Meaning |
| --- | --- | --- |
| `axis` | `VARCHAR` | `'sample'` or `'observation'`. |
| `position` | `INTEGER` | 0-based position in that axis's id list. |
| `id` | `VARCHAR` | The id. |

##### What `read_biom_ids` lists

Every sample comes first, then every observation, each in the file's order. A sample or observation with no stored entry is listed too, which a long-form `read_biom` read cannot show. Joined on the positions to `read_biom(path, include_index := true)`, it rebuilds the table's matrix and its id lists: the ids in the file's order, those with no counts included. The matrix is the one `read_biom` returns, one row for each entry the file stores, as it stores it: an explicit zero or a cell stored twice is not dropped or summed.

Only the id lists are read, not the matrix. A table with more ids on an axis than an `INTEGER` position can number is refused.
<!-- END REFERENCE: read_biom_ids -->

<!-- BEGIN REFERENCE: read_jplace -->
### jplace

Read jplace phylogenetic placement files: the placements with `read_jplace`, the reference tree with `read_jplace_newick`.

The jplace format stores query sequence placements onto a reference phylogenetic tree, as defined in [Matsen et al. 2012](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0031009).

**Basic example:**

```sql
SELECT * FROM 'placements.jplace';

-- To read the reference tree, call the reader explicitly.
SELECT * FROM read_jplace_newick('placements.jplace');
```

#### jplace parameters

- `path` (VARCHAR): Path to jplace file(s), supports glob patterns (e.g., `'data/*.jplace'`). gzip (`.gz`) and zstd (`.zst`) files are read as `read_json` reads them; zstd is read through DuckDB's parquet extension, so parquet must be loaded or loadable.
- `read_jplace_newick` also takes a list of literal paths (VARCHAR[], no glob expansion), and `include_filepath` (BOOLEAN, optional, default false) to add a `filepath` column.

#### jplace output columns

For `read_jplace`, the output schema is:

- `fragment` (VARCHAR): Fragment/sequence name (from `nm` or `n` field)
- `edge_num` (INTEGER): Edge number in the reference tree where placement occurs
- `likelihood` (DOUBLE): Log likelihood of the placement
- `like_weight_ratio` (DOUBLE): Likelihood weight ratio (proportion of total likelihood)
- `distal_length` (DOUBLE): Distance from distal end of edge to placement point
- `pendant_length` (DOUBLE): Pendant branch length (branch to the placed sequence)
- `filepath` (VARCHAR): Source file path

For `read_jplace_newick`, the output schema is consistent with `read_newick`:

- `node_index` (BIGINT): 0-based index of node in tree, in the same postorder numbering as `read_newick` (see [Newick](#newick), "Node numbering")
- `name` (VARCHAR): Node label (empty string for unlabeled internal nodes)
- `branch_length` (DOUBLE, nullable): Branch length
- `edge_id` (BIGINT, nullable): Edge identifier from `{n}` syntax, or `[n]`, read as `read_newick` reads it ([Newick](#newick), "Edge numbers written `[N]`")
- `parent_index` (BIGINT, nullable): Parent node's node_index (NULL for root)
- `is_tip` (BOOLEAN): Whether node is a tip/leaf
- `filepath` (VARCHAR, optional): File path when include_filepath=true

#### How jplace files are read

`read_jplace` specific items:

- Returns only the best placement (first in `p` array) for each fragment
- Supports both `nm` (named multiplicities) and `n` (names) formats

`read_jplace_newick` specific items:

- Reads the `"tree"` field from each jplace JSON file and parses it as Newick. The tree string's JSON escapes are decoded, `\uXXXX` included, so a name a writer escaped (Python's `json.dump` escapes every non-ASCII character) reads as written; an invalid escape, an unpaired surrogate, a `\u0000` escape, an unescaped control character or an unterminated string is an error
- The field is found by searching the file's text for the first `"tree"` key, not by parsing the JSON document: a `"tree"` key earlier in the file, such as one inside `metadata`, is taken in its place when its value is a string and makes the read fail when it is not, and a placement named `tree` written before the key makes the read fail. The whole file is held in memory while the tree is read
- Schema is UNION ALL-compatible with `read_newick`

General items:

- Supports glob patterns for reading multiple files
- Requires the json extension (automatically loaded)

#### Query jplace placements and trees

```sql
-- Read a single jplace file
SELECT * FROM read_jplace('placements.jplace');

-- Read multiple jplace files with glob pattern
SELECT * FROM read_jplace('results/*.jplace');

-- Filter placements by likelihood weight ratio
SELECT fragment, edge_num, like_weight_ratio
FROM read_jplace('placements.jplace')
WHERE like_weight_ratio > 0.5
ORDER BY like_weight_ratio DESC;

-- Count placements per edge
SELECT edge_num, COUNT(*) AS num_placements
FROM read_jplace('placements.jplace')
GROUP BY edge_num
ORDER BY num_placements DESC;

-- Aggregate placements from multiple files
SELECT filepath, COUNT(*) AS num_fragments
FROM read_jplace('batch_*.jplace')
GROUP BY filepath;

-- Find high-confidence placements
SELECT fragment, edge_num, likelihood, like_weight_ratio
FROM read_jplace('placements.jplace')
WHERE like_weight_ratio >= 0.9;

-- Join with edge metadata (if available)
CREATE TABLE edge_taxa AS
SELECT 0 AS edge_num, 'Bacteria' AS taxon
UNION ALL SELECT 1, 'Archaea'
UNION ALL SELECT 2, 'Eukarya';

SELECT p.fragment, e.taxon, p.like_weight_ratio
FROM read_jplace('placements.jplace') p
JOIN edge_taxa e ON p.edge_num = e.edge_num;

-- Extract the reference tree from a jplace file
SELECT * FROM read_jplace_newick('placements.jplace');

-- Get tip names from the reference tree
SELECT name FROM read_jplace_newick('placements.jplace')
WHERE is_tip = true;

-- Combine with placement data for a full workflow
CREATE TABLE ref_tree AS
SELECT * FROM read_jplace_newick('placements.jplace');

CREATE TABLE placements AS
SELECT fragment AS fragment_id, edge_num::BIGINT AS edge_id,
       like_weight_ratio, distal_length, pendant_length
FROM read_jplace('placements.jplace');

-- Now use tree_resolve_placement to insert placements into the tree
SELECT * FROM tree_resolve_placement('ref_tree', 'placements');

-- Compare trees across multiple jplace files
SELECT filepath, COUNT(*) AS num_nodes,
       COUNT(*) FILTER (WHERE is_tip) AS num_tips
FROM read_jplace_newick('results/*.jplace', include_filepath=true)
GROUP BY filepath;
```

#### jplace format notes and compatibility

**jplace Format Notes:**

- Standard format for phylogenetic placement tools (pplacer, EPA-ng, etc.)
- The `fields` array in the file defines column order: typically `[edge_num, likelihood, like_weight_ratio, distal_length, pendant_length]`
- Multiple placements per fragment are supported in the format, but this function returns only the best (first) placement
- The `nm` field contains `[[name, multiplicity], ...]` pairs; `n` field contains simple name arrays

**Compatibility:**

- Reads jplace files created by:
    - pplacer
    - EPA-ng
    - SEPP
    - Other tools following the jplace specification

**Implementation note:** `read_jplace` is implemented as a DuckDB macro using `read_json` with JSON path extraction.
<!-- END REFERENCE: read_jplace -->

<!-- BEGIN REFERENCE: read_newick -->
### Newick

Read Newick phylogenetic tree files and return a table with one row per node.

**Basic example:**

```sql
SELECT * FROM 'tree.nwk';
```

#### Newick parameters

- `filename` (VARCHAR or VARCHAR[]): Path to Newick file(s), glob pattern (e.g., `'data/*.nwk'`), or `-` / `/dev/stdin` for standard input
    - **Glob patterns**: When a single VARCHAR contains glob characters (`*`, `?`, `[`), files are expanded and sorted alphabetically
    - **Arrays**: VARCHAR[] elements are treated as literal paths (no glob expansion)
- `include_filepath` (BOOLEAN, optional, default false): Add filepath column to output

#### Newick output columns

| Column | Type | Description |
| --- | --- | --- |
| `node_index` | BIGINT | 0-based index of node in tree, in postorder (see "Node numbering" below) |
| `name` | VARCHAR | Node label (empty string for unlabeled internal nodes) |
| `branch_length` | DOUBLE, nullable | Branch length (NULL if not specified in file) |
| `edge_id` | BIGINT, nullable | Edge identifier from jplace format `{n}` syntax, or `[n]` (see "Edge numbers written `[N]`" below); NULL if not specified |
| `parent_index` | BIGINT, nullable | Parent node's node_index (NULL for root) |
| `is_tip` | BOOLEAN | Whether node is a tip/leaf (has no children) |
| `filepath` | VARCHAR, optional | File path when include_filepath=true |

#### How Newick files are read

- Parses standard Newick format including:
    - Node names (quoted or unquoted)
    - Branch lengths (`:0.123`)
    - Edge identifiers for jplace compatibility (`{0}`, `{1}`, etc.), and the same numbers written `[0]`, `[1]`
- Supports gzip-compressed files (auto-detected from `.gz` extension)
- Supports stdin input using `-` or `/dev/stdin` (single file only)
- Returns exactly one row per node in the tree
- Root node has `parent_index = NULL`

**Edge numbers written `[N]`:** some jplace files number a tree's edges `[N]` rather than `{N}`, so `read_newick`
reads both, as [`read_jplace_newick`](#jplace) does. A jplace's tree saved to a `.nwk` file then
reads with the edge numbers its placements name.

- A comment that is only digits is the edge number where a `{N}` would be: after the branch length, or after the
  label when there is no length. `((A:0.1[0],B:0.2[1]):0.3[2]);` gives A 0, B 1 and their parent 2, and
  `([0],[1]);` numbers its two unlabelled tips 0 and 1.
- A `{N}` on the same node wins over any `[N]` there, in either order; the `[N]` are then comments.
- Two such numbers in that place, with no `{N}`, are an error, and so is one too large for a 64-bit integer.
- Every other comment is dropped: one with anything but digits (a sign, a point, a space, NHX's `[&&NHX:...]`), one
  nested in another comment, and numbers before a `(`, a `:` or a label, however many and however large. A bracket
  inside a quoted label is part of the name: `'x[7]'` is named `x[7]`. `read_jplace_newick` instead refuses a number
  before a `(`, a `:` or a label, since a placement could not join to the edge it was meant to number.
- A tree that puts other numbers there, such as support values written `[95]`, gets them as `edge_id`. They can
  then be on only some nodes, or repeat. Before joining placements on `edge_id`, or numbering a tree only when it
  has no edge numbers, check that every edge has one and no two share it:
  `SELECT count(*) FILTER (edge_id IS NULL), count(edge_id) - count(DISTINCT edge_id) FROM read_newick('t.nwk') WHERE parent_index IS NOT NULL`.

#### Newick node numbering and tree tables

**Node numbering:** `node_index` is a postorder numbering, and code may rely on it:

- every node's children come before it, and every subtree occupies a contiguous range of indices ending at its
  root, so a node with `d` descendants has exactly the indices `node_index - d` to `node_index - 1` below it;
- siblings are numbered in their Newick (left-to-right) order;
- the root is last, so indices run from 0 to the node count minus 1;
- with several files, each tree is numbered from 0 on its own.

For `((A,B)C,(D,E)F)G;` the indices are A 0, B 1, C 2, D 3, E 4, F 5, G 6. [`shear_tree`](phylogeny.md#shear-subset-to-tips)
keeps this order, and so does [`tree_insert_name_holders`](phylogeny.md#name-holders), which numbers each holder
right after its tip; `tree_resolve_multifurcations` and `tree_resolve_placement` append the nodes they create, and
[`tree_reroot`](phylogeny.md#reroot) numbers each node on the path it reverses before the node now below it, so
their output is not postorder.

**Tree tables:** the functions that take a tree read it from a table or view in this schema, so a tree can be built in
SQL or persisted (in Parquet, say) as well as read from Newick.

- `name` holds the nodes' names, which are ids, such as a tip's feature id: VARCHAR, BIGINT or UUID, the types a
  `read_id` takes. The functions that take a tree and return one, such as
  [`shear_tree`](phylogeny.md#shear-subset-to-tips), return `name` in the type it came in, so tip ids keep their
  type, and refuse a `name` of another type (cast it).
- Text labels, such as taxonomy names on internal nodes, go in an optional `label` column (VARCHAR), so that a tree
  with BIGINT or UUID tip ids can still carry them. The functions that take a tree and return one return `label`
  when the input has it: each node keeps its label, and the nodes a function creates have none (NULL). The exceptions
  are the functions that change labels: [`tree_decorate`](taxonomy.md#decorate-with-a-taxonomy) replaces them,
  [`tree_promote_to_multifurcation`](phylogeny.md#promote-to-multifurcation) moves them between nodes (in a VARCHAR
  tree without `label`, within the internal names it reads them from), and [`tree_reroot`](phylogeny.md#reroot)
  clears them, with the names, on the nodes whose clades it changes.
- An unnamed node's `name` is `''` in a VARCHAR tree, as `read_newick` writes it, and NULL in a BIGINT or UUID tree.
- The functions that take a tree and return one hold an unspecified length as NaN, so a NaN `branch_length` comes
  back NULL, and a VARCHAR tree's NULL `name` comes back `''`. `tree_decorate` returns each length as it was read.
- Newick holds one label per node, so `read_newick` puts every node's text in `name` and returns no `label`.
  [`COPY ... (FORMAT NEWICK)`](writing.md#newick) writes a node's `label` where its `name` is NULL or `''`, so a
  tree written out and read back has its labels in `name`.

#### Query Newick trees

```sql
-- Read a single Newick file
SELECT * FROM read_newick('tree.nwk');

-- Get tip names only
SELECT name FROM read_newick('tree.nwk')
WHERE is_tip = true;

-- Count nodes in tree
SELECT COUNT(*) AS total_nodes,
       COUNT(*) FILTER (WHERE is_tip) AS tips,
       COUNT(*) FILTER (WHERE NOT is_tip) AS internal_nodes
FROM read_newick('tree.nwk');

-- Read tree with edge IDs (jplace format)
SELECT name, edge_id, branch_length
FROM read_newick('reference.nwk')
WHERE edge_id IS NOT NULL;

-- Read multiple trees with glob pattern
SELECT filepath, COUNT(*) AS num_nodes
FROM read_newick('trees/*.nwk', include_filepath=true)
GROUP BY filepath;

-- Read gzip-compressed tree
SELECT * FROM read_newick('tree.nwk.gz');

-- Read from stdin
SELECT * FROM read_newick('/dev/stdin');

-- Find the root node
SELECT * FROM read_newick('tree.nwk')
WHERE parent_index IS NULL;

-- Each tip's depth (number of edges from the root), deepest first
CREATE TABLE tree AS SELECT * FROM read_newick('tree.nwk');
SELECT t.name, d.depth
FROM tree_node_depths('tree') d JOIN tree t USING (node_index)
WHERE t.is_tip
ORDER BY d.depth DESC;
```

#### Newick standard input and format notes

**Stdin limitations:**

- Cannot be used in multi-file arrays (e.g., `['/dev/stdin', 'file.nwk']` will error)
- User must know the format of their stdin data

**Newick Format Notes:**

- Standard format for representing phylogenetic trees as text
- Parentheses denote tree structure: `(A,B)` means A and B share a parent
- Colons precede branch lengths: `A:0.1` means tip A with branch length 0.1
- Semicolons terminate the tree: `(A,B);`
- Edge IDs in braces are an extension for jplace: `A:0.1{0}` has edge_id 0
<!-- END REFERENCE: read_newick -->

<!-- BEGIN REFERENCE: read_gff -->
### GFF

Read GFF3 (General Feature Format) annotation files. GFF is a standard format for genomic feature annotations including genes, transcripts, exons, and other biological features.

```sql
SELECT * FROM 'annotations.gff3';
```

#### GFF parameters

- `path` (VARCHAR): Path to GFF/GFF3 file. gzip (`.gz`) and zstd (`.zst`) files are read as `read_csv` reads them; zstd is read through DuckDB's parquet extension, so parquet must be loaded or loadable.

#### GFF output columns

| Column | Type | Description |
| --- | --- | --- |
| `seqid` | VARCHAR | Sequence/chromosome identifier |
| `source` | VARCHAR | Annotation source (e.g., 'NCBI', 'Ensembl') |
| `type` | VARCHAR | Feature type (e.g., 'gene', 'mRNA', 'exon', 'CDS') |
| `position` | INTEGER | 1-based start position |
| `stop_position` | INTEGER | 1-based **half-open** end position — i.e. GFF3's `end` **+ 1**. See [Coordinate conventions](#coordinate-conventions) below. |
| `score` | DOUBLE, nullable | Feature score (NULL if '.') |
| `strand` | VARCHAR, nullable | Strand ('+', '-', or NULL if '.') |
| `phase` | INTEGER, nullable | CDS phase (0, 1, 2, or NULL if '.') |
| `attributes` | MAP(VARCHAR, VARCHAR) | Parsed key-value attributes |

#### How GFF files are read

- Reads tab-delimited GFF3 format files
- Skips comment and directive lines (those starting with '#'); a '#' later in a line is kept as data
- Every line, comment lines included, must be UTF-8 and have at most nine tab-separated fields; a line that breaks either fails the scan. GFF3 has no quoting, so '"' is an ordinary character
- A carriage return is read as a line ending, so CRLF files read; one inside a line fails the scan ([#396](https://github.com/the-miint/duckdb-miint/issues/396)). The Prodigal CLI writes one into each `# Sequence Data` comment when its FASTA has CRLF line endings; strip them first (`tr -d '\r'`)
- Converts '.' to NULL for score, strand, and phase fields
- Parses the attributes column (semicolon-separated key=value pairs) into a SQL MAP
- Percent-decodes (`%XX`) attribute keys and values per the GFF3 spec (e.g. `%3D` → `=`, `%2C` → `,`, `%3B` → `;`, `%26` → `&`); the value is everything after the first `=`, so a raw `=` inside a value is preserved rather than truncated
- Supports standard GFF3 specification

#### Query GFF annotations

```sql
-- Read a GFF file
SELECT * FROM read_gff('annotations.gff');

-- Extract genes only
SELECT seqid, position, stop_position, attributes['ID'] AS gene_id, attributes['Name'] AS gene_name
FROM read_gff('annotations.gff')
WHERE type = 'gene';

-- Find protein-coding genes
SELECT seqid, position, stop_position, attributes
FROM read_gff('annotations.gff')
WHERE type = 'gene' AND attributes['biotype'] = 'protein_coding';

-- Get feature counts by type
SELECT type, COUNT(*) AS count
FROM read_gff('annotations.gff')
GROUP BY type
ORDER BY count DESC;

-- Find genes on the plus strand
SELECT attributes['ID'] AS gene_id, attributes['Name'] AS gene_name
FROM read_gff('annotations.gff')
WHERE type = 'gene' AND strand = '+';

-- Calculate feature lengths (half-open: no + 1)
SELECT type,
       AVG(stop_position - position) AS avg_length,
       MIN(stop_position - position) AS min_length,
       MAX(stop_position - position) AS max_length
FROM read_gff('annotations.gff')
GROUP BY type;

-- Extract CDS features with phase information
SELECT seqid, position, stop_position, phase, attributes['Parent'] AS parent_transcript
FROM read_gff('annotations.gff')
WHERE type = 'CDS' AND phase IS NOT NULL;

-- Find features overlapping the window [1000, 5000].
-- stop_position is half-open, so the end test is strict (>): an interval whose
-- stop_position equals 1000 ends just before the window and does not overlap it.
SELECT type, position, stop_position, attributes['ID'] AS feature_id
FROM read_gff('annotations.gff')
WHERE seqid = 'chr1'
  AND position <= 5000
  AND stop_position > 1000
ORDER BY position;

-- Access nested attributes
SELECT seqid,
       type,
       attributes['ID'] AS id,
       attributes['Parent'] AS parent,
       attributes['Name'] AS name
FROM read_gff('annotations.gff')
WHERE type = 'exon';

-- Join genes with their transcripts
SELECT g.attributes['ID'] AS gene_id,
       g.attributes['Name'] AS gene_name,
       t.attributes['ID'] AS transcript_id
FROM read_gff('annotations.gff') g
JOIN read_gff('annotations.gff') t
  ON t.attributes['Parent'] = g.attributes['ID']
WHERE g.type = 'gene' AND t.type = 'mRNA';
```

#### GFF3 attributes, format and compatibility

**Attribute Parsing:**
The `attributes` column is automatically parsed from GFF format (semicolon-separated key=value pairs) into a DuckDB MAP:

- Input: `ID=gene1;Name=TEST1;biotype=protein_coding`
- Output: `{'ID': 'gene1', 'Name': 'TEST1', 'biotype': 'protein_coding'}`

**GFF3 Format Notes:**

- Coordinates **in the file** are 1-based and inclusive (both start and end). miint normalizes them on read — see [Coordinate conventions](#coordinate-conventions).
- Strand: '+' (forward), '-' (reverse), '.' (unknown/not applicable)
- Phase: Indicates position within codon (0, 1, or 2) for CDS features
- A line starting with '#' is a comment or a directive (such as '##gff-version'). GFF3 has no end-of-line comments, and a seqid must escape '#', so a '#' later in a line, such as in an attribute value, is data.
- The 9th column (attributes) may be empty; a feature line must carry the 8 mandatory fields
- **The GFF3 sequence section is honoured**: content after a `##FASTA` directive is not returned as feature rows. prokka and bakta always append the genome, so this is the common case. A feature line carrying only *some* of the 8 mandatory fields is a malformed GFF line and raises an error rather than being silently dropped, as does a feature line with an empty seqid, a start or end that is not an integer, or a score or phase that is neither a number nor `.`, whichever columns the query selects or filters on. (A query that stops early, such as one with `LIMIT`, may finish before reaching it.)

**Use Cases:**

- **Gene annotation analysis**: Extract genes, transcripts, exons from genome annotations
- **Feature filtering**: Select specific feature types or genomic regions
- **Structural analysis**: Calculate feature lengths, count features, analyze distributions
- **Hierarchical queries**: Join parent-child relationships (gene -> transcript -> exon)
- **Integration**: Combine annotations with alignment data or other genomic datasets

**Compatibility:**

- Supports GFF3 format specification
- Compatible with annotations from:
    - NCBI RefSeq
    - Ensembl
    - GENCODE
    - Other standard GFF3 producers

**Implementation note:** Implemented as a DuckDB macro using `read_csv` with GFF-specific parsing.
<!-- END REFERENCE: read_gff -->

<!-- BEGIN REFERENCE: parse_gff_attributes -->
#### `parse_gff_attributes(kvp_string)`

Parse a GFF3 attribute string into a map of keys to values.

`read_gff` applies this macro to column 9. You can also call it directly.

**Parameters:**

- `kvp_string` (VARCHAR): A semicolon-separated `key=value` string (a GFF3 column-9 value).

**Returns:** `MAP(VARCHAR, VARCHAR)` — the parsed key/value pairs.

```sql
SELECT parse_gff_attributes('ID=gene1;Name=TEST1;biotype=protein_coding');
-- {'ID': 'gene1', 'Name': 'TEST1', 'biotype': 'protein_coding'}
```

- Access values using bracket notation: `attributes['ID']`
<!-- END REFERENCE: parse_gff_attributes -->

<!-- BEGIN REFERENCE: read_hmm -->
### HMMER profile HMMs

Read the profile HMMs in a HMMER model file, as `hmmbuild` writes it and as Pfam and Dfam distribute it.

Call the `read_hmm` table function, or name a `.hmm` or `.hmm.gz` file in `FROM` ([Reading a file by its name](#reading-a-file-by-its-name)). Each row is one whole model: its header, its E-value statistics, its emission and transition probabilities, and its per-node annotation lines.

A table or view of these rows is what [`search_sequences_hmmsearch`](search.md#profile-hmm-search) searches sequences against, as HMMER's `hmmsearch` does, and, for DNA and RNA models, [`search_sequences_nhmmer`](search.md#nucleotide-profile-hmm-search), as `nhmmer` does: select the models you want, and search only those.

**Basic example:**

```sql
SELECT * FROM 'Pfam-A.hmm.gz';

SELECT hmm_name, hmm_accession, hmm_length FROM read_hmm('models/*.hmm');
```

#### HMM parameters

- `filename` (VARCHAR or VARCHAR[]): Path to model file(s), or a glob pattern (e.g., `'models/*.hmm'`)
    - **Glob patterns**: When a single VARCHAR contains glob characters (`*`, `?`, `[`), files are expanded and sorted alphabetically
    - **Arrays**: VARCHAR[] elements are treated as literal paths (no glob expansion)
- `include_filepath` (BOOLEAN, optional, default false): Add a `filepath` column to the output

#### HMM output columns

Each header column is a line of the model's header, which HMMER's documentation describes under the same tag; the model columns, from `match_emissions` on, are its main model section (see **The model's probabilities and per-node lines**, below). A field the model does not have is NULL. So is a negative `NSEQ`, which HMMER3's parser accepts, and a `HMMER2.0` model's `NSEQ 0`: HMMER holds these as unset and does not write them back out (`hmmconvert` drops the line).

| Column | Type | In HMMER's file |
|---|---|---|
| `hmm_name` | VARCHAR | `NAME` |
| `hmm_accession` | VARCHAR | `ACC` |
| `hmm_description` | VARCHAR | `DESC` |
| `hmm_length` | BIGINT | `LENG`, the number of match states |
| `alphabet` | VARCHAR | `ALPH`: `amino`, `DNA` or `RNA`, or HMMER's toy alphabets `coins` and `dice` |
| `format` | VARCHAR | The format tag on the model's first line: `HMMER3/a` to `HMMER3/f`, or `HMMER2.0` |
| `max_instance_length` | BIGINT | `MAXL`, the longest an instance of the model is expected to be, in residues (nhmmer uses it). From `HMMER3/c` on; HMMER skips the line in an older model |
| `sequence_count` | BIGINT | `NSEQ` |
| `effective_sequence_count` | FLOAT | `EFFN` |
| `checksum` | UINTEGER | `CKSUM` |
| `gathering_threshold_sequence`, `gathering_threshold_domain` | FLOAT | `GA`, the per-sequence and per-domain gathering thresholds, in bits |
| `trusted_cutoff_sequence`, `trusted_cutoff_domain` | FLOAT | `TC`, the trusted cutoffs |
| `noise_cutoff_sequence`, `noise_cutoff_domain` | FLOAT | `NC`, the noise cutoffs |
| `consensus` | VARCHAR | The consensus residue of each match state, from the `CONS` column (see below) |
| `msv_mu`, `msv_lambda` | FLOAT | `STATS LOCAL MSV`: the location and slope of the MSV score distribution |
| `viterbi_mu`, `viterbi_lambda` | FLOAT | `STATS LOCAL VITERBI` |
| `forward_tau`, `forward_lambda` | FLOAT | `STATS LOCAL FORWARD` |
| `match_emissions` | FLOAT[][] | Each node's match emission line: a list per node, of one probability per residue |
| `insert_emissions` | FLOAT[][] | Each node's insert emission line, the same way |
| `transitions` | STRUCT(mm, mi, md, im, ii, dm, dd FLOAT)[] | Each node's state transition line |
| `node0_insert_emissions` | FLOAT[] | Node 0's first line: insert state 0's emissions |
| `node0_transitions` | STRUCT(mm, mi, md, im, ii, dm, dd FLOAT) | Node 0's second line: the begin state's and insert state 0's transitions |
| `composition` | FLOAT[] | `COMPO`, one probability per residue |
| `alignment_map` | INTEGER[] | The `MAP` field of each node |
| `reference_annotation` | VARCHAR | The `RF` field of each node |
| `model_mask` | VARCHAR | The `MM` field of each node |
| `consensus_structure` | VARCHAR | The `CS` field of each node |
| `filepath` | VARCHAR | Only with `include_filepath = true` |

HMMER holds the cutoffs, `EFFN`, the statistics and the probabilities as 32-bit floats, and read_hmm returns them as `FLOAT`. The cutoffs, `EFFN` and a HMMER3 model's statistics compare and print as written in the file (`7.2`, where a `DOUBLE` of the same value prints `7.199999809265137`); the probabilities are computed from the file's scores (below). HMMER computes a HMMER3 model's probabilities with the platform's `expf`, so the last bit of one can differ between platforms (Apple's and glibc's math libraries differ for some values).

**The model's probabilities and per-node lines:**

- Each value is a probability as HMMER holds it once it has read the model, not the file's score: a HMMER3 file writes a probability as its negative natural log, and a HMMER2 file as an integer log-odds score in thousandths of a bit. `*`, probability 0, reads as 0.0.
- `match_emissions[k]`, `insert_emissions[k]` and `transitions[k]` are node k, from 1 to `hmm_length`, as the file numbers the nodes. An emission list holds one probability per residue, in Easel's order: `ACDEFGHIKLMNPQRSTVWY` for `amino`, `ACGT` for `DNA`, `ACGU` for `RNA`, `HT` for `coins`, and `123456` for a model whose `ALPH` line says `dice` (its `alphabet` reads `coins`).
- A node's transitions are named as in the file's `m->m m->i m->d i->m i->i d->m d->d` line, where M<sub>k</sub>, I<sub>k</sub> and D<sub>k</sub> are node k's match, insert and delete states: `mm` is M<sub>k</sub> → M<sub>k+1</sub>, `mi` M<sub>k</sub> → I<sub>k</sub>, `md` M<sub>k</sub> → D<sub>k+1</sub>, `im` I<sub>k</sub> → M<sub>k+1</sub>, `ii` I<sub>k</sub> → I<sub>k</sub>, `dm` D<sub>k</sub> → M<sub>k+1</sub>, `dd` D<sub>k</sub> → D<sub>k+1</sub>. After the last node comes the end state and no delete state, so HMMER writes the last node's `md` and `dd` as 0 and its `dm` as 1, and sets them so in a converted `HMMER2.0` model; a HMMER3 model's are read from the file like any other.
- Node 0 is the begin node, B. It has no match state, and so no match emissions; its two lines have columns of their own. `node0_insert_emissions` are insert state 0's emissions. `node0_transitions` are B → M<sub>1</sub> (`mm`), B → I<sub>0</sub> (`mi`), B → D<sub>1</sub> (`md`), I<sub>0</sub> → M<sub>1</sub> (`im`) and I<sub>0</sub> → I<sub>0</sub> (`ii`), then `dm` 1 and `dd` 0, as HMMER writes them for the delete state 0 that does not exist; a HMMER3 model's are read from the file like any other.
- `composition` is the model's average residue composition, as `hmmbuild` computed it: its match and insert emissions, each state's weighted by how often a sequence is expected to pass through it. `hmmsearch`'s composition bias filter uses it. NULL when the model has no `COMPO` line.
- `reference_annotation`, `model_mask` and `consensus_structure` hold one character per node, node k at position k, as `consensus` does. `model_mask` holds the file's character for each node: HMMER treats a node as masked when it is `m`. HMMER reads it from `HMMER3/f` on. `alignment_map` is each node's column in the alignment the model was built from. Each is NULL when the header says `no` (`RF no`, and so on).
- HMMER's binary format, and `hmmbuild`, can also carry a surface accessibility line (`CA`) that no text model file holds; it is not output.

#### How HMM files are read

- Each model is read by HMMER 3.4 itself, one model at a time. So a file may mix format versions and alphabets, which HMMER's own programs refuse, and a model reads the same whichever file it is in.
- A HMMER3 `DNA` or `RNA` model has one value on each of its `GA`, `TC` and `NC` lines; HMMER uses it for both the per-sequence and per-domain columns. A `HMMER2.0` model has two, whatever its alphabet.
- `consensus` is the file's `CONS` column when the model has one (`CONS yes`, in `HMMER3/e` and `HMMER3/f`). Otherwise HMMER computes it from the match emissions, as it does for every older model: each match state's most probable residue, upper case when its probability is at least 0.5 (`amino`) or 0.9 (`DNA`, `RNA`).
- A `HMMER2.0` model is converted as HMMER 3 reads one, the way `hmmconvert` converts it:
    - its E-value statistics are calibrated by HMMER as the model is read. The random seed is fixed, so a model always gets the same values;
    - it has no `EFFN` or `MAXL`. Its `CKSUM` is HMMER2's own checksum, a different one, which HMMER 3 ignores, so `checksum` is NULL;
    - a `Nucleic` alphabet is read as `DNA`;
    - every insert state emits HMMER's background residue frequencies, whatever the file's insert lines say, so each node's `insert_emissions` equal `node0_insert_emissions`;
    - insert state 0 is never entered (`node0_transitions`: `mi` 0, `im` 1, `ii` 0), and the last node's transitions are `mm`, `im` and `dm` 1 and the rest 0. HMMER then renormalizes each distribution;
    - it has no `composition` or `model_mask`.
- For a HMMER3 model, `checksum` is NULL only when the model has no `CKSUM` line; `CKSUM 0` gives 0.
- Lines with no column are not output: `DATE`, `COM`, and HMMER2's `XT`, `NULT`, `NULE` and `EVD` lines and each node's `b->m` and `m->e` scores.
- Blank lines and lines whose first word starts with `#` are skipped, as HMMER skips them. A file of nothing else returns no rows.
- HMMER checks a model's cutoffs, statistics and probabilities. Each must be one finite number, a `HMMER2.0` score an integer, or in a probability field `*` (probability 0); otherwise the model is rejected with a message naming the field, such as `Invalid value on GA line: should be a real number, not xx` or `Invalid match emission on node 1: should be a real number or *, not nan`. A cutoff line may end in `;`, as Pfam writes it. Of the other header numbers, HMMER rejects a `LENG` outside 1 to 1000000, an `EFFN` that is not positive, an `NSEQ` that reads as 0 (a `HMMER2.0` model's `NSEQ 0` itself is NULL), and from `HMMER3/c` on a `MAXL` that is not a whole number from 1 to 20000000. It reads `LENG`, `EFFN` and `NSEQ` by their leading number (`LENG 5x` is 5).
- gzip-compressed files (`.gz`) are decompressed transparently, including multi-member (bgzip) files. Remote paths (`s3://`, `https://`) are read through DuckDB's file system.
- Reads files in parallel, one thread per file, up to DuckDB's `threads` setting. Rows come out in groups of up to 2,048 models, closed early once a group's model text reaches 16 MiB. Under the default `preserve_insertion_order`, the output order, file by file and each file's models in order, and the memory it costs to keep that order while reading several files, are as for `read_fastx` ([Memory and parallel reads](#memory-and-parallel-reads)), with this fixed cap in place of `max_batch_bytes`.
- An empty file returns no rows.
- stdin is not supported.
- Every column of each model is built, whichever columns a query selects: a query of header columns alone still reads and copies every model's probabilities.
- Available in builds with HMMER (`MIINT_ENABLE_HMMER`), which is every build except Windows.

**A model HMMER rejects fails the scan.** The error names the file, the model's number in the file, the line HMMER stopped at, and HMMER's own message:

```
read_hmm: models.hmm: model 2 (line 47): Unrecognized alphabet type custom
```

Among the defects HMMER rejects:

- a first line that is not a format tag, as in a file that is not a HMMER model file at all. read_hmm stops at that line rather than reading on;
- a model cut off before its closing `//`;
- no `NAME`, `LENG`, `ALPH` or `HMM` line; an alphabet HMMER doesn't know; a `GA`, `TC` or `NC` line before `ALPH`;
- an `MM` line in a file older than `HMMER3/f`; a `HMMER2.0` model with no `NULE` line;
- a model longer than 1000000 match states;
- a node line with too few fields;
- a cutoff, statistic or probability that is not a finite number.

read_hmm also rejects a single model of 1 GiB of text or more.

**Differences from HMMER's programs:**

| HMMER | `read_hmm` |
|---|---|
| A model without a field marks it unset, and holds an unset cutoff or statistic as −99999 | NULL |
| `hmmconvert` calibrates a `HMMER2.0` model's statistics | The same calibration, as the model is read |
| A `HMMER3/e` or `HMMER3/f` model saying `CONS no` has no consensus | `consensus` is always filled in: computed when the model has no `CONS` column |
| The file writes each probability as a score (in HMMER3, its negative natural log), `*` for 0 | Probabilities, as HMMER holds them once it has read the model |
| HMMER holds node 0 as a node, with match emissions set by convention | Node 0's insert emissions and transitions in columns of their own, and no match emissions |
| A `HMMER2.0` model is converted to a HMMER3 one as it is read | The converted model's values, not the file's (above) |
| `DATE` and `COM` | Not output |
| Every model of a file must share one alphabet | Each model is read on its own; formats and alphabets may mix |

#### Select and search profile HMMs

```sql
-- Pfam families with a gathering threshold of at least 25 bits
SELECT hmm_accession, hmm_name, gathering_threshold_sequence
FROM read_hmm('Pfam-A.hmm.gz')
WHERE gathering_threshold_sequence >= 25;

-- Models by alphabet and format across a directory
SELECT alphabet, format, count(*) AS models
FROM read_hmm('models/*.hmm')
GROUP BY ALL;

-- Dfam models with their length and maximum instance length
SELECT hmm_name, hmm_length, max_instance_length FROM 'Dfam.hmm.gz' WHERE alphabet = 'DNA';

-- The probability of each node's most likely residue, for one Pfam family
SELECT hmm_name, list_transform(match_emissions, lambda e: list_max(e)) AS top_residue_probability
FROM read_hmm('Pfam-A.hmm.gz')
WHERE hmm_name = 'Pkinase';

-- One row per node, with its match-to-match and match-to-delete probabilities
SELECT hmm_name, node, t.mm, t.md
FROM read_hmm('globins4.hmm'), UNNEST(transitions) WITH ORDINALITY AS u(t, node)
ORDER BY node;

-- Two of Pfam's protein kinase families, searched against a set of proteins (Sequence search)
CREATE TABLE kinases AS SELECT * FROM read_hmm('Pfam-A.hmm.gz') WHERE hmm_name IN ('Pkinase', 'PK_Tyr_Ser-Thr');
CREATE TABLE proteins AS SELECT read_id, sequence1 FROM read_fastx('proteins.fasta');
SELECT hmm_name, read_id, sequence_evalue FROM search_sequences_hmmsearch('proteins', 'kinases');
```
<!-- END REFERENCE: read_hmm -->

### Coordinate conventions

**Every miint interval is 1-based half-open**, on a reference and on a read alike, so the same base of a sequence has the same number wherever it appears and intervals from different functions compose without adjustment. A length is `stop - start`, never `+ 1`, and the bases of an interval are `substr(sequence, start, stop - start)`. A reader converts the file's own convention when it reads; the [exceptions](#exceptions) are listed below.

| Sequence | Columns | Interval |
|---|---|---|
| A reference, contig or annotated sequence | `position`, `stop_position` | `[position, stop_position)` |
| A read, in the orientation it was sequenced | `query_start`, `query_stop` | `[query_start, query_stop)` |
| A profile HMM, by node | `hmm_start`, `hmm_stop` | `[hmm_start, hmm_stop)` |

#### References

`position` / `stop_position` are used by `read_alignments`, `align_minimap2` / `align_bowtie2` and friends, `alignment_slice`, `compute_coverage_depth`, `genome_coverage` / `genome_coverage_per_sample`, `read_gff`, `read_ncbi_annotation`, `read_paf`, `read_myloasm_layout`, `read_myloasm_mappings`, `search_sequences_hmmsearch` and `search_sequences_nhmmer`.

| Source convention | Formats | How miint converts it |
|---|---|---|
| 1-based closed `[start, end]` | GFF3, NCBI annotation, HMMER's from–to coordinates (`search_sequences_hmmsearch` and `search_sequences_nhmmer`, which convert `hmm_stop` the same way; `nhmmer` prints a reverse-strand hit's from–to descending, and the lesser is `start`) | `position = start`, `stop_position = end + 1` |
| 0-based half-open `[start, end)` | PAF target columns | `position = start + 1`, `stop_position = end + 1` |
| 1-based `POS` plus the CIGAR's reference span | SAM / BAM | `position = POS`, `stop_position = POS + span` |

The value a file contained is always recoverable: GFF's closed `end` is `stop_position - 1`, and PAF's 0-based `start` is `position - 1`. An unplaced unmapped record, a SAM record with RNAME `*` and `POS` 0 or a PAF record with target `*`, reports `position = 0` and `stop_position = 0`.

> **Changed behaviour.** `read_gff` and `read_ncbi_annotation` previously emitted the source format's closed `end` directly under the same `stop_position` column name. Queries that consumed it now see a value one larger. Anything computing a length as `stop_position - position + 1` should drop the `+ 1`; anything that compensated with its own `+ 1` before feeding another miint function should remove that compensation. The motivation was that the mismatch was silent: feeding `read_gff` output to `genome_coverage` (which computes `SUM(stop - start)`) type-checked, ran, raised nothing, and under-counted every feature by exactly one base.

#### Reads

Read intervals say which bases of a read an alignment covers. `read_paf` reports them as `query_start` / `query_stop`, and the [myloasm](#myloasm) functions report them on the original read.

| Source convention | Formats | How miint converts it |
|---|---|---|
| 0-based half-open `[start, end)` on the read as sequenced | PAF query columns | `query_start = start + 1`, `query_stop = end + 1` |
| 0-based half-open on a read piece, on its reverse complement for `-` | myloasm's PAF, GFA `a` lines and breakpoint logs | mirrored back for `-`, moved onto the original read, then `+ 1` |

Read intervals are always on the read **as sequenced**, whatever strand the alignment is on. A reverse-strand alignment covering the read's last 3000 of 4500 bases is `[1501, 4501)`, not `[1, 3001)`. PAF already writes forward-strand query coordinates; myloasm does not, and its functions flip its `-` intervals. The aligned bases of a read are `substr(sequence1, query_start, query_stop - query_start)` on `read_fastx`'s `sequence1`, the read as sequenced. `read_alignments`' `sequence` is SAM's SEQ instead: reverse-complemented on a reverse-strand record, and missing any hard-clipped bases.

An unmapped PAF record has no aligned block, so it reports `query_start = 0` and `query_stop = 0`, like its `position` / `stop_position`.

#### Exceptions

- `cigar_query_intervals` and `extract_linked_amplicon` return **0-based** half-open read intervals as `start` / `stop`. Add 1 to both ends to compare them with `read_paf` or the myloasm functions. [#330](https://github.com/the-miint/duckdb-miint/issues/330) is to move them to the rule, which will add 1 to each value they return and may rename the fields, so that a query written for the old values fails instead of shifting.
- `blast` reports BLAST's own 1-based **closed** `query_start` / `query_end` and `subject_start` / `subject_end`; the subject pair is reversed for a minus-strand hit. `align_sortmerna_rrna` reports 1-based **closed** `ref_start` / `ref_end`. [#330](https://github.com/the-miint/duckdb-miint/issues/330) covers these too.
- `rype_extract_strand_minimizers` reports each minimizer's position as a 0-based offset into the sequence ([Classification](classification.md)).
- `read_gfa` returns a file's fields as written, so a `W` walk's start and end and a `C` containment's position stay 0-based. See [GFA](#gfa).
- Bin indices from `bin_of` / `bin_start` / `interval_bins` ([Genome bins](alignment_analysis.md#genome-bins)) are 0-based array positions, not coordinates.
- `absquant_orf_copies` takes 1-based **closed** ORF coordinates, the convention woltka's `coords.txt` uses; see [Absolute quantification](absolute_quantification.md).
