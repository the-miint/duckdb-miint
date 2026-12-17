### SRA

<!-- manual:summary -->
Read NCBI SRA archives (`.sra` files) with `read_sra`.

The SRA stores a run as *spots*: one spot is one sequenced fragment, with all its reads (both mates of a pair, plus any barcode or index reads). The rows are exactly what `fasterq-dump` writes for the same file: the same reads, bases, qualities, spot names and order. Rendering them back to FASTQ gives `fasterq-dump`'s files byte for byte. miint decodes the archive itself; it does not use or need the SRA Toolkit. To read runs straight from NCBI's cloud copy by accession, use [`read_ncbi_sra_sequences`](insdc_ncbi.md#read-sra-runs).

**Basic example:**

<!-- manual:example -->
```sql
SELECT * FROM read_sra('SRR4424282.sra');
```

<!-- manual:parameters -->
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

<!-- manual:columns -->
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

<!-- manual:notes -->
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

<!-- manual:examples -->
#### Read and convert SRA runs

<!-- manual:example -->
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

<!-- manual:notes -->
#### Citing the SRA

- Cite the SRA as: Leinonen R, Sugawara H, Shumway M. The Sequence Read Archive. *Nucleic Acids Res.* 2011;39:D19–D21. doi:10.1093/nar/gkq1019
