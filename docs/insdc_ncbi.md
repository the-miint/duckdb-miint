# Working with NCBI

MIINT provides integration with NCBI's GenBank and RefSeq, the Sequence Read Archive (SRA) and the [NCBI taxonomy](taxonomy.md).

## Table of contents

- [Accessions are literals, not table names](#accessions-are-literals-not-table-names) - Applies to all three readers below; includes the idiom for driving them from accessions held in a table.
- [Requests: waits and where they go](#requests-waits-and-where-they-go) - Retries, BLAST's waits, what stops them, and the settings that point the requests elsewhere.
- [Read metadata](#read-metadata) - Fetch record metadata from GenBank and RefSeq by accession.
- [Read sequences](#read-sequences) - Fetch sequence data from GenBank and RefSeq by accession.
- [Read annotations](#read-annotations) - Fetch annotation data from GenBank and RefSeq by accession.
- [Read SRA runs](#read-sra-runs) - Read sequencing runs from NCBI's SRA cloud copy by run accession, as fasterq-dump would write them.
- [Taxonomy](taxonomy.md) - Obtaining, parsing and checking taxonomies, and decorating a tree with one, have their own page.

### Accessions are literals, not table names

`read_ncbi`, `read_ncbi_fasta` and `read_ncbi_annotation` take **literal** accessions — a VARCHAR or a
VARCHAR[]. Passing the *name of a table* that holds accessions is rejected at bind time:

```sql
CREATE TABLE my_accessions AS SELECT 'NC_001416.1' AS accession;

SELECT * FROM read_ncbi_annotation('my_accessions');
-- Invalid Input Error: read_ncbi_annotation: 'my_accessions' is a table in the catalog,
-- not an NCBI accession. ...
```

To drive one of these functions from accessions held in a table, hoist them into a list first. A
subquery cannot be used as a table-function argument at all (`Binder Error: Table function cannot
contain subqueries`), so use `SET VARIABLE` + `getvariable()`:

```sql
SET VARIABLE accs = (SELECT list(accession) FROM my_accessions);
SELECT * FROM read_ncbi_annotation(getvariable('accs'));
```

The check keys off whether the string resolves to a table or view in the catalog, not off the string's
shape — accession formats are open-ended (bare GenBank ids such as `J02459` carry no distinguishing
prefix), so a pattern test would reject valid input. A name that is *not* in the catalog is still sent
upstream as an accession.

Both bare and qualified names are covered: a bare name is resolved against the session `search_path`,
and a qualified one (`my_schema.accs`, `my_db.my_schema.accs`) is resolved as written. Versioned
accessions are unaffected — `'NC_001416.1'` is *looked up* as schema `NC_001416` / relation `1`, finds
nothing, and is sent upstream unchanged.

### Requests: waits and where they go

The functions that go online, on this page and the [Taxonomy](taxonomy.md) page, and `blast`, which
searches NCBI BLAST, wait between attempts and for NCBI:

- `read_ncbi`, `read_ncbi_fasta`, `read_ncbi_annotation` and
  [`read_ncbi_lineage`](taxonomy.md#look-up-lineages-online-read_ncbi_lineage) space their
  requests to stay under NCBI's limits of 3 a second without an API key and 10 with one: they send
  at most 2.5 a second without a key and about 8.3 with one. Every request these functions send in
  the DuckDB process to E-utilities with the same key counts, so back-to-back queries stay under
  the limits together. DuckDB's own re-sends of a request NCBI answers with 429 or 503 (below) are
  not spaced.
  `read_ncbi_fasta`'s assembly downloads (NCBI's Datasets API) and a mirror set through
  `miint_ncbi_eutils_url` are each paced on their own, and separate processes are not paced
  together.
- `read_ncbi`, `read_ncbi_fasta`, `read_ncbi_annotation` and `read_ncbi_lineage` retry a transient
  failure after 1, 2, 4, 8, 16 and 32 s.
  [`read_ncbi_taxdump`](taxonomy.md#read-the-taxonomy-tree-read_ncbi_taxdump),
  [`read_gtdb_metadata` and `read_gtdb_qc_failed`](taxonomy.md#read-gtdbs-genome-metadata-read_gtdb_metadata-read_gtdb_qc_failed)
  retry a download after 1, 2 and 4 s.
- `blast` backs off between attempts as the readers do. It also waits for NCBI's estimate of how
  long a search takes, at most an hour, then polls every 15 s for up to another hour, after which
  it fails.

Ctrl-C and `max_execution_time` end any of these waits within about a tenth of a second. Before
miint sees the status of a GET answered 429 or 503, DuckDB retries the GET itself, as its
`http_retries`, `http_retry_wait_ms` and `http_retry_backoff` settings say. With the defaults that
takes about a minute, and Ctrl-C does not end it
([#414](https://github.com/the-miint/duckdb-miint/issues/414)). A session `SET` of those three
does not reach miint's requests; use `SET GLOBAL`.

These settings send the requests elsewhere, such as to a mirror, and a session `SET` changes them.
A trailing slash is dropped, and a query that would use an empty URL fails.

- `miint_ncbi_eutils_url`, the base URL of E-utilities (default
  `https://eutils.ncbi.nlm.nih.gov/entrez/eutils`). The Datasets API, which `read_ncbi_fasta` uses
  for assemblies, keeps its own URL.
- `miint_blast_url`, the URL of BLAST's URL API (default
  `https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi`).
- `miint_gtdb_url`, where the
  [GTDB readers](taxonomy.md#read-gtdbs-genome-metadata-read_gtdb_metadata-read_gtdb_qc_failed)
  download a release from (default
  `https://data.gtdb.ecogenomic.org/releases`).
- `miint_sra_run_url`, the URL of a run's `.sra` object, with `{acc}` for the run (default
  `https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}`), which `read_ncbi_sra_sequences` reads
  ([Read SRA runs](#read-sra-runs)). A URL without `{acc}` is refused, since every run would read
  the same object.

```sql
SET miint_ncbi_eutils_url = 'https://eutils.example.org/entrez/eutils';
RESET miint_ncbi_eutils_url;  -- back to NCBI's
```

### Read metadata

Fetch GenBank and RefSeq metadata from NCBI by accession number. This function queries NCBI's E-utilities API to retrieve sequence metadata without downloading the full sequence.

**Requirements:**

- Requires the `httpfs` extension (automatically loaded)
- Network access to NCBI servers (eutils.ncbi.nlm.nih.gov)

```sql
-- Get metadata for a single accession
SELECT * FROM read_ncbi('NC_001416.1');
```

**Parameters:**

| Parameter | Type and default | Description |
| --- | --- | --- |
| `accession` | VARCHAR or VARCHAR[] | NCBI accession number(s) (e.g., 'NC_001416.1', 'NM_001101.5') |
| `api_key` | VARCHAR, optional | NCBI API key for higher rate limits (10 req/s vs 3 req/s) |
| `batch_size` | BIGINT, optional, default 500 | Number of accessions per epost+efetch round-trip. Larger batches reduce per-accession HTTP overhead; the default matches NCBI's practical guidance for POST. |

**Output schema:**

| Column | Type | Description |
| --- | --- | --- |
| `accession` | VARCHAR | Accession with version (e.g., 'NC_001416.1') |
| `version` | INTEGER | Version number extracted from accession |
| `description` | VARCHAR | Sequence description/definition |
| `organism` | VARCHAR | Source organism name |
| `taxonomy_id` | BIGINT | NCBI taxonomy ID |
| `length` | BIGINT | Sequence length in base pairs |
| `molecule_type` | VARCHAR | Molecule type (e.g., 'DNA', 'RNA', 'protein') |
| `update_date` | DATE | Last modification date |

**Behavior:**

- Fetches GenBank XML format from E-utilities using the batched `epost` + `efetch` handshake (one POST + one GET per `batch_size` accessions)
- Automatically detects accession type (RefSeq NC_/NM_/NP_, GenBank, etc.)
- Paced below NCBI's limits (3 req/s without key, 10 req/s with key); see [Requests: waits and where they go](#requests-waits-and-where-they-go)
- Retry logic for transient failures (400, 408, 429, 500, 502, 503, 504) with exponential backoff up to 6 retries
- Accessions silently omitted by NCBI (e.g. invalid IDs) are reported via `miint_warnings()` and a stderr `WARNING`; the function does **not** throw, so one bad accession in a batch never aborts the rest of the query

**Examples:**
```sql
-- Get metadata for multiple accessions
SELECT * FROM read_ncbi(['NC_001416.1', 'NC_001422.1']);

-- Use API key for higher rate limits
SELECT * FROM read_ncbi('NC_001416.1', api_key='your_ncbi_api_key');

-- Get organism and length for a set of sequences
SELECT accession, organism, length
FROM read_ncbi(['NC_001416.1', 'NC_001422.1', 'NC_000913.3']);

-- Filter by molecule type
SELECT accession, description
FROM read_ncbi(['NC_001416.1', 'NM_001101.5'])
WHERE molecule_type = 'DNA';
```

**Notes:**

- Empty accessions raise `InvalidInputException` at bind time
- A table or view name passed where an accession belongs is rejected at bind time — see [Accessions are literals, not table names](#accessions-are-literals-not-table-names)
- Invalid accessions that NCBI silently drops appear in `miint_warnings()` (filter with `SELECT * FROM miint_warnings() WHERE message LIKE '%read_ncbi%'`) — they do not raise
- For bulk downloads, set `api_key` for NCBI's higher limit (10 req/s, of which miint uses about 8.3); with the default `batch_size=500` a 10,000-accession query is bound by ~20 round-trips, not by the per-accession rate cap

## Read sequences 

Fetch FASTA sequences from NCBI by accession number. Returns data in the same schema as `read_fastx`, making it easy to combine NCBI sequences with local files.

**Requirements:**

- Requires the `httpfs` extension (automatically loaded)
- Network access to NCBI servers (eutils.ncbi.nlm.nih.gov)

```sql
-- Fetch a single sequence
SELECT * FROM read_ncbi_fasta('NC_001416.1');
```

**Parameters:**

- `accession` (VARCHAR or VARCHAR[]): NCBI accession number(s) (e.g., 'NC_001416.1')
- `api_key` (VARCHAR, optional): NCBI API key for higher rate limits
- `include_filepath` (BOOLEAN, optional, default false): Add filepath column showing NCBI URL
- `batch_size` (BIGINT, optional, default 500): Number of sequence accessions per epost+efetch round-trip. Assembly accessions (GCF_/GCA_) are always fetched one at a time via the Datasets API, so this parameter only affects the sequence (NC_/NM_/...) path.

**Output schema (matches `read_fastx`):**

- `sequence_index` (BIGINT): 0-based sequential index
- `read_id` (VARCHAR): Accession number extracted from FASTA header
- `comment` (VARCHAR, nullable): Description from FASTA header
- `sequence1` (VARCHAR): DNA/RNA sequence
- `sequence2` (VARCHAR): Always NULL (single sequences only)
- `qual1` (UINT8[]): Always NULL (FASTA has no quality scores)
- `qual2` (UINT8[]): Always NULL
- `filepath` (VARCHAR, optional): the URL the records were fetched from, when include_filepath=true

**Behavior:**

- Fetches FASTA via the batched `epost` + `efetch` handshake (sequence accessions); assemblies route through the Datasets API one at a time
- Parses pipe-delimited FASTA headers (e.g., `gi|123|ref|NC_001416.1|description`)
- Extracts accession as `read_id`, remainder as `comment`
- Rate-limited and retried on transient failures (400, 408, 429, 5xx) with exponential backoff up to 6 retries
- Accessions silently omitted by NCBI are reported via `miint_warnings()` and stderr `WARNING`; the function does not throw on missing accessions, so one bad ID in a 10,000-accession query never aborts the rest

**Examples:**
```sql
-- Fetch multiple sequences
SELECT read_id, LENGTH(sequence1) AS seq_length
FROM read_ncbi_fasta(['NC_001416.1', 'NC_001422.1']);

-- Combine NCBI sequences with local files
SELECT read_id, sequence1 FROM read_ncbi_fasta('NC_001416.1')
UNION ALL
SELECT read_id, sequence1 FROM read_fastx('local_sequences.fasta');

-- Export NCBI sequence to local FASTA file
COPY (SELECT * FROM read_ncbi_fasta('NC_001416.1'))
TO 'lambda_phage.fasta' (FORMAT FASTA);

-- Get sequence with source URL tracking
SELECT read_id, LENGTH(sequence1) AS length, filepath
FROM read_ncbi_fasta('NC_001416.1', include_filepath=true);

-- Use as reference for alignment
CREATE TABLE reference AS SELECT * FROM read_ncbi_fasta('NC_001416.1');
CREATE TABLE reads AS SELECT * FROM read_fastx('reads.fastq');
SELECT * FROM align_minimap2('reads', 'reference');
```

**Notes:**

- Large sequences (e.g., complete chromosomes) may take time to download
- Output is compatible with all functions expecting `read_fastx` schema
- Empty accessions raise `InvalidInputException` at bind time
- A table or view name passed where an accession belongs is rejected at bind time — see [Accessions are literals, not table names](#accessions-are-literals-not-table-names)
- Missing/invalid accessions appear in `miint_warnings()` rather than raising — query that table to see what NCBI dropped after a large batched fetch

### Read annotations

Fetch feature annotations from NCBI by accession number. Returns data in the same schema as `read_gff`, making it easy to analyze NCBI annotations with SQL.

**Requirements:**

- Requires the `httpfs` extension (automatically loaded)
- Network access to NCBI servers (eutils.ncbi.nlm.nih.gov)

```sql
-- Get all annotations for Lambda phage
SELECT * FROM read_ncbi_annotation('NC_001416.1');
```

**Parameters:**

| Parameter | Type and default | Description |
| --- | --- | --- |
| `accession` | VARCHAR or VARCHAR[] | NCBI accession number(s) (e.g., 'NC_001416.1') |
| `api_key` | VARCHAR, optional | NCBI API key for higher rate limits |
| `include_filepath` | BOOLEAN, optional, default false | Add filepath column showing NCBI URL |

**Output schema (matches `read_gff`):**

- `seqid` (VARCHAR): Sequence/chromosome identifier (the accession)
- `source` (VARCHAR): Annotation source ('RefSeq', 'GenBank', or 'NCBI')
- `type` (VARCHAR): Feature type (e.g., 'gene', 'CDS', 'mRNA')
- `position` (INTEGER): 1-based start position
- `stop_position` (INTEGER): 1-based **half-open** end position — i.e. NCBI's annotation `end` **+ 1**, normalized on read so it matches every other miint function. A feature's length is `stop_position - position`, with no `+ 1`. The raw NCBI `end` is `stop_position - 1`. This changed: it previously emitted the closed `end` directly. See [Coordinate conventions](reading.md#coordinate-conventions).
- `score` (DOUBLE, nullable): Feature score (typically NULL for NCBI data)
- `strand` (VARCHAR): Strand ('+' or '-')
- `phase` (INTEGER, nullable): CDS phase (0, 1, 2) derived from codon_start qualifier
- `attributes` (MAP(VARCHAR, VARCHAR)): Key-value attributes (gene, product, locus_tag, etc.)
- `filepath` (VARCHAR, optional): the URL the records were fetched from, when include_filepath=true

**Behavior:**

- Fetches INSDC feature table format from E-utilities
- Converts to GFF3-compatible schema
- Detects source automatically from accession prefix (RefSeq for NC_/NM_, etc.)
- Handles complement strand (reversed positions)
- Parses codon_start qualifier to set correct CDS phase
- Warns on complex locations (join, complement) - uses outer bounds
- A table or view name passed where an accession belongs is rejected at bind time — see [Accessions are literals, not table names](#accessions-are-literals-not-table-names)

**Examples:**
```sql
-- Get only genes
SELECT seqid, position, stop_position, attributes['gene'] AS gene_name
FROM read_ncbi_annotation('NC_001416.1')
WHERE type = 'gene';

-- Get CDS features with their products
SELECT position, stop_position, strand, phase,
       attributes['gene'] AS gene,
       attributes['product'] AS product
FROM read_ncbi_annotation('NC_001416.1')
WHERE type = 'CDS';

-- Count feature types
SELECT type, COUNT(*) AS count
FROM read_ncbi_annotation('NC_001416.1')
GROUP BY type
ORDER BY count DESC;

-- Combine annotations from multiple genomes
SELECT seqid, type, COUNT(*) AS feature_count
FROM read_ncbi_annotation(['NC_001416.1', 'NC_001422.1'])
GROUP BY seqid, type
ORDER BY seqid, feature_count DESC;

-- Find genes on the minus strand
SELECT attributes['gene'] AS gene_name, position, stop_position
FROM read_ncbi_annotation('NC_001416.1')
WHERE type = 'gene' AND strand = '-';

-- Export to local GFF-like format
COPY (
    SELECT seqid, source, type, position, stop_position,
           NULL AS score, strand, phase
    FROM read_ncbi_annotation('NC_001416.1')
) TO 'lambda_features.tsv' (DELIMITER '\t', HEADER);
```

**Notes:**

- Output is compatible with queries designed for `read_gff`
- Complex feature locations (join, complement) emit a warning and use outer bounds only
- The `phase` column is set from the `codon_start` qualifier for CDS features
- Source is detected from accession prefix: NC_/NM_/NP_ -> 'RefSeq', others -> 'GenBank' or 'NCBI'

## Read SRA runs

Read sequencing runs from the SRA's public copy on AWS (the `sra-pub-run-odp` bucket of the [NIH STRIDES program](https://registry.opendata.aws/ncbi-sra/)) with `read_ncbi_sra_sequences`. Each run is read in place by many concurrent byte-range requests and decoded as it arrives, with no download step and no SRA Toolkit. The rows are those [`read_sra`](reading.md#sra) returns for the same `.sra` file, and so exactly what `fasterq-dump` writes for the run.

**Requirements:**
- Requires the `httpfs` extension (loaded automatically)
- Network access to `sra-pub-run-odp.s3.amazonaws.com`. Requests are anonymous HTTPS: no AWS account or credentials are needed, and an S3 secret you have configured is not used.

**Parameters:**
- `accession` (VARCHAR or VARCHAR[]): Run accession(s): `SRR`, `ERR` or `DRR` followed by digits. Surrounding whitespace is ignored, and a run named twice is read once. A study, sample or experiment accession is an error; list its runs with `read_ena(...)` first.
- `split`, `include_technical`: as for [`read_sra`](reading.md#sra) (`'split_3'` by default, or `'spot'`)
- `include_filepath` (BOOLEAN, optional, default false): Add a `filepath` column with the URL each run was read from

**Output schema:** `read_sra`'s columns, as in [`read_sra`](reading.md#sra): `sequence_index` (counting each run's rows from 1), `read_id`, `comment`, `sequence1`, `sequence2`, `qual1`, `qual2`, `run_accession` (after `qual2`, where `read_ena_sequences` puts it), `read_number` (`split => 'spot'` only) and `filepath` (optional, the URL each run was read from).

`sample_accession` and `experiment_accession`, which `read_ena_sequences` also returns, are not available here: the run's archive does not record them.

**Behavior:**
- Runs are returned in the order given, spots in order, decoded in parallel
- A run that cannot be opened (absent from the bucket, or a network failure) fails the query when it is the only run asked for. With several, it is skipped with a warning in `miint_warnings()`, and the query fails only if every run fails, as in `read_ena_sequences` (which also retries a failed run once; this function does not). A run that fails partway through, after its first rows were returned, fails the query, naming the run. An error that names a run starts `read_ncbi_sra_sequences: <run>: `, whether a fetch failed, the run is refused or it is damaged. A run's failed fetch keeps httpfs's error as [`read_sra`](reading.md#sra)'s does: an HTTP failure stays an `HTTPException` with the response's `status_code`, so a 404 (no such object) can be told from a 503 (try again later). The error raised when every run fails names them all and is an `IOException`, without a status
- A run of a kind miint does not read (cSRA, SRA Lite, PacBio or Nanopore consensus databases; see [`read_sra`](reading.md#sra)) or a damaged run always fails the query, naming the run as above: a refusal is an `InvalidInputException`, damage an `IOException`
- Throughput comes from concurrency: as many range requests in flight as DuckDB's `threads` setting allows, at most 32, shared by every run of the query, with read-ahead cached in memory (about 72 MB per DuckDB thread, never less than about 288 MB, at most 1 GiB, outside DuckDB's `memory_limit`; [why the floor](internals/sra-reader.md#measurements)). Fewer threads mean fewer requests in flight: a large run reads about as fast as it downloads only at high `threads` settings (measurements in [the SRA reader's internals](internals/sra-reader.md#measurements))
- A `LIMIT` or `max_execution_time` stops the scan, and the requests queued for it are dropped; requests already in flight finish first, so a `LIMIT` on a large run still fetches the first part of each thread's share of it (about 110 MB of a 1.35 GB run). A transfer that stalls cannot be cancelled: the query returns once httpfs gives up on it, after `http_timeout` and `http_retries` (about 2 minutes at their defaults), so lower them where a quick Ctrl-C matters

**Examples:**
```sql
-- A run, paired
SELECT * FROM read_ncbi_sra_sequences('SRR4424282');

-- Several runs, one read per row
SELECT run_accession, read_id, read_number, sequence1
FROM read_ncbi_sra_sequences(['SRR4424282', 'DRR501055'], split => 'spot');

-- A first look at a large run
SELECT * FROM read_ncbi_sra_sequences('SRR7761321') LIMIT 100;

-- Keep a run as Parquet
COPY (SELECT * FROM read_ncbi_sra_sequences('SRR7761321')) TO 'SRR7761321.parquet';
```

**Notes:**
- `read_ena_sequences` reads the same runs as FASTQ from ENA. It also returns sample and experiment accessions and resolves studies to their runs. `read_ncbi_sra_sequences` returns `fasterq-dump`'s output, and is often faster because it reads the smaller `.sra` object with many requests at once.
- Counts and layouts can differ from what ENA's metadata says. For some paired runs submitted to ENA, ENA's `read_count` counts reads rather than spots, twice the number of rows here (ERR13302205: 216,058 at ENA, 108,029 spots). A run ENA labels `PAIRED` can hold mostly or only single-read spots, which `'split_3'` returns with `sequence2` NULL, so a filter on `sequence2 IS NOT NULL` can leave few or no rows.
- The `miint_sra_run_url` setting replaces the bucket URL, with `{acc}` standing for the run (default `https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}`), for example to read from a mirror: `SET miint_sra_run_url = 'https://mirror.example/sra/{acc}.sra'`. A URL without `{acc}` is refused, since every run would read the same object.
- A run's URL is built from its accession, with no lookup: for a public run, the URL NCBI's [SRA Data Locator](https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=DRR274142) returns is this one. A run the bucket does not hold fails to open (HTTP 404), as above.
- `miint_sra_fetch_block_size` sets the bytes of each range request (default 2 MiB, also the most allowed). It is there for tests, which lower it to spread a small file over many requests. There is no lower bound, and each halving doubles the number of requests.

## Taxonomy

Obtaining, parsing and checking taxonomies, and decorating a tree with one, are on the [Taxonomy](taxonomy.md) page.
