# Sequence search

Find, for each of your query sequences, the best-matching reference sequences in a database by global-alignment percent identity. Use this when you have a set of unknown sequences (e.g. reads or amplicons) and want to assign each one to the closest entry in a curated reference set at a chosen identity cutoff.

Or find which families of a profile HMM library, such as Pfam, occur in your sequences, and where, with HMMER's `hmmsearch`.

## Table of Contents

- [Global sequence search](#global-sequence-search) - Search query sequences against a reference database by global-alignment identity.
- [Profile HMM search](#profile-hmm-search) - Search sequences against profile HMMs, such as Pfam's, with HMMER's `hmmsearch`.

### Global sequence search

Global pairwise sequence search, powered by the [vsearch](https://github.com/torognes/vsearch) library (Rognes et al. 2016, PeerJ 4:e2584). Finds the best matching sequences in a reference database for each query sequence using SIMD-optimized Needleman-Wunsch alignment with k-mer candidate filtering. Requires the extension to be built with vsearch support.

**Function signature**:

`search_sequences_vsearch(query_table, db='ref_table', id=threshold, [options])`

**Parameters:**

- `query_table` (VARCHAR): Name of a table or view containing query sequences. Must have `read_id` (VARCHAR, BIGINT, or UUID — see *Identifier-column types* below) and `sequence1` (VARCHAR) columns.
- `db` (VARCHAR, required): Name of a table or view containing reference sequences. Same schema requirements as `query_table` (its `read_id` type is independent of the query's).
- `id` (DOUBLE, required): Minimum identity threshold (0.0-1.0). No silent default — must be specified explicitly.
- `maxaccepts` (INTEGER, default 1): Maximum number of accepted hits per query. Must be >= 1.
- `maxrejects` (INTEGER, default 32): Maximum rejected targets before stopping search. Must be >= 1.
- `threads` (INTEGER, optional): Number of threads vsearch uses for its internal `search_batch` parallel scan. Defaults to DuckDB's configured thread count (`SET threads=N`) at bind time; pass an explicit value to override. Must be 1–1024 (matching vsearch's CLI ceiling).

**Output schema:**

| Column | Type | Description |
|--------|------|-------------|
| `read_id` | VARCHAR, BIGINT, or UUID | Query sequence identifier (mirrors `query_table.read_id`) |
| `target_id` | VARCHAR, BIGINT, or UUID | Reference sequence identifier (mirrors `db.read_id`) |
| `identity` | DOUBLE | Percent identity (0-100) |
| `matches` | INTEGER | Number of matching columns |
| `mismatches` | INTEGER | Number of mismatching columns |
| `gaps` | INTEGER | Number of gap columns |
| `alignment_length` | INTEGER | Total alignment length |
| `query_length` | INTEGER | Query sequence length |
| `target_length` | INTEGER | Target sequence length |
| `accepted` | BOOLEAN | True if hit passes identity threshold |

**Identifier-column types (`read_id`, `target_id`):**

- The query and reference `read_id` columns may each be `VARCHAR`, `BIGINT`, or `UUID`, independently. Other numeric types (INTEGER, UBIGINT, HUGEINT, DOUBLE) are rejected at bind time with the message `Column 'read_id' in table '<table>' must be VARCHAR, BIGINT, or UUID`.
- The output `read_id` mirrors the query table's type; `target_id` (a reference label) mirrors the reference table's type. They can differ (e.g. a `UUID` query against a `BIGINT` reference). `BIGINT`/`UUID` ids round-trip through their decimal / canonical-lowercase forms. Search emits one row per hit, so neither id is ever NULL.

**Examples:**
```sql
CREATE TABLE refs AS SELECT read_id, sequence1 FROM read_fastx('database.fasta');
CREATE TABLE queries AS SELECT read_id, sequence1 FROM read_fastx('queries.fasta');

-- Search at 97% identity
SELECT * FROM search_sequences_vsearch('queries', db:='refs', id:=0.97);

-- Top 3 hits per query at 90% identity
SELECT * FROM search_sequences_vsearch('queries', db:='refs', id:=0.90, maxaccepts:=3);

-- Count queries with hits
SELECT count(DISTINCT read_id) FROM search_sequences_vsearch('queries', db:='refs', id:=0.97);
```

**Behavior:**

- Each query produces 0 to `maxaccepts` output rows
- Results include both accepted (above threshold) and weak (near-miss) hits; use the `accepted` column to filter
- Plus-strand only (no reverse complement search)
- Multi-threaded: vsearch's internal `search_batch` parallelizes across the `threads` parameter (defaults to DuckDB's configured thread count; override per-call with `threads:=N`)
- Reference database is fully materialized in memory at init time
- RNA sequences (U) are automatically converted to DNA (T)

**Error conditions:**

- Error if `db` or `id` parameter is missing
- Error if `id` is not between 0.0 and 1.0
- Error if query or reference table does not exist or lacks required columns
- Error if reference table is empty

<!-- BEGIN REFERENCE: search_sequences_hmmsearch -->
### Profile HMM search

Search every sequence of a table against every profile HMM of a table in read_hmm's schema, as HMMER's hmmsearch does: one row per domain.

[HMMER](http://hmmer.org)'s `hmmsearch` (HMMER 3.4; Eddy 2011, PLoS Comput Biol 7:e1002195), run in process on DuckDB's threads. The sequences and the models are both tables or views: the models in [`read_hmm`](reading.md#hmmer-profile-hmms)'s schema, so any query over `read_hmm`'s rows (a Pfam subset, say) can be searched. It requires the extension to be built with [`MIINT_ENABLE_HMMER`](installation.md#optional-feature-flags).

```sql
CREATE TABLE models AS SELECT * FROM read_hmm('Pfam-A.hmm.gz');
CREATE TABLE proteins AS SELECT read_id, sequence1 FROM read_fastx('proteins.fasta');
SELECT hmm_name, read_id, sequence_evalue, domain_index, position, stop_position
FROM search_sequences_hmmsearch('proteins', 'models');
```

```sql
-- Pfam's own thresholds: each model's gathering cutoffs decide what is reported
SELECT hmm_accession, read_id, sequence_bit_score, domain_bit_score
FROM search_sequences_hmmsearch('proteins', 'models', cutoff := 'gathering');

-- E-values for a database of 2 million sequences, of which these are a part
SELECT * FROM search_sequences_hmmsearch('proteins', 'models', z := 2000000, domain_z := 2000000);

-- Two families only, through a view: the other models are never built
CREATE VIEW kinases AS SELECT * FROM models WHERE hmm_name IN ('Pkinase', 'PK_Tyr_Ser-Thr');
SELECT read_id, hmm_name, sequence_evalue FROM search_sequences_hmmsearch('proteins', 'kinases');
```

#### Parameters

`search_sequences_hmmsearch(sequences, models, ...)`. Each named parameter is one of `hmmsearch`'s options; a NULL is refused. Defaults are `hmmsearch`'s.

| Parameter | Type | Default | `hmmsearch` | Meaning |
| --- | --- | --- | --- | --- |
| `sequences` | `VARCHAR` | Required | the target file | Table or view of the sequences: `read_id` (`VARCHAR`, `BIGINT` or `UUID`) and `sequence1` (`VARCHAR`). A row with a `sequence2` fails (below); other columns are not read. |
| `models` | `VARCHAR` | Required | the query file | Table or view in `read_hmm`'s schema (below). |
| `z` | `DOUBLE` | the number of sequences searched | `-Z` | The number of sequences E-values are for. Above 0. |
| `domain_z` | `DOUBLE` | the number of sequences the model reports | `--domZ` | The number of sequences `domain_c_evalue` is for. Above 0. |
| `seed` | `INTEGER` | `42` | `--seed` | The seed of the domain definition's stochastic traceback. Above 0: `hmmsearch`'s 0, an arbitrary seed, would make results vary between runs. |
| `max_evalue` | `DOUBLE` | `10` | `-E` | Reporting: a sequence is reported when its E-value is at most this. Above 0. |
| `min_bit_score` | `DOUBLE` | none | `-T` | Reporting by bit score instead: at least this. Excludes `max_evalue`. |
| `include_max_evalue` | `DOUBLE` | `0.01` | `--incE` | Inclusion (`sequence_included`): E-value at most this. Above 0. |
| `include_min_bit_score` | `DOUBLE` | none | `--incT` | Inclusion by bit score instead. Excludes `include_max_evalue`. |
| `cutoff` | `VARCHAR` | none | `--cut_ga`, `--cut_tc`, `--cut_nc` | `'gathering'`, `'trusted'` or `'noise'`: each model's own cutoffs decide reporting and inclusion. Excludes the four thresholds above. A model without that cutoff (its two columns NULL) fails the query. |
| `max_sensitivity` | `BOOLEAN` | `false` | `--max` | Every heuristic filter off: slower, and finds a little more. Excludes the three filter thresholds and `bias_filter`. |
| `msv_threshold` | `DOUBLE` | `0.02` | `--F1` | A sequence passes the MSV filter when its P-value there is at most this. In (0, 1]. |
| `viterbi_threshold` | `DOUBLE` | `0.001` | `--F2` | The same for the Viterbi filter. In (0, 1]. |
| `forward_threshold` | `DOUBLE` | `0.00001` | `--F3` | The same for the Forward filter. In (0, 1]. |
| `bias_filter` | `BOOLEAN` | `true` | `--nobias` (false) | The composition bias filter. |
| `null2` | `BOOLEAN` | `true` | `--nonull2` (false) | The null2 score correction for biased composition. |

Options that exclude each other fail the query when both are given, as they fail `hmmsearch`. The three filter thresholds are refused outside (0, 1]: `hmmsearch` takes any number, treats one above 1 as 1, and with one at or below 0 filters out every sequence.

#### The sequences

- A row whose `read_id` or `sequence1` is NULL is skipped, and not counted in Z.
- Only the strand given is searched, as `hmmsearch` searches it: with a DNA or RNA model, a reverse complement is searched only as a row of its own.
- A row is one sequence. A row with a `sequence2`, as [`read_fastx`](reading.md#fasta-and-fastq) gives for a pair of files, fails the query, naming the `read_id`, rather than leave its second mate unsearched. To search both mates, give each a row of its own.
- A sequence takes the characters `hmmsearch`'s FASTA reader takes: the symbols of the models' alphabet and their synonyms, in either case (for `amino`, also `X`, `B`, `Z`, `J`, `U` and `O`), `*`, `.`, `_` and `~`. A gap (`-`) is refused, and so is whitespace, which that reader skips, so that every position in a row is a position in `sequence1`. [`read_fastx`](reading.md#fasta-and-fastq) already drops the spaces, tabs and carriage returns inside a record.
- An empty sequence, a refused character, and a sequence of more than 100,000 residues (the most HMMER's search takes) fail the query, naming the `read_id` and, for a character, its position.

#### The models

- The models table must have the columns of `read_hmm`'s output that a search reads, with `read_hmm`'s types; other columns are not read. Those are `hmm_name`, `hmm_accession`, `hmm_length`, `alphabet`, the six cutoff columns, `consensus`, the six statistics, `match_emissions`, `insert_emissions`, `transitions`, `node0_insert_emissions`, `node0_transitions`, `composition` and `model_mask`. A missing column, or one of another type, fails at bind, naming it.
- Every row is checked before the search starts, as HMMER checks a model (`p7_hmm_Validate`, at its tests' tolerance of 0.0001). Each list has the length `hmm_length` and the alphabet give; each probability is in [0, 1]; each distribution sums to 1. A row that fails names the model, the column and, for a list, the node.
- A row with a NULL statistic (`msv_mu` … `forward_lambda`) fails the query. `hmmsearch` searches a file's model without `STATS` lines, but never reports a hit for it.
- A NULL `composition` is searched as `hmmsearch` searches a model without a `COMPO` line (a converted HMMER2 model, for one). Its scores are unchanged, but its bias filter has no composition to work from, so more sequences pass the filters.
- All of a search's models share one alphabet. A models table that mixes them fails, naming a model of each.
- A models table the search refuses fails before the sequences are read.
- A table with no rows gives no rows, and the sequences are not read.

#### Output columns

One row per domain. The sequence's columns repeat on each of its domains. Every interval is 1-based and half-open: `hmm_start`/`hmm_stop` on the model, the rest on `sequence1`.

| Column | Type | Meaning | In `--domtblout` |
| --- | --- | --- | --- |
| `hmm_name` | `VARCHAR` | The model | query name |
| `hmm_accession` | `VARCHAR` | Its accession; NULL for none | query accession (`-` for none) |
| `read_id` | the input's | The sequence | target name |
| `sequence_bit_score` | `DOUBLE` | The whole sequence's score, in bits | full sequence score |
| `sequence_bias` | `DOUBLE` | Its composition bias correction, in bits | full sequence bias |
| `sequence_log_pvalue` | `DOUBLE` | Natural log of its P-value | — |
| `sequence_pvalue` | `DOUBLE` | Its P-value | — |
| `sequence_evalue` | `DOUBLE` | P-value × Z | full sequence E-value |
| `sequence_included` | `BOOLEAN` | Meets the inclusion threshold | — (`!` in the main output) |
| `domain_count` | `INTEGER` | The domains HMMER defined in the sequence | `--tblout`'s `dom`, but see below |
| `domain_index` | `INTEGER` | 1 to `domain_count`, in HMMER's order | `#`, but see below |
| `domain_bit_score` | `DOUBLE` | The domain's score, in bits | score |
| `domain_bias` | `DOUBLE` | Its bias correction, in bits | bias |
| `domain_log_pvalue` | `DOUBLE` | Natural log of its P-value | — |
| `domain_pvalue` | `DOUBLE` | Its P-value | — |
| `domain_i_evalue` | `DOUBLE` | Its independent E-value: P-value × Z | i-Evalue |
| `domain_c_evalue` | `DOUBLE` | Its conditional E-value: P-value × domZ | c-Evalue |
| `domain_reported` | `BOOLEAN` | Reported, as `hmmsearch` lists it: its c-Evalue is at most 10 (`hmmsearch`'s default `--domE`), or under `cutoff` its score reaches the model's domain cutoff | — (whether `--domtblout` has the row) |
| `domain_included` | `BOOLEAN` | Included: its sequence is included and its c-Evalue is at most 0.01 (the default `--incdomE`), or under `cutoff` it is reported and its score reaches the model's domain cutoff | — (`!` in the main output) |
| `domain_mean_posterior` | `DOUBLE` | Mean posterior probability of its aligned residues | acc |
| `hmm_start`, `hmm_stop` | `BIGINT` | Where it aligns on the model | hmm from, hmm to |
| `position`, `stop_position` | `BIGINT` | Where it aligns on the sequence | ali from, ali to |
| `envelope_position`, `envelope_stop_position` | `BIGINT` | Its envelope on the sequence | env from, env to |

`read_id` has the sequences table's type, `VARCHAR`, `BIGINT` or `UUID`. The rows come in no particular order, which can differ from run to run: use `ORDER BY` for one. The same inputs give the same rows on any number of threads.

#### Differences from `hmmsearch`'s tables

The values are `hmmsearch`'s, and the tests compare them with its output, but a few things differ:

- **The rows.** `--domtblout` lists only the domains `hmmsearch` *reports*. This function returns *every* domain HMMER defined in a reported sequence, so it can return more rows: on Pfam-A against 46 sequences, 183 rows where `--domtblout` has 175. `domain_reported` marks the ones it reports.
- **The numbering.** `hmmsearch` numbers only the reported domains (`#` of `of`). `domain_index` and `domain_count` count them all, except a domain whose alignment duplicates another's: `hmmsearch` leaves it out of its reports (HMMER's bug h74), and this function leaves it out entirely. `--tblout`'s `dom` counts it, so `domain_count` is `dom` less any such duplicate.
- **The stops.** `hmm_stop`, `stop_position` and `envelope_stop_position` are one more than `hmmsearch`'s `hmm to`, `ali to` and `env to`, which are inclusive.
- **The accession.** NULL for a model without one, not `-`.
- **Not output.** The target's accession, description and length (`length(sequence1)`), the model's length (`read_hmm`'s `hmm_length`), and `--tblout`'s `exp`, `reg`, `clu`, `ov` and `env`. `--tblout`'s best domain is the row with the highest `domain_bit_score` of its model and sequence.
- **New.** The P-values and their logs, and `sequence_included` and `domain_included`, which `hmmsearch` shows only as `!` in its main output.

`hmmsearch`'s reported domains and `--domtblout`'s numbering, from the rows. The SQL takes each `read_id` to name one sequence:

```sql
SELECT *,
       row_number() OVER (PARTITION BY hmm_name, read_id ORDER BY domain_index) AS reported_index,
       count(*) OVER (PARTITION BY hmm_name, read_id) AS reported_count
FROM search_sequences_hmmsearch('proteins', 'models')
WHERE domain_reported;
```

#### E-values and Z

As in `hmmsearch`, Z is the number of sequences searched, and domZ, for `domain_c_evalue`, the number of sequences a model reports. Both are known only once every sequence has been searched, and so are the E-values, which sequences and domains are reported, and which are included. The function does what `hmmsearch` does: it reads the sequences table once, searches every sequence, keeping each hit that could be reported, then sets Z and domZ and decides what is reported and included. No row comes out before the last sequence has been searched. `z` and `domain_z` set Z and domZ, as `-Z` and `--domZ` do; the rows still come out at the end.

#### Threads and memory

The search runs as one task per DuckDB thread (`SET threads`) on DuckDB's scheduler, each task taking batches of sequences and searching each against every model. It uses every thread whatever the query does with the rows: a `CREATE TABLE AS`, a `COPY` or a query's result, which take rows from one thread when they keep insertion order, still search on all of them. In `EXPLAIN ANALYZE`, the search's time doesn't show under the function's own operator. Before the first sequence, every model is built from its row and its profile configured, on all of DuckDB's threads too. The profiles are held for the whole search; each model is freed once its profile is configured:

- About 51 KiB per model at Pfam's sizes: the profiles of Pfam-A 39.0 (53,275 models) take 2.6 GiB. Searching 46 sequences against Pfam-A, the whole process's peak resident memory (RSS) was 4.2 GiB on one thread and 4.8 GiB on 16 with the models in a table, and 2.8 and 3.2 GiB reading them through a view over `read_hmm`. Each thread adds about 25 to 60 MiB at that size: its own copy of each profile's length settings, about 23 MiB, and HMMER's search matrices, which grow with the longest model and sequence it has searched. `hmmsearch` itself needs far less, because it reads one model at a time.
- The rows are held until the last sequence has been searched, with the `read_id` of each sequence that has any.
- DuckDB's `memory_limit` doesn't cover any of this: HMMER allocates the profiles itself, and the rows are held outside DuckDB's buffer manager.
- To search a smaller library, search a view or table of fewer models. Through a view over `read_hmm`, the models are not also held as a table.

A cancelled query stops within one model: setup checks before each row it builds and each profile it configures, and the search before each model it searches a sequence against. DuckDB reads the clock for `max_execution_time` only once in 256 of those checks on each thread, so a query past its deadline stops within 256 of them, or before its next sequence: against Pfam-A, within 0.31 s of its deadline, on one thread and on 16. The models are read in chunks of up to 2048 rows, and a cancel or a deadline waits for the chunk being read: through a view over `read_hmm`, for that many models to be parsed.

In DuckDB-Wasm, the 4 GiB WebAssembly heap is the limit. On Pfam-A 39.0, a search runs with at least 32,500 models held in a table, and 43,500 read through a view over `read_hmm`. A search that doesn't fit fails with `Out of Memory Error: Allocation failure`, and the database keeps working.
<!-- END REFERENCE: search_sequences_hmmsearch -->

## See also

- [Reading sequences](reading.md) — load FASTA/FASTQ into the `read_id` / `sequence1` schema these tables expect (`read_fastx`).
- [HMMER profile HMMs](reading.md#hmmer-profile-hmms) — read model files into the table `search_sequences_hmmsearch` searches (`read_hmm`).
- [Sequence clustering](clustering.md) — group sequences into clusters by identity (`cluster_sequences_vsearch`, also requires vsearch).
