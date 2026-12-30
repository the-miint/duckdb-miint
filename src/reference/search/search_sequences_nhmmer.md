<!-- manual:requires hmmer -->
### Nucleotide profile HMM search

<!-- manual:summary -->
Search DNA or RNA sequences of any length, on both strands, against every DNA or RNA profile HMM of a table in read_hmm's schema, as HMMER's nhmmer does: one row per hit.

[HMMER](http://hmmer.org)'s `nhmmer` (HMMER 3.4; Wheeler and Eddy 2013, Bioinformatics 29:2487), run in process on DuckDB's threads. It finds where DNA or RNA models, such as Dfam's repeat families or an rRNA gene's, occur in sequences of any length: reads, contigs or whole chromosomes, which it cuts into blocks and searches on every thread. The sequences and the models are both tables or views: the models in [`read_hmm`](reading.md#hmmer-profile-hmms)'s schema, as for [`search_sequences_hmmsearch`](#profile-hmm-search). It requires the extension to be built with [`MIINT_ENABLE_HMMER`](installation.md#optional-feature-flags).

<!-- manual:example -->
```sql
CREATE TABLE models AS SELECT * FROM read_hmm('repeats.hmm.gz');
CREATE TABLE genome AS SELECT read_id, sequence1 FROM read_fastx('genome.fna.gz');
SELECT hmm_name, read_id, evalue, position, stop_position, strand
FROM search_sequences_nhmmer('genome', 'models');
```

```sql
-- The forward strand only, as nhmmer --watson
SELECT * FROM search_sequences_nhmmer('genome', 'models', strand := 'plus');

-- E-values for a genome of 3,100 megabases, of which these contigs are a part
SELECT * FROM search_sequences_nhmmer('contigs', 'models', z := 3100);

-- Each model's own gathering cutoffs decide what is reported
SELECT hmm_accession, read_id, bit_score
FROM search_sequences_nhmmer('genome', 'models', cutoff := 'gathering');

-- The reads that carry a 5S rRNA gene, through a view of one model
CREATE TABLE rrna AS SELECT * FROM read_hmm('rrna.hmm.gz');
CREATE VIEW rrna_5s AS SELECT * FROM rrna WHERE hmm_name = '5S_rRNA';
CREATE TABLE reads AS SELECT read_id, sequence1 FROM read_fastx('reads.fastq.gz');
SELECT DISTINCT read_id FROM search_sequences_nhmmer('reads', 'rrna_5s') WHERE included;
```

#### nhmmer parameters

`search_sequences_nhmmer(sequences, models, ...)`. Each named parameter is one of `nhmmer`'s options; a NULL is refused. Defaults are `nhmmer`'s.

| Parameter | Type | Default | `nhmmer` | Meaning |
| --- | --- | --- | --- | --- |
| `sequences` | `VARCHAR` | Required | the target file | Table or view of the targets: `read_id` (`VARCHAR`, `BIGINT` or `UUID`) and `sequence1` (`VARCHAR`). A row with a `sequence2` fails (below); other columns are not read. |
| `models` | `VARCHAR` | Required | the query file | Table or view in `read_hmm`'s schema (below). |
| `z` | `DOUBLE` | the residues searched | `-Z` | The size of the database E-values are for, in megabases per strand. Above 0. |
| `strand` | `VARCHAR` | `'both'` | `--watson` (`'plus'`), `--crick` (`'minus'`) | The strands searched: `'both'`, `'plus'` (the forward strand: the sequence as given) or `'minus'` (its reverse complement). |
| `seed` | `INTEGER` | `42` | `--seed` | The seed of the domain definition's stochastic traceback. Above 0: `nhmmer`'s 0, an arbitrary seed, would make results vary between runs. |
| `max_evalue` | `DOUBLE` | `10` | `-E` | Reporting: a hit is reported when its E-value is at most this. Above 0. |
| `min_bit_score` | `DOUBLE` | none | `-T` | Reporting by bit score instead: at least this. Excludes `max_evalue`. |
| `include_max_evalue` | `DOUBLE` | `0.01` | `--incE` | Inclusion (`included`): E-value at most this. Above 0. |
| `include_min_bit_score` | `DOUBLE` | none | `--incT` | Inclusion by bit score instead. Excludes `include_max_evalue`. |
| `cutoff` | `VARCHAR` | none | `--cut_ga`, `--cut_tc`, `--cut_nc` | `'gathering'`, `'trusted'` or `'noise'`: each model's own cutoffs decide reporting and inclusion. Excludes the four thresholds above. A model without that cutoff (its two columns NULL) fails the query. |
| `max_sensitivity` | `BOOLEAN` | `false` | `--max` | The bias filter off, and the Viterbi and Forward filters pass everything: slower, and finds a little more. The MSV filter stays at 0.02, as `nhmmer` leaves it. Excludes the three filter thresholds and `bias_filter`. |
| `msv_threshold` | `DOUBLE` | `0.02` | `--F1` | A window (a block of a target with its model's MAXL of residues before it, [below](#the-targets)) passes the MSV filter when its P-value there is at most this. In (0, 1]. |
| `viterbi_threshold` | `DOUBLE` | `0.003` | `--F2` | The same for the Viterbi filter. In (0, 1]. `hmmsearch`'s default is 0.001. |
| `forward_threshold` | `DOUBLE` | `0.00003` | `--F3` | The same for the Forward filter. In (0, 1]. `hmmsearch`'s default is 0.00001. |
| `bias_filter` | `BOOLEAN` | `true` | `--nobias` (false) | The composition bias filter. |
| `null2` | `BOOLEAN` | `true` | `--nonull2` (false) | The null2 score correction for biased composition. |

Options that exclude each other fail the query when both are given, as they fail `nhmmer`. The three filter thresholds are refused outside (0, 1]: `nhmmer` takes any number and treats one above 1 as 1, and at or below 0 each filter does something else (in probes on `MADE1` and `dna_target`, `--F1 0` passed every window, as 1 does, `--F1 -0.1` and `--F3 0` passed none, and `--F2` at 0 or below changed nothing).

`nhmmer`'s other options have no parameter: the window and block sizes (`--w_beta`, `--w_length`, `--block_length`), the bias filter's window lengths (`--B1` to `--B3`), the FM-index options (`--tformat fmindex`, `--seed_*`), and `--domZ`, `--domE`, `--domT`, `--incdomE` and `--incdomT`, which `nhmmer` doesn't use. `nhmmer` also takes a sequence or an alignment as its query and builds the model itself; here the models come from `read_hmm`, or from [`build_hmm`](#building-profile-hmms), which builds them from alignments.

#### The targets

- A row whose `read_id` or `sequence1` is NULL is skipped, and not counted in N.
- A row is one sequence of any length, up to 2,147,483,644 residues. A target longer than 262,144 residues is cut into blocks of that many, each searched with the residues before it that its model's longest hit could need, as `nhmmer` cuts it; a hit that two blocks both find is one row (below).
- A row with a `sequence2`, as [`read_fastx`](reading.md#fasta-and-fastq) gives for a pair of files, fails the query, naming the `read_id`, rather than leave its second mate unsearched. To search both mates, give each a row of its own.
- A sequence takes the characters [`search_sequences_hmmsearch`](#the-sequences) takes, in the models' alphabet: `A`, `C`, `G`, and `T` or `U`, each read as the other where the alphabet needs it; the IUPAC codes `R`, `Y`, `M`, `K`, `S`, `W`, `H`, `B`, `V`, `D` and `N`, with `X` read as `N` and `I` as `A`; and `*`, `~`, `.` and `_`, in either case. A gap (`-`) is refused, and so is whitespace.
- An empty sequence, a refused character, and a sequence of more than 2,147,483,644 residues (HMMER keeps a hit's positions in a 32-bit integer, and adds 3 to one) fail the query, naming the `read_id` and, for a character, its position.

#### DNA and RNA models

- The models table must have the columns of `read_hmm`'s output that [`search_sequences_hmmsearch`](#the-models) reads, with `read_hmm`'s types, and `max_instance_length` (`BIGINT`). Other columns are not read. A missing column, or one of another type, fails at bind, naming it.
- Each model must be DNA or RNA. An `amino` model fails the query, naming it, and so does a models table that mixes DNA and RNA.
- `max_instance_length` is the model's MAXL, the length of the longest hit it is expected to have: it sets how many residues before each block are searched with it, and the W of its E-values. From 1 to 20,000,000, as `read_hmm` reads it. A NULL one is computed as `nhmmer` computes it for a model without a MAXL line.
- The rest is as for `search_sequences_hmmsearch`: every row is checked before the search starts, a row with a NULL statistic fails, a NULL `composition` is searched as a model without a `COMPO` line, and a models table the search refuses fails before the sequences are read. A table with no rows gives no rows, and the sequences are not read.

#### nhmmer output columns

One row per hit `nhmmer` reports: an alignment of a model to a target, on one strand. Every interval is 1-based and half-open: `hmm_start`/`hmm_stop` on the model, the rest on `sequence1`, whatever the strand ([below](#strands-and-coordinates)).

| Column | Type | Meaning | In `--tblout` |
| --- | --- | --- | --- |
| `hmm_name` | `VARCHAR` | The model | query name |
| `hmm_accession` | `VARCHAR` | Its accession; NULL for none | accession (`-` for none) |
| `read_id` | the input's | The target | target name |
| `bit_score` | `DOUBLE` | The hit's score, in bits | score |
| `bias` | `DOUBLE` | Its composition bias correction, in bits | bias |
| `log_pvalue` | `DOUBLE` | Natural log of its P-value in its window, before N and W ([below](#e-values-and-n)) | — |
| `pvalue` | `DOUBLE` | That P-value | — |
| `evalue` | `DOUBLE` | P-value × N / W ([below](#e-values-and-n)) | E-value |
| `included` | `BOOLEAN` | Meets the inclusion threshold | — (`!` in the main output) |
| `mean_posterior` | `DOUBLE` | Mean posterior probability of its aligned residues | — (`acc` in the main output) |
| `hmm_start`, `hmm_stop` | `BIGINT` | Where it aligns on the model | hmmfrom, hmm to |
| `position`, `stop_position` | `BIGINT` | Where it aligns on the target's forward strand | alifrom, ali to |
| `envelope_position`, `envelope_stop_position` | `BIGINT` | Its envelope, the stretch of the target HMMER attributes to the hit, which holds its alignment, on the forward strand | envfrom, env to |
| `strand` | `VARCHAR` | `'+'` for the forward strand, `'-'` for its reverse complement | strand |

`read_id` has the sequences table's type, `VARCHAR`, `BIGINT` or `UUID`. The rows come in no particular order, which can differ from run to run: use `ORDER BY` for one. The same inputs give the same rows on any number of threads, as long as the sequences come in the same order (a table's do, unless `preserve_insertion_order` is false; a view's can vary): which of two tied duplicates is kept follows the order the targets are read in, as in `nhmmer`.

#### Strands and coordinates

`position` is always less than `stop_position`, on either strand: a `'-'` hit's interval is where its reverse-complement alignment lies on the forward strand. `nhmmer` prints a `-` hit's ends the other way round, from its first aligned residue on the reverse strand, so its `alifrom` is `stop_position - 1` and its `ali to` is `position`. `hmm_start` is less than `hmm_stop` on both strands.

`nhmmer`'s `--tblout` columns, from the rows:

```sql
SELECT read_id AS target_name, hmm_name AS query_name,
       hmm_start AS hmmfrom, hmm_stop - 1 AS hmm_to,
       CASE strand WHEN '+' THEN position ELSE stop_position - 1 END AS alifrom,
       CASE strand WHEN '+' THEN stop_position - 1 ELSE position END AS ali_to,
       CASE strand WHEN '+' THEN envelope_position ELSE envelope_stop_position - 1 END AS envfrom,
       CASE strand WHEN '+' THEN envelope_stop_position - 1 ELSE envelope_position END AS env_to,
       strand, evalue, bit_score AS score, bias
FROM search_sequences_nhmmer('genome', 'models');
```

#### Differences from nhmmer's tables

The values are `nhmmer`'s, and the tests compare them with its output, but a few things differ:

- **The stops.** `hmm_stop`, `stop_position` and `envelope_stop_position` are one more than the inclusive ends `nhmmer` prints, and a `-` hit's interval runs forward ([above](#strands-and-coordinates)).
- **The accession.** NULL for a model without one, not `-`.
- **Not output.** The target's accession, description and length (`length(sequence1)`), and the model's length (`read_hmm`'s `hmm_length`).
- **New.** The P-value and its log, `included`, which `nhmmer` shows only as `!` in its main output, and `mean_posterior`, its `acc` there.
- **The last bits.** A value equals `nhmmer`'s at the precision `nhmmer` prints, but at full precision it can differ in its last bits. Defining a hit rescales a model's profile and then restores it, not quite exactly, so `nhmmer` searches a model's later windows with a profile a little different from its first, and its values depend on the order it searched them in, which with `--cpu` above 1 depends on its threads. This function settles each profile before the search, so a hit's values depend only on the inputs, on any number of threads.

#### E-values and N

As in `nhmmer`, a hit's E-value is its P-value in its window times N / W: N is the size of the database, the residues searched counted once per strand searched, and W is the model's MAXL (`max_instance_length`). With `z`, N is `z` × 1,000,000, truncated to a whole number and doubled when both strands are searched, as `-Z` sets it. N is known only once every target has been searched, and so are the E-values, which hits are reported, and which are included. The function does what `nhmmer` does: it reads the sequences table once, searches every block of every target, keeping each hit, then, model by model, sets the E-values, removes the hits that duplicate another and decides what is reported and included. Two hits of a model on one target and strand are duplicates when they overlap on the model and, on the target, have an end within 3 residues of each other's or one covers 95% of the other: the overlap of two blocks' windows can find one hit twice. The one with the better E-value is kept. No row comes out before the last block has been searched; with `z`, the rows still come out at the end.

#### nhmmer threads and memory

The search runs as one task per DuckDB thread (`SET threads`) on DuckDB's scheduler, as `search_sequences_hmmsearch`'s does, and uses every thread whatever the query does with the rows. A long target's blocks are shared among the tasks, so one chromosome is searched on every thread; short targets, such as reads, are taken in batches of at most one block's residues. Each task searches its block against every model. Before the first target, every model is built from its row and its profile configured, on all of DuckDB's threads too. In `EXPLAIN ANALYZE`, the search's time doesn't show under the function's own operator.

- Every model's profile is held for the whole search, and each thread holds a copy of every profile: defining a hit rescales a profile, so threads can't share one. Memory therefore grows with the number of threads times the models' size, where `search_sequences_hmmsearch`'s threads share most of theirs.
- On eight rRNA models from Rfam 15.1 (5S, 5.8S, and the SSU and LSU of bacteria, archaea and eukaryotes; 14,429 nodes in all), the whole process's peak resident memory (RSS) was 190 to 210 MiB searching 500,000 reads of up to 151 residues on one thread, and 500 to 530 MiB on 16. Searching 30 complete genomes (40 Mb), it was about 550 MiB on one thread and 3.3 GiB on 16. DuckDB with miint takes about 90 MiB of that before the search starts. Each thread adds about 20 MiB on the reads and 160 to 210 MiB on the genomes, as `nhmmer`'s threads do. `nhmmer` itself peaked at 33 MiB on the reads and 280 MiB on the genomes on one thread, and at 355 MiB and 3.3 GiB on 16.
- A target is held whole from when it is read until its last block has been searched: with long targets, the one whose blocks are being handed out, and at most one more for each thread still searching an earlier one's block.
- The rows are held until the last block has been searched, with the `read_id` of each target that has any.
- DuckDB's `memory_limit` doesn't cover any of this: HMMER allocates the profiles itself, and the targets and rows are held outside DuckDB's buffer manager.
- To search fewer models, search a view or table of fewer models. Through a view over `read_hmm`, the models are not also held as a table.

A cancelled query stops within one model's search of one block: setup checks before each model it sets up, and each thread before each block it searches and before each model it searches the block against. A block is 262,144 residues, searched on each strand. Before a block the check reads the clock for `max_execution_time` every time; before a model, and in setup, once in 256 checks on a thread, so a query past its deadline stops within 256 models' searches of a block, or before its next block. The models are read in chunks of up to 2048 rows, and a cancel or a deadline waits for the chunk being read.

In DuckDB-Wasm, the 4 GiB WebAssembly heap is the limit, and the search runs on one thread. All of Rfam 15.1 (4,227 models) searches there, held in a table or read through a view over `read_hmm`. Models of Rfam's sizes (117 nodes on average) run with at least 39,000 held in a table, and 43,500 read through a view. The browser tab also holds any file registered with `registerFileBuffer`, so a larger registered file lowers these counts. A target of 1,072,500,000 residues searches; one of 1,155,000,000, just over 1 GiB, failed as DuckDB built the string, before the search read it. A search that doesn't fit fails with an error that includes `Out of Memory Error: Allocation failure`, and the database keeps working.
