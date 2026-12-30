<!-- manual:requires hmmer -->
### Building profile HMMs

<!-- manual:summary -->
Build a profile HMM from each multiple alignment in a table, as HMMER's hmmbuild does: one row per model, in read_hmm's schema.

[HMMER](http://hmmer.org)'s `hmmbuild` (HMMER 3.4; Eddy 2011, PLoS Comput Biol 7:e1002195), run in process on DuckDB's threads. An alignment is a set of rows, one per aligned sequence, as [`align_mafft` and `align_abpoa`](alignment_multiple.md) output them and as [`read_fastx`](reading.md#fasta-and-fastq) reads an aligned FASTA file. The models are rows in [`read_hmm`](reading.md#hmmer-profile-hmms)'s schema, ready for [`search_sequences_hmmsearch`](#profile-hmm-search) and [`search_sequences_nhmmer`](#nucleotide-profile-hmm-search). It requires the extension to be built with [`MIINT_ENABLE_HMMER`](installation.md#optional-feature-flags).

<!-- manual:example -->
```sql
CREATE VIEW msa AS SELECT read_id, sequence1 AS aligned_sequence FROM read_fastx('globins.afa');
CREATE TABLE models AS SELECT * FROM build_hmm('msa', alphabet := 'amino', name := 'globins');
```

<!-- manual:parameters -->
#### build_hmm parameters

`build_hmm(msa_table, alphabet := ..., ...)`. Each named parameter is one of `hmmbuild`'s options; a NULL is refused. Defaults are `hmmbuild`'s.

| Parameter | Type | Default | `hmmbuild` | Meaning |
| --- | --- | --- | --- | --- |
| `msa_table` | `VARCHAR` | Required | the alignment file | Table or view of the alignments ([below](#the-alignments)). |
| `alphabet` | `VARCHAR` | Required | `--amino`, `--dna`, `--rna` | `'amino'`, `'DNA'` or `'RNA'`, in any case. Never guessed. |
| `name` | `VARCHAR` | none | `-n` | The model's name. Required without an `hmm_name` column, and refused with one. |
| `symbol_fraction` | `DOUBLE` | `0.5` | `--symfrac` | A column is a match state when at least this fraction of its sequences, by weight and leaving out missing data, have a residue there. In [0, 1]. |
| `fragment_threshold` | `DOUBLE` | `0.5` | `--fragthresh` | A sequence with residues in at most this fraction of the alignment's columns is a fragment: its end gaps count as missing data. In [0, 1]. |
| `weighting` | `VARCHAR` | `'pb'` | `--wpb`, `--wgsc`, `--wblosum`, `--wnone` | Relative sequence weights: `'pb'` (Henikoff position-based), `'gsc'` (Gerstein/Sonnhammer/Chothia), `'blosum'` (clusters at `weighting_identity`) or `'none'`. |
| `weighting_identity` | `DOUBLE` | `0.62` | `--wid` | The identity that clusters sequences. Only with `weighting := 'blosum'`. In [0, 1]. |
| `effective_weighting` | `VARCHAR` | `'entropy'` | `--eent`, `--eclust`, `--enone` | The effective number of sequences: `'entropy'` lowers it until the model reaches `relative_entropy`, `'cluster'` counts clusters at `cluster_identity`, and `'none'` is the number of sequences. |
| `effective_sequence_count` | `DOUBLE` | none | `--eset` | Sets the effective number itself. Above 0. Excludes `effective_weighting`. |
| `relative_entropy` | `DOUBLE` | `0.59` for `amino`, `0.62` for DNA and RNA | `--ere` | The least relative entropy per position to aim for, in bits. Only with entropy weighting. Above 0. |
| `entropy_sigma` | `DOUBLE` | `45` | `--esigma` | Raises that aim for short models. Only with entropy weighting. Above 0. |
| `cluster_identity` | `DOUBLE` | `0.62` | `--eid` | Only with `effective_weighting := 'cluster'`. In [0, 1]. |
| `prior` | `VARCHAR` | `'default'` | `--pnone`, `--plaplace` | `'default'` (HMMER's mixture Dirichlet for the alphabet), `'laplace'` (one count everywhere) or `'none'` (the observed frequencies). |
| `single_matrix` | `BOOLEAN` | `false` | `--singlemx` | Build a model of one sequence from a score matrix ([below](#one-sequence-and-set-gap-probabilities)). |
| `matrix` | `VARCHAR` | `'BLOSUM62'`, or `'DNA1'` for DNA and RNA | `--mx` | That matrix. For `amino`: `PAM30`, `PAM70`, `PAM120`, `PAM240`, `BLOSUM45`, `BLOSUM50`, `BLOSUM62`, `BLOSUM80` or `BLOSUM90`, in upper case. Only with `single_matrix`. |
| `gap_open` | `DOUBLE` | none | `--popen` | Sets every node's gap open probability, `mi` and `md` ([below](#one-sequence-and-set-gap-probabilities)). In [0, 0.5). |
| `gap_extend` | `DOUBLE` | none | `--pextend` | Sets every node's gap extend probability, `ii` and `dd`. In [0, 1). |
| `msv_length`, `msv_count` | `INTEGER` | `200`, `200` | `--EmL`, `--EmN` | The length and number of random sequences that calibrate the MSV statistics. A length from 1 to 16,777,215, and a count from 2 to 100,000,000. |
| `viterbi_length`, `viterbi_count` | `INTEGER` | `200`, `200` | `--EvL`, `--EvN` | The same for the Viterbi statistics. |
| `forward_length`, `forward_count` | `INTEGER` | `100`, `200` | `--EfL`, `--EfN` | The same for the Forward statistics. |
| `forward_tail_mass` | `DOUBLE` | `0.04` | `--Eft` | The tail mass the Forward statistics are fitted to. In (0, 1), and not so small that 1 minus it is 1 (about 5.5e-17). |
| `seed` | `INTEGER` | `42` | `--seed` | The seed of those random sequences. Above 0: `hmmbuild`'s 0, an arbitrary seed, would make results vary between runs. |
| `window_beta` | `DOUBLE` | `1e-7` | `--w_beta` | The tail mass left out when `max_instance_length` is computed. DNA and RNA models only: it has no effect for `amino`. In [0, 1]. |
| `window_length` | `INTEGER` | none | `--w_length` | Sets `max_instance_length` itself. DNA and RNA models only: it has no effect for `amino`. Above 0, and at most 20,000,000. |
| `max_insert_length` | `INTEGER` | none | `--maxinsertlen` | Caps the mean length of the inserts counted at each node. 5 or more. |

An option out of its range, or given without the one it belongs to, fails at bind, naming the parameter.

<!-- manual:notes -->
#### The alignments

`msa_table` names a table or view with these columns; others are not read.

| Column | Type | |
| --- | --- | --- |
| `read_id` | `VARCHAR`, `BIGINT` or `UUID` | Required. It names a sequence in errors; the model does not depend on it. |
| `aligned_sequence` | `VARCHAR` | Required. One character per column of the alignment. |
| `hmm_name` | `VARCHAR` | Optional. One model is built per name. Without it, the whole table is one alignment, and `name` names the model. |

A NULL in any of them fails the query.

- **Characters.** The alphabet's residues and their synonyms, in either case, and `*`; the gaps `-`, `.` and `_`; and `~` for missing data, at a sequence's ends only (anywhere in a sequence built from a matrix, where it is dropped). For `amino` the residues include `X`, `B`, `Z`, `J`, `U` and `O`; for DNA and RNA, the IUPAC degenerate codes, `X` as `N`, `I` as `A`, and `U` and `T` for each other. Case does not mark inserts. Every other character is refused, whitespace included.
- **Length.** Every sequence of an alignment has the same number of columns.
- **Size.** An alignment past the limits of HMMER's own matrices, where `hmmbuild` can crash, is refused: 74,051,159 columns for `amino` and 119,304,646 for DNA and RNA; and 46,340 sequences under `weighting := 'gsc'`, which compares every two sequences. In DuckDB-Wasm the limits are half of that: 37,025,579 columns, 59,652,322 columns and 23,170 sequences. A model can have at most 1,000,000 match states.
- **Order.** An alignment's sequences are taken in the order the table is read. The order sets the model's `checksum`, and under `weighting := 'gsc'` the model itself, as it does in `hmmbuild`. A table's own order, and that of `read_fastx`, is reproducible under DuckDB's default `preserve_insertion_order`. For a view over a join, an aggregate or `align_mafft`, add an `ORDER BY`.
- **Several models.** Each model's rows must come together. A name that comes back after another model's rows fails the query, so order by `hmm_name` and then by the order within each alignment.
- **Names.** HMMER's files hold a name as one word. So a name that is empty, contains whitespace or a NUL byte, or starts with `#`, is refused.
- **No rows** give no models.

<!-- manual:columns -->
#### build_hmm output columns

One row per model, in [`read_hmm`'s columns](reading.md#hmm-output-columns), in its order and with its types; there is no `filepath`. `format` is `HMMER3/f`. The probabilities are the ones `hmmbuild` holds before it writes them: a file rounds each to five decimals of its logarithm, so a model read back from `hmmbuild`'s file differs from this row in the last digits.

These are NULL:

- `hmm_accession`, `hmm_description`, the six cutoffs, `reference_annotation`, `model_mask` and `consensus_structure`: `hmmbuild` takes them from an alignment file's annotation, which a table of sequences does not carry. Set the ones you know in a query over the rows ([example](#build-models-from-alignments)).
- `max_instance_length` for an `amino` model.
- `checksum` and `alignment_map` for a model built from a matrix.

The rows come in no particular order. The same input gives the same rows on any number of threads.

<!-- manual:examples -->
#### Build models from alignments

<!-- manual:example -->
```sql
-- Align each family's sequences with MAFFT, and build one model per family
CREATE VIEW alignments AS
SELECT family AS hmm_name, read_id, aligned_sequence
FROM align_mafft('family_sequences', sample_id := 'family')
ORDER BY family, sequence_index;
CREATE TABLE family_models AS SELECT * FROM build_hmm('alignments', alphabet := 'amino');

-- Search with them
SELECT hmm_name, read_id, sequence_evalue FROM search_sequences_hmmsearch('proteins', 'family_models');
```

```sql
-- Give a model an accession and gathering cutoffs, to search it with cutoff := 'gathering'
CREATE TABLE curated AS
SELECT * REPLACE ('MY00001' AS hmm_accession,
                  25.0::FLOAT AS gathering_threshold_sequence,
                  22.0::FLOAT AS gathering_threshold_domain)
FROM build_hmm('msa', alphabet := 'amino', name := 'globins');

-- One model per sequence, from BLOSUM45: each group is one row
CREATE VIEW each_protein AS SELECT read_id AS hmm_name, read_id, sequence1 AS aligned_sequence FROM proteins;
SELECT hmm_name, hmm_length FROM build_hmm('each_protein', alphabet := 'amino', single_matrix := true, matrix := 'BLOSUM45');
```

<!-- manual:notes -->
#### One sequence, and set gap probabilities

By default an alignment of one sequence is built like any other. With `single_matrix := true`, `hmmbuild` and this function build it from a score matrix instead, with one node per residue: its gaps and `~` are dropped, and a `*` gets a node of its own. A sequence with no residues, only gaps, `~` and `*`, is refused. One whose only residues are unknown (`X`, or `N` for DNA and RNA) can calibrate to infinite statistics, as a single `X` does, and is refused then. Under `single_matrix`, `gap_open` and `gap_extend` default to 0.02 and 0.4 for `amino`, and 0.03125 and 0.75 for DNA and RNA.

Two of `hmmbuild`'s behaviours to know, which this function keeps:

- **`single_matrix` changes models of several sequences too.** Such a model is built as usual, and then its transitions are overwritten with the gap probabilities above. For an amino acid alignment, `single_matrix := true` gives the same model as `gap_open := 0.02, gap_extend := 0.4`. So don't set it for a table that mixes single sequences and alignments, unless that is what you want.
- **What is computed from the transitions is from before the overwrite.** When they are overwritten, the E-value statistics (`msv_mu` to `forward_lambda`), `composition` and `max_instance_length` stay those of the transitions the model was built with. A model of one sequence built from a matrix has the gap probabilities from the start, so its values are theirs.

`matrix := 'BLOSUM62'` for DNA or RNA builds with `DNA1`, because `hmmbuild` takes `--mx` with its default's text as not given. Any other amino acid matrix is refused there.

<!-- manual:notes -->
#### Differences from hmmbuild

The models are `hmmbuild`'s: the tests compare every column, for each parameter, with what `hmmbuild` 3.4 computes. What differs is around them:

| `hmmbuild` | `build_hmm` |
| --- | --- |
| Reads alignment files, Stockholm and its annotation among them | Reads aligned sequences alone. So `--hand` and `--wgiven`, which need annotation, are not offered |
| Guesses the alphabet when not told | `alphabet` is required |
| Names a model after its alignment, or by `-n` when there is one | Names it by `hmm_name`, or by `name` when there is one |
| Under `--singlemx`, names a model of one sequence after that sequence, whatever `-n` says | Names it like any other |
| Takes any name, and can write a file HMMER cannot read back | Refuses such a name |
| Drops whitespace inside a FASTA file's sequence | Refuses it, so that a column of the alignment is a column of every row |
| Aborts on one sequence without residues under `--singlemx` | An error that names the sequence |
| `--eset` takes any number; at 0 it writes a model HMMER cannot read, and below 0 it can abort | `effective_sequence_count` must be above 0 |
| `--seed 0` picks an arbitrary seed | `seed` must be above 0 |
| Ignores `--w_length` at 0 or below, and takes one `read_hmm` and the searches refuse | `window_length` must be above 0, and at most 20,000,000 |
| Writes a model whose calibration gave an infinite statistic, as a very low `--eset` under `--plaplace` can, or a sequence of `X` or `N` alone under `--singlemx` | An error |
| Takes a calibration count of 1 (`--EmN`, `--EvN`, `--EfN`), and then fails on every alignment | At least 2 |
| Builds a model of any length | At most 1,000,000 match states |
| Can crash on an alignment too large for its matrices, or on a very large calibration | An error |
| Ignores `--ere` and `--esigma` without entropy weighting, and `--mx` without `--singlemx` | Refuses them there |
| `--mxfile` reads a score matrix from a file | Not offered: only the built-in matrices |

<!-- manual:notes -->
#### build_hmm errors

A model that cannot be built fails the query, and no rows are kept. The error names the model and, where one is at fault, the sequence:

```
build_hmm: model 'globins', sequence 'MYG_PHYCA': has '1' at column 1, which alphabet amino does not take
build_hmm: model 'globins' resumes after model 'fn3': group each model's rows together, in its alignment's order
build_hmm: model 'x': Alignment x has no consensus columns w/ > 50% residues - can't build a model.
```

- When several models fail, the error is the first one's in the order the table is read.
- Where HMMER refuses an alignment, the message is HMMER's own. For the last error above, HMMER also writes a line to the process's standard error, `hmm construction error during trace counting`.
- A matrix that is not built in for the alphabet (`no matrix named blosum62 is available as a built-in`) fails before any row is read, so the error names no model.

<!-- manual:notes -->
#### build_hmm threads and memory

Models are built in parallel on DuckDB's threads (`SET threads`), whatever the query does with the rows. Each model is built on one thread, so a single large alignment uses only one.

The table is read once, in its own order, and not sorted. Each alignment is built once its last row has been read, and its row goes out when it is done. At most two models per thread are in memory, as alignments or as finished rows, so memory follows the size of the alignments and not their number: with alignments of 98 sequences and 117 columns, the process's peak resident memory on 8 threads was 162 MiB for 400 models and 185 MiB for 4,000. One alignment is held whole. With 117 columns, the peak was 158 MiB for 18,620 sequences and 285 MiB for 55,860, about 30 bytes per position. DuckDB's `memory_limit` does not cover this memory.

Writing the models can take more memory than building them. DuckDB's Parquet writer keeps a row group, 122,880 rows by default, in memory until it is complete, and each model's row holds probabilities for every node. Models for all 53,275 families of Pfam 39.0, written by one `COPY`, made a single row group, and the process peaked at about 7 GiB. If that is too much for the machine, set a smaller `ROW_GROUP_SIZE` in the `COPY`, but no smaller than it needs to be: DuckDB reads Parquet best in row groups of 100,000 rows or more, and many small ones slow down later queries on the file.

A cancelled query, or one past its `max_execution_time`, stops before the next model on each thread. A model being built is finished first, and so is the chunk of rows being read: a view that must finish its own work before its first row, such as one with an `ORDER BY` or over `align_mafft`, finishes it.
