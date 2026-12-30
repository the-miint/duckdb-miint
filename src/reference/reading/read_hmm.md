<!-- manual:requires hmmer -->
### HMMER profile HMMs

<!-- manual:summary -->
Read the profile HMMs in a HMMER model file, as `hmmbuild` writes it and as Pfam and Dfam distribute it.

Call the `read_hmm` table function, or name a `.hmm` or `.hmm.gz` file in `FROM` ([Reading a file by its name](#reading-a-file-by-its-name)). Each row is one whole model: its header, its E-value statistics, its emission and transition probabilities, and its per-node annotation lines.

A table or view of these rows is what [`search_sequences_hmmsearch`](search.md#profile-hmm-search) searches sequences against, as HMMER's `hmmsearch` does, and, for DNA and RNA models, [`search_sequences_nhmmer`](search.md#nucleotide-profile-hmm-search), as `nhmmer` does: select the models you want, and search only those. [`build_hmm`](search.md#building-profile-hmms) builds such rows from your own alignments, as `hmmbuild` does.

**Basic example:**

<!-- manual:example -->
```sql
SELECT * FROM 'Pfam-A.hmm.gz';

SELECT hmm_name, hmm_accession, hmm_length FROM read_hmm('models/*.hmm');
```

<!-- manual:parameters -->
#### HMM parameters

- `filename` (VARCHAR or VARCHAR[]): Path to model file(s), or a glob pattern (e.g., `'models/*.hmm'`)
    - **Glob patterns**: When a single VARCHAR contains glob characters (`*`, `?`, `[`), files are expanded and sorted alphabetically
    - **Arrays**: VARCHAR[] elements are treated as literal paths (no glob expansion)
- `include_filepath` (BOOLEAN, optional, default false): Add a `filepath` column to the output

<!-- manual:columns -->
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
- Node 0 is the begin node, B. It has no match state, and so no match emissions; its two lines have columns of their own. `node0_insert_emissions` are insert state 0's emissions. `node0_transitions` are B → M<sub>1</sub> (`mm`), B → I<sub>0</sub> (`mi`), B → D<sub>1</sub> (`md`), I<sub>0</sub> → M<sub>1</sub> (`im`) and I<sub>0</sub> → I<sub>0</sub> (`ii`), then `dm` and `dd`, of the delete state 0 that does not exist: 1 and 0 as HMMER usually writes them, but a model whose gap extend probability was set (`hmmbuild --pextend` or `--singlemx`, and [`build_hmm`](search.md#building-profile-hmms)'s `gap_extend` and `single_matrix`) has that there too. A HMMER3 model's are read from the file like any other.
- `composition` is the model's average residue composition, as `hmmbuild` computed it: its match and insert emissions, each state's weighted by how often a sequence is expected to pass through it. `hmmsearch`'s composition bias filter uses it. NULL when the model has no `COMPO` line.
- `reference_annotation`, `model_mask` and `consensus_structure` hold one character per node, node k at position k, as `consensus` does. `model_mask` holds the file's character for each node: HMMER treats a node as masked when it is `m`. HMMER reads it from `HMMER3/f` on. `alignment_map` is each node's column in the alignment the model was built from. Each is NULL when the header says `no` (`RF no`, and so on).
- HMMER's binary format, and `hmmbuild`, can also carry a surface accessibility line (`CA`) that no text model file holds; it is not output.

<!-- manual:notes -->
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

<!-- manual:examples -->
#### Select and search profile HMMs

<!-- manual:example -->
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
