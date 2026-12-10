# HMMER profile fixtures

Inputs for the HMMER tests: profile HMMs, and the tutorial's target sequences, from HMMER's and Easel's own
source distributions, copied from the vendored fork (`ext/hmmer`, the-miint/hmmer at `3a9f83bd`, which is
HMMER 3.4 with Easel 0.49).
Each test's expected header values are as written in these files. Where HMMER computes a value as it reads
a model (the consensus of a model older than HMMER3/e, and every statistic of a HMMER2 model), the expected
value is what the fork's `hmmconvert` prints for the same file.
A search's expected values come from the fork's parity oracle, `ext/hmmer/miint/oracle_hmmsearch.c`, run on
these files. It runs `hmmsearch`'s pipeline and prints every domain at full precision. The fork's
`miint/README.md`, under "Building the parity oracle", says how to build it.
`make_hmmsearch_expected.sh` writes the search's expected-value files below from the oracle and the fork's
`hmmsearch`; its header says how to run it.

## Licence and attribution

The files are distributed as HMMER and Easel distribute them:

- from HMMER's `tutorial/` and `testsuite/`: HMMER's 3-clause BSD licence, `ext/hmmer/LICENSE`;
- from Easel's `demotic/examples/`: Easel's BSD licence, `ext/hmmer/easel/LICENSE`.

Both licences, with their copyright holders and years, are in `THIRD_PARTY_LICENSES.md` (HMMER and Easel).

Several models are built from public family databases, as their accessions show: `PF…` models from Pfam,
`MADE1` (`DF0000629.2`) from Dfam.

## Files

The larger files are gzipped with `gzip -n` (no name or timestamp in the header); each decompresses to its
source byte for byte.

| File | Source (under `ext/hmmer/`) | Models |
|---|---|---|
| `globins4.hmm.gz` | `tutorial/globins4.hmm` | `globins4`: HMMER3/f, amino; no accession, description or cutoffs |
| `fn3.hmm.gz` | `tutorial/fn3.hmm` | `fn3` (PF00041.13): HMMER3/f, amino; GA, TC and NC |
| `Pkinase.hmm.gz` | `tutorial/Pkinase.hmm` | `Pkinase` (PF00069.17): HMMER3/f, amino; GA, TC and NC |
| `MADE1.hmm.gz` | `tutorial/MADE1.hmm` | `MADE1` (DF0000629.2): HMMER3/f, DNA; MAXL |
| `example.hmm.gz` | `easel/demotic/examples/example.hmm` | `US2`, `Glyco_transf_28`: HMMER3/b, amino; no CONS column, so HMMER computes the consensus |
| `example.hmm2.gz` | `easel/demotic/examples/example.hmm2` | `Orn_DAP_Arg_deC`, `NIF3`: HMMER2.0, amino; HMMER calibrates their statistics as it reads them |
| `XYPPX.hmm` | `testsuite/XYPPX.hmm` | `XYPPX` (PF02162.8): HMMER3/e, amino; GA, TC and NC. Small and plain, so tests derive malformed models from it with `read_text` |
| `XYPPX.hmm.gz` | the same | The same bytes, gzipped |
| `ecori.hmm2` | `testsuite/i15-hmmconvert.pl`, the `h2_nt_file` here-document | `ecori`: HMMER2.0, nucleic (DNA to HMMER 3). Plain, for the same reason as `XYPPX.hmm` |
| `globins45.fa` | `tutorial/globins45.fa` | 45 globin sequences, FASTA: the targets the tutorial searches with `globins4` |
| `7LESS_DROME.fa` | `tutorial/7LESS_DROME`, converted | `7LESS_DROME`, the Drosophila sevenless protein (UniProt P13368), 2554 residues: the target the tutorial searches with `fn3` and `Pkinase`. Converted from UniProt text to FASTA with the fork's `esl-reformat fasta` |
| `residues.fa` | written by `make_hmmsearch_expected.sh` from `globins45.fa` | 13 records of `globins45.fa`'s first sequence, `MYG_ESCGI`: as is, in lower case, with `*` at its end, and with each other character hmmsearch's FASTA reader takes inserted after residue 70 (the gap synonyms `.` and `_`, `*`, `~`, and `X B Z J U O`), each record named for its change |
| `MADE1_seeds.fa` | written by `make_hmmsearch_expected.sh` from `tutorial/MADE1.sto` | The 100 sequences of MADE1's seed alignment (segments of the human genome, named by their coordinates), without the alignment's gaps, each followed by its reverse complement (`<name>_rc`): 200 DNA records. `hmmsearch` searches only the strand it is given |
| `hmmsearch_oracle.tsv.gz` | written by `make_hmmsearch_expected.sh` | The oracle's rows for the tutorial's searches (globins4 against `globins45.fa`; fn3 and Pkinase against `7LESS_DROME.fa`), by default and once per `hmmsearch` option a search parameter stands for, Pkinase against `globins45.fa` with the filter options, and MADE1 against `MADE1_seeds.fa` by default. Each row is a domain of a reported sequence, after the run's pair, name and options |
| `hmmsearch_domtblout.tsv.gz`, `hmmsearch_tblout.tsv.gz` | written by `make_hmmsearch_expected.sh` | The fork's `hmmsearch --domtblout` and `--tblout` for each tutorial pair, for MADE1 against `MADE1_seeds.fa`, and for globins4 against `residues.fa`, by default, without their comment lines (which name paths and the date). Each line is as `hmmsearch` writes it, after its pair (`globins4-globins45`, as in `hmmsearch_oracle.tsv.gz`) |

## The search's expected values are x86 values

`hmmsearch_oracle.tsv.gz` and `hmmsearch_domtblout.tsv.gz` were written on x86-64 Linux, where HMMER uses its SSE
implementation. On arm64 (Apple Silicon, or Linux on ARM) HMMER uses its NEON implementation, which sums in a
different order, so its scores differ by more than the tests allow. On an M1 Max, at the fork's
`36a8fb0`: bit scores differ by up to 4.6e-6 relative, biases by 4.3e-5 and mean posteriors by 9.3e-7, against
a tolerance of 5e-7. `hmmsearch_tblout.tsv.gz`, printed at lower precision, was the same. On that machine
`search_sequences_hmmsearch.test` fails at its first comparison with the oracle, and 4 of the 53 `[hmmer]` C++
test cases fail.

That is HMMER's own result on arm64, not an error in duckdb-miint's search. The fixtures are not split by
architecture. To check the search on an arm64 machine, build that architecture's expected values
outside the repository, and run the C++ tests against them:

```sh
R=$PWD                     # the repository's root
S=<a scratch directory>
C=$(git rev-parse HEAD:ext/hmmer)   # the fork's pinned commit
git clone ext/hmmer "$S/hmmer" && (cd "$S/hmmer" && git checkout -q "$C" \
  && git -c protocol.file.allow=always submodule update --init \
  && autoconf && CC=clang ./configure && make -j)   # configure says "Activating ARM Neon"
(cd "$S/hmmer" && clang -O2 -Isrc -Ieasel -o oracle_hmmsearch miint/oracle_hmmsearch.c \
  src/libhmmer.a easel/libeasel.a libdivsufsort/libdivsufsort.a -lpthread -lm)
mkdir -p "$S/root/data" "$S/root/ext" && cp -R data/hmmer "$S/root/data/" && ln -s "$S/hmmer" "$S/root/ext/hmmer"
(cd "$S/root" && bash data/hmmer/make_hmmsearch_expected.sh "$S/hmmer/oracle_hmmsearch" "$S/hmmer/src/hmmsearch")
(cd "$S/root" && "$R/build/release/extension/miint/tests" "[hmmer]")
```

On the M1 Max above, all 53 cases passed against that machine's own values, and on globins4 against
`globins45.fa` every compared value matched exactly.

`ecori.hmm2` was extracted with

```sh
awk '/^sub h2_nt_file/{w=1} /^sub h2_aa_file/{w=0} /<<"EOF"/{on=1; next} /^EOF$/{on=0} on && w' \
    ext/hmmer/testsuite/i15-hmmconvert.pl > data/hmmer/ecori.hmm2
```

One file is not a model, and is made here rather than copied: `truncated_fasta.fa.gz`, a gzipped FASTA
record of 1.2 MB with the last 200 bytes of the gzip stream cut off, so that reading it to the end fails. It
was written with

```sh
python3 -c 'import gzip; body = ">seq1 not a model\n" + ("ACGT" * 15 + "\n") * 20000; data = gzip.compress(body.encode(), mtime=0); open("data/hmmer/truncated_fasta.fa.gz", "wb").write(data[:-200])'
```

One model is made here as well: `dice.hmm`, `dice`, a HMMER3/f model of two nodes with HMMER's toy `dice`
alphabet, which no file in HMMER's or Easel's distributions uses. It was written by hand and then rewritten by
the fork's `hmmconvert`, which writes it back unchanged, so it is in HMMER's own form.
