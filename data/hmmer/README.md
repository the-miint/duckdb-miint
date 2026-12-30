# HMMER profile fixtures

Inputs for the HMMER tests: profile HMMs, and the tutorial's target sequences, from HMMER's and Easel's own
source distributions, copied from the vendored fork (`ext/hmmer`, the-miint/hmmer at `3a9f83bd`, which is
HMMER 3.4 with Easel 0.49).
Each test's expected header values are as written in these files. Where HMMER computes a value as it reads
a model (the consensus of a model older than HMMER3/e, and every statistic of a HMMER2 model), the expected
value is what the fork's `hmmconvert` prints for the same file.
A search's expected values come from the fork's parity oracles, run on these files:
`ext/hmmer/miint/oracle_hmmsearch.c` runs `hmmsearch`'s pipeline and prints every domain at full precision,
and `ext/hmmer/miint/oracle_nhmmer.c` runs `nhmmer`'s serial search and prints every hit at full precision,
with each profile settled first, as `search_sequences_nhmmer` settles it (the fork's `miint/README.md` says why).
The fork's `miint/README.md` says how to build them ("Building the parity oracle", and `oracle_nhmmer`
under "Testing").
`make_hmmsearch_expected.sh` and `make_nhmmer_expected.sh` write the searches' expected-value files below
from the oracles and the fork's `hmmsearch` and `nhmmer`; their headers say how to run them.
`ext/hmmer/miint/oracle_hmmbuild.c` runs `hmmbuild`'s serial build and prints each model's columns at full
precision. `make_hmmbuild_expected.sh` writes `build_hmm`'s alignments and expected values from it.

## Licence and attribution

The files are distributed as HMMER and Easel distribute them:

- from HMMER's `tutorial/` and `testsuite/`: HMMER's 3-clause BSD licence, `ext/hmmer/LICENSE`;
- from Easel's `demotic/examples/`: Easel's BSD licence, `ext/hmmer/easel/LICENSE`.

Both licences, with their copyright holders and years, are in `THIRD_PARTY_LICENSES.md` (HMMER and Easel).

Several models are built from public family databases, as their accessions show: `PF…` models from Pfam,
`MADE1` (`DF0000629.2`) from Dfam.

Two files come from other public databases, and are made here as the commands at the end say:

- `RF00001.hmm.gz`, built from Rfam 15.1's seed alignment of the 5S rRNA family. Rfam's release README:
  "Rfam is freely available and in the public domain under the Creative Commons Zero licence."
- `ecoli_5S_regions.fa`, cut from NCBI RefSeq's NC_000913.3, the genome of *Escherichia coli* K-12
  MG1655. NCBI places no restrictions on the use or distribution of the sequence data in its
  databases (NCBI's website and data usage policies).

What `make_nhmmer_expected.sh` writes from them is distributed on the same terms.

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
| `RF00001.hmm.gz` | made here, below | `5S_rRNA` (RF00001): HMMER3/f, RNA; MAXL 188; GA and TC 38, NC 37.9 |
| `dna_target.fa.gz` | `tutorial/dna_target.fa` | `humanchr1_frag`, 330000 residues of human chromosome 1, FASTA: the target the tutorial searches with `MADE1` using `nhmmer` |
| `globins45.fa` | `tutorial/globins45.fa` | 45 globin sequences, FASTA: the targets the tutorial searches with `globins4` |
| `7LESS_DROME.fa` | `tutorial/7LESS_DROME`, converted | `7LESS_DROME`, the Drosophila sevenless protein (UniProt P13368), 2554 residues: the target the tutorial searches with `fn3` and `Pkinase`. Converted from UniProt text to FASTA with the fork's `esl-reformat fasta` |
| `residues.fa` | written by `make_hmmsearch_expected.sh` from `globins45.fa` | 13 records of `globins45.fa`'s first sequence, `MYG_ESCGI`: as is, in lower case, with `*` at its end, and with each other character hmmsearch's FASTA reader takes inserted after residue 70 (the gap synonyms `.` and `_`, `*`, `~`, and `X B Z J U O`), each record named for its change |
| `MADE1_seeds.fa` | written by `make_hmmsearch_expected.sh` from `tutorial/MADE1.sto` | The 100 sequences of MADE1's seed alignment (segments of the human genome, named by their coordinates), without the alignment's gaps, each followed by its reverse complement (`<name>_rc`): 200 DNA records. `hmmsearch` searches only the strand it is given |
| `hmmsearch_oracle.tsv.gz` | written by `make_hmmsearch_expected.sh` | The oracle's rows for the tutorial's searches (globins4 against `globins45.fa`; fn3 and Pkinase against `7LESS_DROME.fa`), by default and once per `hmmsearch` option a search parameter stands for, Pkinase against `globins45.fa` with the filter options, and MADE1 against `MADE1_seeds.fa` by default. Each row is a domain of a reported sequence, after the run's pair, name and options |
| `hmmsearch_domtblout.tsv.gz`, `hmmsearch_tblout.tsv.gz` | written by `make_hmmsearch_expected.sh` | The fork's `hmmsearch --domtblout` and `--tblout` for each tutorial pair, for MADE1 against `MADE1_seeds.fa`, and for globins4 against `residues.fa`, by default, without their comment lines (which name paths and the date). Each line is as `hmmsearch` writes it, after its pair (`globins4-globins45`, as in `hmmsearch_oracle.tsv.gz`) |
| `ecoli_5S_regions.fa` | made here, below | Four regions of 4000 residues of NC_000913.3, each named by its place in the genome (1-based, inclusive), around its 5S rRNA genes as `RF00001` finds them: two hits on the top strand, and three on the bottom, two of them in one region, starting 245 residues apart |
| `ecoli_5S_reads.fa` | written by `make_nhmmer_expected.sh` from `ecoli_5S_regions.fa` | 312 read-length records: the 150-residue windows of each region, one starting every 100 residues, each named by its place in the genome and followed by its reverse complement (`<name>_rc`) |
| `RF00001_cutoffs.hmm.gz` | written by `make_nhmmer_expected.sh` from `RF00001.hmm.gz` | `RF00001` with NC 40, GA 50 and TC 55, which `ecoli_5S_reads.fa`'s hits fall between, so that each cutoff reports different hits; `RF00001`'s own GA and TC are the same |
| `MADE1_dense.fa.gz` | written by `make_nhmmer_expected.sh` from `dna_target.fa.gz` and `MADE1_seeds.fa` | Two targets: `pre`, the first 100000 residues of `dna_target.fa`, and `dense`, 600 MADE1 copies in 647 kb (three passes over `MADE1_seeds.fa`, each seed after the next 1000 residues of `dna_target.fa`). `dense`'s hits are close enough that `nhmmer`'s blocks cut through them, so their values depend on the block length |
| `nhmmer_oracle.tsv.gz` | written by `make_nhmmer_expected.sh` | `oracle_nhmmer`'s rows: MADE1 against `dna_target.fa` by default and once per `nhmmer` option a search parameter stands for, but `--seed` and the cutoffs (MADE1 has none); MADE1 against `dense` at the default block length, 50211 and 61001, and against both targets at the default and 50211, and against `dense` with another seed and without null2; `RF00001` against the regions by default and on each strand, and against the reads by default and on the top strand; `RF00001_cutoffs` against the reads with each cutoff. Each row is a reported hit, after the run's pair, name and options |
| `nhmmer_tblout.tsv.gz` | written by `make_nhmmer_expected.sh` | The fork's `nhmmer --cpu 0 --tblout` for each pair's default run, without its comment lines. Each line is as `nhmmer` writes it, after its pair (`MADE1-dna_target`, as in `nhmmer_oracle.tsv.gz`) |
| `globins4.afa`, `fn3.afa`, `Pkinase.afa`, `MADE1.afa` | written by `make_hmmbuild_expected.sh` from `tutorial/*.sto` | The tutorial's four alignments as aligned FASTA (`esl-reformat afa`), one sequence per line: their annotation dropped, every gap written as `.`, residues in upper case |
| `fn3_reversed.afa` | written by `make_hmmbuild_expected.sh` from `fn3.afa` | `fn3.afa`'s records in reverse order, whose model differs from `fn3.afa`'s under Gerstein/Sonnhammer/Chothia weights |
| `single.afa`, `single_degenerate.afa`, `single_dna.afa` | written by `make_hmmbuild_expected.sh` from `globins4.afa` and `MADE1.afa` | One-sequence alignments: `HBB_HUMAN` without its gaps; the same with residues 10, 20, ..., 60 replaced by `B Z J X U O`; MADE1's first sequence without its gaps |
| `fragments.afa` | written by `make_hmmbuild_expected.sh` from `globins4.afa` | `globins4.afa` and two fragments, `FRAG_N` (`HBB_HUMAN` with columns 1-110 gapped, 53 residues) and `FRAG_C` (`MYG_PHYCA` with columns 60-171 gapped, 48 residues), of 171 columns |
| `ends_missing.afa`, `lowercase_gaps.afa`, `all_gap_column.afa` | written by `make_hmmbuild_expected.sh` from `globins4.afa` | `globins4.afa` with `HBB_HUMAN`'s and `HBA_HUMAN`'s flanking gaps written as `~` (missing data); with `HBA_HUMAN` and `MYG_PHYCA` in lower case and their gaps written as `-` and `_` (the same alignment to Easel, so the same model); with a column of gaps after column 60 |
| `made1_8.afa`, `made1_8_u.afa`, `made1_8_rna.afa` | written by `make_hmmbuild_expected.sh` from `MADE1.afa` | `MADE1.afa`'s first 8 records; the same with `T` written as `U` in every other record (DNA's `U` is `T`, so the same model); the same with every `T` written as `U`, for RNA |
| `globins4_stop.afa`, `made1_8_degenerate.afa` | written by `make_hmmbuild_expected.sh` from `globins4.afa` and `made1_8.afa` | `globins4.afa` with a `*` after each sequence and `HBA_HUMAN`'s 30th residue written as `*` (Easel's nonresidue: read as a gap or a residue, or refused, it gives another model); `made1_8.afa` with its first record in lower case, its third record's residues 5, 10, ..., 55 written as `R Y M K S W H B V D N`, and its fifth record's residues 10, 20, 30 and 40 written as `X`, `I` (Easel reads them as `N` and `A`), `n` and `r` |
| `hmmbuild_oracle.tsv.gz` | written by `make_hmmbuild_expected.sh` | `oracle_hmmbuild`'s row for each alignment above, built by default, and once per `hmmbuild` option a `build_hmm` parameter stands for, on an alignment whose model the option changes. Each row is a model, in `read_hmm`'s columns without `filepath`, after the run's alignment file, name and `hmmbuild` options |
| `hmmbuild_hmmsearch_domtblout.tsv.gz`, `hmmbuild_hmmsearch_tblout.tsv.gz`, `hmmbuild_nhmmer_tblout.tsv.gz` | written by `make_hmmbuild_expected.sh` | The fork's own `hmmbuild` models of `globins4.afa` and `MADE1.afa`, searched: `hmmsearch --domtblout` and `--tblout` against `globins45.fa`, and `nhmmer --cpu 0 --tblout` against `MADE1_seeds.fa`, without their comment lines. Each line is as HMMER writes it, after its pair (`globins4-globins45`, `MADE1-MADE1_seeds`) |

Write the searches' and the builder's expected values on x86-64, with HMMER built without fused multiply-adds (the default there):
`docs/internals/embedded-tools.md`, HMMER, "The expected values are x86-64 values", says why.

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

`RF00001.hmm.gz` was built by the fork's `hmmbuild` (`ext/hmmer` at `4adc77bf`) with its default options,
from Rfam 15.1's `Rfam.seed.gz` (md5 `9a5fd1203aac3eaf3a00200f429e5aee`), with the fork's Easel miniapps:

```sh
curl -fsS -o Rfam.seed.gz https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/Rfam.seed.gz
gzip -dc Rfam.seed.gz > Rfam.seed
esl-afetch --index Rfam.seed
esl-afetch -o RF00001.sto Rfam.seed RF00001
hmmbuild -o /dev/null RF00001.hmm RF00001.sto
gzip -n < RF00001.hmm > data/hmmer/RF00001.hmm.gz
```

Its `DATE` line is when it was built.

`ecoli_5S_regions.fa` was cut from RefSeq's assembly GCF_000005845.2 (md5 of the download
`c13d459b5caa702ff7e1f26fe44b8ad7`), whose one sequence is NC_000913.3:

```sh
curl -fsS -O https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz
gzip -dc GCF_000005845.2_ASM584v2_genomic.fna.gz |
	awk -v regions='226801-230800 2724101-2728100 3421501-3425500 4038601-4042600' '
		NR == 1 { id = substr($1, 2); next }
		{ g = g $0 }
		END {
			n = split(regions, r, " ")
			for (i = 1; i <= n; i++) {
				split(r[i], b, "-"); s = substr(g, b[1], b[2] - b[1] + 1)
				print ">" id ":" r[i]; for (j = 1; j <= length(s); j += 60) print substr(s, j, 60)
			}
		}' > data/hmmer/ecoli_5S_regions.fa
```

The regions are where the fork's `nhmmer --cpu 0` finds `RF00001` in the whole genome (eight hits), chosen so
that both strands have hits.
