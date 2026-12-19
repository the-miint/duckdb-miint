#!/bin/bash
# Writes the expected values of the search_sequences_nhmmer tests: HMMER's own results for
# nhmmer's searches, run on this directory's files.
#
# Usage: data/hmmer/make_nhmmer_expected.sh <oracle_nhmmer> <nhmmer>
#   <oracle_nhmmer>  the parity oracle, built from ext/hmmer/miint/oracle_nhmmer.c as
#                    ext/hmmer/miint/README.md says
#   <nhmmer>         HMMER's nhmmer, built from ext/hmmer
# Run from the repository's root, on x86-64: the tests hold x86-64's values, and other
# platforms within the tolerances docs/internals/embedded-tools.md gives (HMMER, "The expected
# values are x86-64 values"). Reads MADE1.hmm.gz, RF00001.hmm.gz, dna_target.fa.gz,
# MADE1_seeds.fa and ecoli_5S_regions.fa, and writes, in data/hmmer/:
#   MADE1_dense.fa.gz      two targets. "pre": dna_target.fa's first 100000 residues. "dense":
#                          three passes over MADE1_seeds.fa, each seed after the next 1000
#                          residues of dna_target.fa (from its start again once fewer than 1000
#                          are left): 600 MADE1 copies in 647 kb, close enough that nhmmer's
#                          blocks cut through hits. gzip -n.
#   ecoli_5S_reads.fa      read-length targets: the 150-residue windows of ecoli_5S_regions.fa,
#                          one starting every 100 residues, each named by its place in
#                          NC_000913.3 and followed by its reverse complement (<name>_rc).
#   RF00001_cutoffs.hmm.gz RF00001.hmm.gz with other cutoffs, NC 40 < GA 50 < TC 55 bits, which
#                          ecoli_5S_reads' hits fall between, so that each cutoff reports a
#                          different set (RF00001's GA and TC are both 38, below them all).
#                          gzip -n.
#   nhmmer_oracle.tsv.gz   every run's rows from the oracle, at full precision: one row per
#                          reported hit, with the run's pair, name and nhmmer options in front.
#                          gzip -n, so the bytes depend only on the rows.
#   nhmmer_tblout.tsv.gz   nhmmer --cpu 0's --tblout for each pair's default run, without the
#                          comment lines (which name paths and the date): each line as nhmmer
#                          writes it, with the pair in front. gzip -n.
#
# A pair is a model file's name and the targets: dna_target (dna_target.fa.gz), dense (the
# "dense" target of MADE1_dense.fa.gz alone), pre_dense (both its targets), ecoli_5S_regions
# and ecoli_5S_reads. The runs: MADE1 against dna_target by default and once per search
# parameter, with the nhmmer option the parameter stands for, but the seed and the cutoffs
# (MADE1 has none); MADE1 against dense at the default block length and smaller ones, and
# against pre_dense at the default and 50211, which move hits' values (the search cuts its targets as nhmmer does, so it is compared
# at the block length it used), and against dense with another seed (which changes nothing on
# dna_target) and without null2 (whose profile, never rescaled, is searched as built, which
# dna_target's few hits can't tell from the profile settled with null2); RF00001 (5S rRNA, an RNA model) against ecoli_5S_regions by default and on each
# strand, and against ecoli_5S_reads by default and on the top strand; RF00001_cutoffs against
# ecoli_5S_reads with each cutoff.
set -euo pipefail
ORACLE=$1
NHMMER=$2
D=data/hmmer
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

for m in MADE1 RF00001; do gzip -dc "$D/$m.hmm.gz" > "$TMP/$m.hmm"; done
sed -e 's/^GA .*/GA    50.00/' -e 's/^TC .*/TC    55.00/' -e 's/^NC .*/NC    40.00/' "$TMP/RF00001.hmm" \
	> "$TMP/RF00001_cutoffs.hmm"
[ "$(diff "$TMP/RF00001.hmm" "$TMP/RF00001_cutoffs.hmm" | grep -c '^>')" -eq 3 ] # one line each
gzip -n < "$TMP/RF00001_cutoffs.hmm" > "$D/RF00001_cutoffs.hmm.gz"
gzip -dc "$D/dna_target.fa.gz" > "$TMP/dna_target.fa"

# The dense target: dna_target.fa's residues as one string, then the seeds in order, each after
# the next 1000 residues of it.
awk '
	FNR == NR { if (FNR > 1) bg = bg $0; next }
	/^>/ { if (s != "") seed[n++] = s; s = ""; next }
	{ s = s $0 }
	END {
		seed[n++] = s; out = ""; p = 1
		for (r = 0; r < 3; r++) for (i = 0; i < n; i++) {
			out = out substr(bg, p, 1000) seed[i]; p += 1000
			if (p + 1000 > length(bg)) p = 1
		}
		print ">dense"; for (i = 1; i <= length(out); i += 60) print substr(out, i, 60)
	}' "$TMP/dna_target.fa" "$D/MADE1_seeds.fa" > "$TMP/dense.fa"
{
	echo ">pre"
	awk 'NR > 1' "$TMP/dna_target.fa" | tr -d '\n' | cut -c1-100000 | fold -w 60
	cat "$TMP/dense.fa"
} > "$TMP/pre_dense.fa"
gzip -n < "$TMP/pre_dense.fa" > "$D/MADE1_dense.fa.gz"

# The reads, from each region's place in the genome (its name, NC_000913.3:<from>-<to>). In awk,
# which refuses any residue it doesn't expect, so that the fixture doesn't depend on the extension
# it tests.
awk -v len=150 -v step=100 '
	BEGIN { comp["A"] = "T"; comp["T"] = "A"; comp["C"] = "G"; comp["G"] = "C" }
	function emit(   colon, dash, chrom, from, i, k, w, rc, c) {
		colon = index(name, ":"); dash = index(name, "-")
		chrom = substr(name, 1, colon - 1); from = substr(name, colon + 1, dash - colon - 1) + 0
		for (i = 1; i + len - 1 <= length(s); i += step) {
			w = substr(s, i, len); rc = ""
			for (k = len; k >= 1; k--) {
				c = substr(w, k, 1)
				if (!(c in comp)) { print "unexpected residue " c " in " name > "/dev/stderr"; exit 1 }
				rc = rc comp[c]
			}
			print ">" chrom ":" (from + i - 1) "-" (from + i + len - 2); print w
			print ">" chrom ":" (from + i - 1) "-" (from + i + len - 2) "_rc"; print rc
		}
	}
	/^>/ { if (s != "") emit(); name = substr($1, 2); s = ""; next }
	{ s = s $0 }
	END { emit() }' "$D/ecoli_5S_regions.fa" > "$D/ecoli_5S_reads.fa"

cp "$D/ecoli_5S_regions.fa" "$D/ecoli_5S_reads.fa" "$TMP/"

PARAMETERS=(
	"default|"
	"z|-Z 10"
	"strand_plus|--watson"
	"strand_minus|--crick"
	"strand_plus_z|--watson -Z 10"
	"max_evalue|-E 1e-3"
	"min_bit_score|-T 20"
	"include_max_evalue|--incE 1e-10"
	"include_min_bit_score|--incT 40"
	"max_sensitivity|--max"
	"msv_threshold|--F1 0.1"
	"viterbi_threshold|--F2 1e-2"
	"forward_threshold|--F3 1e-4"
	"bias_filter|--nobias"
	"null2|--nonull2"
)
DENSE=(
	"default|"
	"block_length_50211|--block_length 50211"
	"block_length_61001|--block_length 61001"
	"seed|--seed 7"
	"null2|--nonull2"
)
RNA=(
	"default|"
	"strand_plus|--watson"
	"strand_minus|--crick"
)
CUTOFFS=(
	"cutoff_gathering|--cut_ga"
	"cutoff_trusted|--cut_tc"
	"cutoff_noise|--cut_nc"
)

HEADER=""
: > "$TMP/rows.tsv"
run() { # <model> <targets> <run name> <options>
	local model=$1 targets=$2 name=$3 options=$4
	# shellcheck disable=SC2086 # the options are words
	"$ORACLE" $options "$TMP/$model.hmm" "$TMP/$targets.fa" > "$TMP/run.tsv"
	if [ -z "$HEADER" ]; then HEADER=$(head -1 "$TMP/run.tsv"); fi
	tail -n +2 "$TMP/run.tsv" | awk -v p="$model-$targets" -v r="$name" -v o="$options" \
		'BEGIN { OFS = "\t" } { print p, r, o, $0 }' >> "$TMP/rows.tsv"
}
for p in "${PARAMETERS[@]}"; do run MADE1 dna_target "${p%%|*}" "${p#*|}"; done
for p in "${DENSE[@]}"; do run MADE1 dense "${p%%|*}" "${p#*|}"; done
for p in "${DENSE[@]:0:2}"; do run MADE1 pre_dense "${p%%|*}" "${p#*|}"; done
for p in "${RNA[@]}"; do run RF00001 ecoli_5S_regions "${p%%|*}" "${p#*|}"; done
for p in "${RNA[@]:0:2}"; do run RF00001 ecoli_5S_reads "${p%%|*}" "${p#*|}"; done
for p in "${CUTOFFS[@]}"; do run RF00001_cutoffs ecoli_5S_reads "${p%%|*}" "${p#*|}"; done

{ printf 'pair\trun\toptions\t%s\n' "$HEADER"; cat "$TMP/rows.tsv"; } | gzip -n -9 > "$D/nhmmer_oracle.tsv.gz"

printf 'pair\tline\n' > "$TMP/tblout.tsv"
for pair in MADE1:dna_target MADE1:dense MADE1:pre_dense RF00001:ecoli_5S_regions RF00001:ecoli_5S_reads; do
	model=${pair%%:*} targets=${pair#*:}
	"$NHMMER" --cpu 0 --noali -o /dev/null --tblout "$TMP/tbl" "$TMP/$model.hmm" "$TMP/$targets.fa"
	grep -v '^#' "$TMP/tbl" | awk -v p="$model-$targets" 'BEGIN { OFS = "\t" } { print p, $0 }' >> "$TMP/tblout.tsv"
done
gzip -n -9 < "$TMP/tblout.tsv" > "$D/nhmmer_tblout.tsv.gz"
