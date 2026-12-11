#!/bin/bash
# Writes the expected values of test/sql/search_sequences_hmmsearch.test and
# test/cpp/test_HmmerSearch.cpp: HMMER's own results for the tutorial's searches, run
# on this directory's files.
#
# Usage: data/hmmer/make_hmmsearch_expected.sh <oracle_hmmsearch> <hmmsearch>
#   <oracle_hmmsearch>  the parity oracle, built from ext/hmmer/miint/oracle_hmmsearch.c as
#                       ext/hmmer/miint/README.md says
#   <hmmsearch>         HMMER's hmmsearch, built from ext/hmmer
# Run from the repository's root. Writes, in data/hmmer/:
#   residues.fa               globins45.fa's first sequence as is, in lower case, with '*' at its end,
#                             and with each other character hmmsearch's FASTA reader takes inserted
#                             after its residue 70: the gap synonyms '.' and '_', '*', '~', and the
#                             ambiguity codes and rare residues X B Z J U O.
#   MADE1_seeds.fa            the 100 seed sequences of HMMER's tutorial/MADE1.sto (ext/hmmer),
#                             without their gaps, each followed by its reverse complement (<name>_rc):
#                             hmmsearch searches only the strand it is given.
#   hmmsearch_oracle.tsv.gz   every run's rows from the oracle, at full precision: one row per
#                             domain of each reported sequence, with the run's pair, name and
#                             hmmsearch options in front. gzip -n, so the bytes depend only on
#                             the rows.
#   hmmsearch_domtblout.tsv.gz, hmmsearch_tblout.tsv.gz
#                             hmmsearch's --domtblout and --tblout for each pair's default
#                             run (MADE1's included), and for globins4 against residues.fa, without the comment
#                             lines (which name paths and the date): each line as hmmsearch
#                             writes it, with the pair in front. gzip -n.
#
# The runs: each pair by default and once per search parameter, with the hmmsearch option
# the parameter stands for. Then, on Pkinase against globins45 (where nothing passes the
# filters by default), the three filter thresholds and the bias filter, from "loose" (all
# three thresholds 0.5), with one threshold put back to its default, or the bias filter
# off. A run hmmsearch refuses (a cutoff the model lacks) has no rows. Last, a DNA search: MADE1
# against MADE1_seeds.fa, by default.
set -euo pipefail
ORACLE=$1
HMMSEARCH=$2
D=data/hmmer
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

for m in globins4 fn3 Pkinase MADE1; do gzip -dc "$D/$m.hmm.gz" > "$TMP/$m.hmm"; done

# The seeds: each sequence's rows of the alignment, joined in order, without gaps. In awk, which
# refuses any line or residue it doesn't expect: Easel's esl-reformat and esl-alirev would still
# leave the strands to interleave and rename, and miint's own reverse complement would make the
# fixture depend on the extension it tests.
awk '
	BEGIN { split("A T C G a t c g", p, " "); for (i = 1; i < 8; i += 2) { comp[p[i]] = p[i + 1]; comp[p[i + 1]] = p[i] } }
	/^#/ || /^\/\// || NF == 0 { next }
	NF != 2 { print "unexpected line: " $0 > "/dev/stderr"; exit 1 }
	{ if (!($1 in seq)) order[++n] = $1; seq[$1] = seq[$1] $2 }
	END {
		for (k = 1; k <= n; k++) {
			s = seq[order[k]]; gsub(/[-._~]/, "", s); rc = ""
			for (i = length(s); i >= 1; i--) {
				c = substr(s, i, 1)
				if (!(c in comp)) { print "unexpected residue " c " in " order[k] > "/dev/stderr"; exit 1 }
				rc = rc comp[c]
			}
			print ">" order[k]; print s; print ">" order[k] "_rc"; print rc
		}
	}' ext/hmmer/tutorial/MADE1.sto > "$D/MADE1_seeds.fa"

PARAMETERS=(
	"default|"
	"z|-Z 1000"
	"domain_z|--domZ 50"
	"seed|--seed 7"
	"max_evalue|-E 1e-60"
	"min_bit_score|-T 200"
	"include_max_evalue|--incE 1e-64"
	"include_min_bit_score|--incT 210"
	"cutoff_gathering|--cut_ga"
	"cutoff_trusted|--cut_tc"
	"cutoff_noise|--cut_nc"
	"max_sensitivity|--max"
	"msv_threshold|--F1 0.001"
	"viterbi_threshold|--F2 1e-30"
	"forward_threshold|--F3 1e-60"
	"bias_filter|--nobias"
	"null2|--nonull2"
)
FILTERS=(
	"default|"
	"max_sensitivity|--max"
	"loose|--F1 0.5 --F2 0.5 --F3 0.5"
	"loose_msv_default|--F2 0.5 --F3 0.5"
	"loose_viterbi_default|--F1 0.5 --F3 0.5"
	"loose_forward_default|--F1 0.5 --F2 0.5"
	"loose_no_bias_filter|--F1 0.5 --F2 0.5 --F3 0.5 --nobias"
)

HEADER=""
: > "$TMP/rows.tsv"
run() { # <model> <targets> <run name> <options>
	local model=$1 targets=$2 name=$3 options=$4 out
	out="$TMP/run.tsv"
	# shellcheck disable=SC2086 # the options are words
	if "$ORACLE" $options "$TMP/$model.hmm" "$D/$targets.fa" > "$out" 2> "$TMP/run.err"; then
		if [ -z "$HEADER" ]; then HEADER=$(head -1 "$out"); fi
		tail -n +2 "$out" | awk -v p="$model-$targets" -v r="$name" -v o="$options" \
			'BEGIN { OFS = "\t" } { print p, r, o, $0 }' >> "$TMP/rows.tsv"
	else
		grep -q 'unavailable on model' "$TMP/run.err" # the only refusal expected
	fi
}
for pair in globins4:globins45 fn3:7LESS_DROME Pkinase:7LESS_DROME; do
	for p in "${PARAMETERS[@]}"; do run "${pair%%:*}" "${pair#*:}" "${p%%|*}" "${p#*|}"; done
done
for p in "${FILTERS[@]}"; do run Pkinase globins45 "${p%%|*}" "${p#*|}"; done
run MADE1 MADE1_seeds default ""

{ printf 'pair\trun\toptions\t%s\n' "$HEADER"; cat "$TMP/rows.tsv"; } | gzip -n -9 > "$D/hmmsearch_oracle.tsv.gz"

awk -v chars='. _ * ~ X B Z J U O' -v labels='dot underscore star tilde X B Z J U O' '
	NR == 1 { name = substr($1, 2); next }
	/^>/ { exit }
	{ seq = seq $0 }
	END {
		print ">" name; print seq
		print ">" name "_lowercase"; print tolower(seq)
		print ">" name "_stop"; print seq "*"
		n = split(chars, c, " "); split(labels, l, " ")
		for (i = 1; i <= n; i++) { print ">" name "_" l[i]; print substr(seq, 1, 70) c[i] substr(seq, 71) }
	}' "$D/globins45.fa" > "$D/residues.fa"

printf 'pair\tline\n' > "$TMP/domtblout.tsv"
printf 'pair\tline\n' > "$TMP/tblout.tsv"
for pair in globins4:globins45 fn3:7LESS_DROME Pkinase:7LESS_DROME globins4:residues MADE1:MADE1_seeds; do
	model=${pair%%:*} targets=${pair#*:}
	"$HMMSEARCH" --noali -o /dev/null --tblout "$TMP/tbl" --domtblout "$TMP/domtbl" "$TMP/$model.hmm" "$D/$targets.fa"
	for t in domtbl tbl; do
		grep -v '^#' "$TMP/$t" | awk -v p="$model-$targets" 'BEGIN { OFS = "\t" } { print p, $0 }' >> "$TMP/${t}out.tsv"
	done
done
for t in domtblout tblout; do gzip -n -9 < "$TMP/$t.tsv" > "$D/hmmsearch_$t.tsv.gz"; done
