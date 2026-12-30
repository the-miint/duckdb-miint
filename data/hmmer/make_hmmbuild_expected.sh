#!/bin/bash
# Writes the build_hmm tests' alignments and expected values: HMMER's own models, built by
# hmmbuild's serial loop from this directory's aligned FASTA files.
#
# Usage: data/hmmer/make_hmmbuild_expected.sh <oracle_hmmbuild> <esl-reformat> <hmmbuild> <hmmsearch> <nhmmer>
#   <oracle_hmmbuild>  the parity oracle, built from ext/hmmer/miint/oracle_hmmbuild.c as
#                      ext/hmmer/miint/README.md says
#   <esl-reformat>     Easel's esl-reformat, built from ext/hmmer
#   <hmmbuild> <hmmsearch> <nhmmer>
#                      HMMER's own programs, built from ext/hmmer
# Run from the repository's root, on x86-64: the tests hold x86-64's values, and other
# platforms within the tolerances docs/internals/embedded-tools.md gives (HMMER, "The expected
# values are x86-64 values"). Reads the tutorial's alignments, ext/hmmer/tutorial/*.sto, and
# writes, in data/hmmer/, one alignment per file, each sequence on one line:
#   globins4.afa fn3.afa Pkinase.afa MADE1.afa
#                         the tutorial's alignments, converted by esl-reformat afa, which drops
#                         their annotation, writes every gap as '.' and residues in upper case.
#   fn3_reversed.afa      fn3.afa's records in reverse order, which changes the model under
#                         Gerstein/Sonnhammer/Chothia weights.
#   single.afa            one protein sequence: globins4's HBB_HUMAN without its gaps.
#   single_degenerate.afa the same with residues 10, 20, ..., 60 replaced by B, Z, J, X, U and O.
#   single_dna.afa        one DNA sequence: MADE1's first, without its gaps.
#   fragments.afa         globins4.afa and two fragments: FRAG_N, HBB_HUMAN with columns 1-110
#                         gapped, and FRAG_C, MYG_PHYCA with columns 60-171 gapped. Each has
#                         residues in fewer than half the columns (53 and 48 of 171), so hmmbuild
#                         marks it a fragment; --fragthresh 0.3 marks FRAG_C alone, 0 neither.
#   ends_missing.afa      globins4.afa with HBB_HUMAN's and HBA_HUMAN's leading and trailing gaps
#                         written as '~', missing data, which Easel allows only at a sequence's ends.
#   lowercase_gaps.afa    globins4.afa with HBA_HUMAN in lower case with '-' gaps, and MYG_PHYCA
#                         in lower case with '_' gaps: the same residues and gaps to Easel.
#   all_gap_column.afa    globins4.afa with a column of gaps after column 60.
#   made1_8.afa           MADE1.afa's first 8 records.
#   made1_8_u.afa         the same with T written as U in records 2, 4, 6 and 8: DNA's U is T.
#   made1_8_rna.afa       the same with every T written as U, built as RNA.
#   globins4_stop.afa     globins4.afa with a '*' after each sequence, and HBA_HUMAN's 30th residue
#                         written as '*': Easel's nonresidue, which is neither a residue nor a gap.
#   made1_8_degenerate.afa
#                         made1_8.afa with its first record in lower case; its third record's
#                         residues 5, 10, ..., 55 written as R Y M K S W H B V D N, DNA's degenerate
#                         codes; and its fifth record's residues 10, 20, 30 and 40 written as X and I
#                         (which Easel reads as N and A) and as n and r.
#   hmmbuild_oracle.tsv.gz
#                         every run's row from the oracle, at full precision: the alignment's
#                         file, the run's name and hmmbuild options in front. gzip -n, so the
#                         bytes depend only on the rows.
#   hmmbuild_hmmsearch_domtblout.tsv.gz, hmmbuild_hmmsearch_tblout.tsv.gz
#                         hmmsearch's --domtblout and --tblout for hmmbuild's own model of
#                         globins4.afa against globins45.fa (pair globins4-globins45);
#   hmmbuild_nhmmer_tblout.tsv.gz
#                         nhmmer --cpu 0's --tblout for hmmbuild's own model of MADE1.afa against
#                         MADE1_seeds.fa (pair MADE1-MADE1_seeds). Each without the comment lines
#                         (which name paths and the date): each line as HMMER writes it, with the
#                         pair in front, as make_hmmsearch_expected.sh and make_nhmmer_expected.sh
#                         write theirs. gzip -n.
#
# Each model is named for its file, with -n. The runs: each file built with hmmbuild's defaults;
# each build_hmm parameter's hmmbuild option on an alignment whose model it changes, so that no
# run's row equals its file's default row: globins4 (four sequences) for the consensus, priors,
# gap probabilities and calibration; fn3 (98 sequences) for the weights and the effective
# sequence number; MADE1 (DNA, which alone gets a MAXL) for the window, the insert length and
# clusters (fn3's sequences share too little to cluster at 0.62 or 0.8 identity); fragments for
# the fragment threshold and BLOSUM weights (elsewhere, at 0.62 identity, all of weight 1);
# single and single_dna for the single-sequence score system. --singlemx also on globins4, where
# hmmbuild overwrites a many-sequence model's transitions with its default gap probabilities.
set -euo pipefail
ORACLE=$1
REFORMAT=$2
HMMBUILD=$3
HMMSEARCH=$4
NHMMER=$5
D=data/hmmer
T=ext/hmmer/tutorial
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# One record per line: ">name[ description]<TAB>sequence".
records() { awk '/^>/ { if (h != "") print h "\t" s; h = $0; s = ""; next } { s = s $0 } END { print h "\t" s }' "$1"; }
write() { tr '\t' '\n'; } # records back to aligned FASTA, each sequence on one line

for f in globins4 fn3 Pkinase MADE1; do
	"$REFORMAT" afa "$T/$f.sto" > "$TMP/$f.afa"
	records "$TMP/$f.afa" | write > "$D/$f.afa"
done
records "$D/fn3.afa" | tac | write > "$D/fn3_reversed.afa"

records "$D/globins4.afa" | awk -F'\t' '$1 == ">HBB_HUMAN" { gsub(/[.]/, "", $2); print $1 "\t" $2 }' | write \
	> "$D/single.afa"
records "$D/single.afa" | awk -F'\t' '{
	split("B Z J X U O", r, " "); s = $2
	for (i = 1; i <= 6; i++) s = substr(s, 1, 10 * i - 1) r[i] substr(s, 10 * i + 1)
	print ">HBB_HUMAN_degenerate\t" s }' | write > "$D/single_degenerate.afa"
records "$D/MADE1.afa" | awk -F'\t' 'NR == 1 { gsub(/[.]/, "", $2); print $1 "\t" $2 }' | write > "$D/single_dna.afa"

gap() { # <string> <from> <to>: columns from..to (1-based) as '-'
	awk -v s="$1" -v a="$2" -v b="$3" 'BEGIN { g = ""; for (i = a; i <= b; i++) g = g "-"; print substr(s, 1, a - 1) g substr(s, b + 1) }'
}
{
	records "$D/globins4.afa" | write
	hbb=$(records "$D/globins4.afa" | awk -F'\t' '$1 == ">HBB_HUMAN" { print $2 }')
	myg=$(records "$D/globins4.afa" | awk -F'\t' '$1 == ">MYG_PHYCA" { print $2 }')
	printf '>FRAG_N\n%s\n>FRAG_C\n%s\n' "$(gap "$hbb" 1 110)" "$(gap "$myg" 60 "${#myg}")"
} > "$D/fragments.afa"

records "$D/globins4.afa" | awk -F'\t' '
	$1 == ">HBB_HUMAN" || $1 == ">HBA_HUMAN" {
		match($2, /^[.]*/); l = RLENGTH; match($2, /[.]*$/); r = RLENGTH; n = length($2)
		s = $2; ls = ""; rs = ""
		for (i = 0; i < l; i++) ls = ls "~"
		for (i = 0; i < r; i++) rs = rs "~"
		$2 = ls substr(s, l + 1, n - l - r) rs
	}
	{ print $1 "\t" $2 }' | write > "$D/ends_missing.afa"

records "$D/globins4.afa" | awk -F'\t' '
	$1 == ">HBA_HUMAN" { $2 = tolower($2); gsub(/[.]/, "-", $2) }
	$1 == ">MYG_PHYCA" { $2 = tolower($2); gsub(/[.]/, "_", $2) }
	{ print $1 "\t" $2 }' | write > "$D/lowercase_gaps.afa"

records "$D/globins4.afa" | awk -F'\t' '{ print $1 "\t" substr($2, 1, 60) "-" substr($2, 61) }' | write \
	> "$D/all_gap_column.afa"

records "$D/MADE1.afa" | awk 'NR <= 8' | write > "$D/made1_8.afa"
records "$D/made1_8.afa" | awk -F'\t' 'NR % 2 == 0 { gsub(/T/, "U", $2) } { print $1 "\t" $2 }' | write > "$D/made1_8_u.afa"
records "$D/made1_8.afa" | awk -F'\t' '{ gsub(/T/, "U", $2); print $1 "\t" $2 }' | write > "$D/made1_8_rna.afa"

# put(<sequence>, <"k1 k2 ...">, <"c1 c2 ...">): the sequence with its residue k1 (counting residues,
# not the '.' gaps, from 1) written as c1, and so on.
PUT='function put(s, ks, cs,   k, c, n, i, j, m, ch, out) {
	n = split(ks, k, " "); split(cs, c, " "); j = 0; out = ""
	for (i = 1; i <= length(s); i++) {
		ch = substr(s, i, 1)
		if (ch != ".") { j++; for (m = 1; m <= n; m++) if (j == k[m]) ch = c[m] }
		out = out ch
	}
	return out
}'
records "$D/globins4.afa" | awk -F'\t' "$PUT"'
	$1 == ">HBA_HUMAN" { $2 = put($2, "30", "*") }
	{ print $1 "\t" $2 "*" }' | write > "$D/globins4_stop.afa"
records "$D/made1_8.afa" | awk -F'\t' "$PUT"'
	NR == 1 { $2 = tolower($2) }
	NR == 3 { $2 = put($2, "5 10 15 20 25 30 35 40 45 50 55", "R Y M K S W H B V D N") }
	NR == 5 { $2 = put($2, "10 20 30 40", "X I n r") }
	{ print $1 "\t" $2 }' | write > "$D/made1_8_degenerate.afa"

# <file>|<alphabet>|<run>|<options>
RUNS=(
	"globins4|amino|default|"
	"fn3|amino|default|"
	"Pkinase|amino|default|"
	"MADE1|dna|default|"
	"fn3_reversed|amino|default|"
	"fn3_reversed|amino|weighting_gsc|--wgsc"
	"fn3|amino|weighting_gsc|--wgsc"
	"single|amino|default|"
	"single|amino|single_matrix|--singlemx"
	"single|amino|single_matrix_mx|--singlemx --mx BLOSUM45"
	"single|amino|single_matrix_gaps|--singlemx --popen 0.1 --pextend 0.5"
	"single_degenerate|amino|default|"
	"single_degenerate|amino|single_matrix|--singlemx"
	"single_dna|dna|default|"
	"single_dna|dna|single_matrix|--singlemx"
	"fragments|amino|default|"
	"fragments|amino|fragment_threshold_low|--fragthresh 0.3"
	"fragments|amino|fragment_threshold_none|--fragthresh 0"
	"ends_missing|amino|default|"
	"lowercase_gaps|amino|default|"
	"all_gap_column|amino|default|"
	"made1_8|dna|default|"
	"made1_8_u|dna|default|"
	"made1_8_rna|rna|default|"
	"globins4_stop|amino|default|"
	"made1_8_degenerate|dna|default|"
	"globins4|amino|symbol_fraction|--symfrac 0.8"
	"globins4|amino|prior_none|--pnone"
	"globins4|amino|prior_laplace|--plaplace"
	"globins4|amino|gap_open|--popen 0.1"
	"globins4|amino|gap_extend|--pextend 0.5"
	"globins4|amino|gap_open_extend|--popen 0.1 --pextend 0.5"
	"globins4|amino|single_matrix|--singlemx"
	"globins4|amino|msv_length|--EmL 100"
	"globins4|amino|msv_count|--EmN 150"
	"globins4|amino|viterbi_length|--EvL 100"
	"globins4|amino|viterbi_count|--EvN 150"
	"globins4|amino|forward_length|--EfL 50"
	"globins4|amino|forward_count|--EfN 150"
	"globins4|amino|forward_tail_mass|--Eft 0.02"
	"globins4|amino|seed|--seed 7"
	"fragments|amino|weighting_blosum|--wblosum"
	"fn3|amino|weighting_blosum_identity|--wblosum --wid 0.5"
	"fn3|amino|weighting_none|--wnone"
	"MADE1|dna|effective_cluster|--eclust"
	"MADE1|dna|effective_cluster_identity|--eclust --eid 0.9"
	"fn3|amino|effective_none|--enone"
	"fn3|amino|effective_set|--eset 2.5"
	"fn3|amino|relative_entropy|--ere 0.7"
	"fn3|amino|entropy_sigma|--esigma 30"
	"MADE1|dna|max_insert_length|--maxinsertlen 5"
	"MADE1|dna|window_beta|--w_beta 1e-5"
	"MADE1|dna|window_beta_zero|--w_beta 0"
	"MADE1|dna|window_length|--w_length 500"
)

HEADER=""
: > "$TMP/rows.tsv"
for r in "${RUNS[@]}"; do
	IFS='|' read -r file alphabet run options <<< "$r"
	args="--informat afa --$alphabet -n $file $options"
	# shellcheck disable=SC2086 # the options are words
	"$ORACLE" $args "$TMP/model.hmm" "$D/$file.afa" > "$TMP/run.tsv"
	if [ -z "$HEADER" ]; then HEADER=$(head -1 "$TMP/run.tsv"); fi
	[ "$(tail -n +2 "$TMP/run.tsv" | wc -l)" -eq 1 ] # one model per file
	tail -n +2 "$TMP/run.tsv" | awk -v f="$file" -v r="$run" -v o="$args" \
		'BEGIN { OFS = "\t" } { print f, r, o, $0 }' >> "$TMP/rows.tsv"
done

{ printf 'file\trun\toptions\t%s\n' "$HEADER"; cat "$TMP/rows.tsv"; } | gzip -n -9 > "$D/hmmbuild_oracle.tsv.gz"

# The built rows, searched: hmmbuild's own models, searched by hmmsearch and nhmmer (build_hmm.test).
table() { # <table file> <pair> <output>
	{ printf 'pair\tline\n'; grep -v '^#' "$1" | awk -v p="$2" 'BEGIN { OFS = "\t" } { print p, $0 }'; } | gzip -n -9 > "$3"
}
"$HMMBUILD" --informat afa --amino -n globins4 "$TMP/globins4.hmm" "$D/globins4.afa" > /dev/null
"$HMMSEARCH" --noali -o /dev/null --tblout "$TMP/tbl" --domtblout "$TMP/domtbl" "$TMP/globins4.hmm" "$D/globins45.fa"
table "$TMP/domtbl" globins4-globins45 "$D/hmmbuild_hmmsearch_domtblout.tsv.gz"
table "$TMP/tbl" globins4-globins45 "$D/hmmbuild_hmmsearch_tblout.tsv.gz"
"$HMMBUILD" --informat afa --dna -n MADE1 "$TMP/MADE1.hmm" "$D/MADE1.afa" > /dev/null
"$NHMMER" --cpu 0 --noali -o /dev/null --tblout "$TMP/tbl" "$TMP/MADE1.hmm" "$D/MADE1_seeds.fa"
table "$TMP/tbl" MADE1-MADE1_seeds "$D/hmmbuild_nhmmer_tblout.tsv.gz"
