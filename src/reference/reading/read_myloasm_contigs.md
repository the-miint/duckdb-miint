#### `read_myloasm_contigs(dir)`

<!-- manual:summary -->
Every contig in a myloasm output directory's GFA, with its FASTA header's values.

myloasm writes the GFA before its last filter, so a contig dropped after that is in the GFA and in no FASTA: `filtered`.

<!-- manual:parameters -->
##### `read_myloasm_contigs` parameters

- `dir` (VARCHAR): The myloasm output directory, its `-o`. It cannot be NULL or contain `*`, `?` or `[`.

<!-- manual:columns -->
##### `read_myloasm_contigs` output columns

- `contig_id` (VARCHAR), `contig_num` (BIGINT): The contig's name, e.g. `u491ctg`, and its number, `491`
- `dereplication_status` (VARCHAR): `primary`, `alternate`, `duplicated` (which FASTA the contig is in) or `filtered` (none)
- `fasta_id` (VARCHAR, nullable): The contig's FASTA record name, which is `read_fastx`'s `read_id`
- `polished_length` (BIGINT, nullable): Length of the polished FASTA sequence
- `unpolished_length` (BIGINT): The GFA's `LN`, the length every coordinate in these tables refers to
- `circularity` (VARCHAR, nullable): `yes`, `possibly` or `no`
- `depth_identity_99`, `depth_identity_99_75`, `depth_identity_100` (DOUBLE): The contig's depth at three SNPmer-identity tiers: the median, over its reads, of each read's minimum depth counting only reads at ≥ 99%, ≥ 99.75% and 100% identity to it. These are the GFA's `DP`, `DP2` and `DP3` and the header's `depth-<d1>-<d2>-<d3>`.
- `median_depth_identity_100` (DOUBLE): The median of the reads' median depths at the 100% tier: the GFA's `MEDIAN_DP1`, although the GFA's read placements use `DP1` for the 99% tier
- `kmer_multiplicity` (DOUBLE, nullable) and `kmer_multiplicity_flag` (VARCHAR, nullable): The header's `mult=` and `duplicated-<no|possibly|yes>`: how repetitive the contig's own k-mers are (below 1.10 is `no`, below 1.50 `possibly`). **This is not the dereplication status**: a contig in `duplicated_contigs.fa` can say `duplicated-no`. myloasm computes the multiplicity from a 1-in-15 sample of the contig's canonical 21-mers, whatever the run's `-k` and `-c`. A contig of 1 kb or more with fewer than two distinct k-mers in that sample, such as a short tandem repeat, has no defined multiplicity: myloasm writes `mult=NaN` with `duplicated-yes`, read as a NULL `kmer_multiplicity` and a `yes` flag.
- `secondary_to_contig_id` (VARCHAR, nullable), `secondary_to_contig_num` (BIGINT, nullable): For an alternate or duplicated contig, the contig myloasm compared it to and kept in its place. That contig can itself be an alternate.
- `secondary_aligned_percent`, `secondary_ani_percent` (DOUBLE, nullable): The aligned fraction and ANI of that comparison, in percent

<!-- manual:examples -->
##### `read_myloasm_contigs` example

<!-- manual:example -->
```sql
-- Primary contigs with their sequences
SELECT c.contig_id, c.depth_identity_100, f.sequence1
FROM read_myloasm_contigs('myloasm_out') c
JOIN read_fastx('myloasm_out/assembly_primary.fa') f ON f.read_id = c.fasta_id;
```
