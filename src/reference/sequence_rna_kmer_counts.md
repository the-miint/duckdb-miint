### RNA k-mer counts

<!-- manual:url /utilities/#rna-k-mer-counts -->
<!-- manual:description -->
Count the di-, tri- or tetranucleotides of an RNA sequence, over overlapping windows on the strand given.

<!-- manual:example -->
```sql
SELECT sequence_rna_kmer_counts('ACGU', 2);
-- {AC=1, CG=1, GU=1}
```

As [`sequence_dna_kmer_counts`](#dna-k-mer-counts), with `U` in place of `T`.
