### DNA k-mer counts

<!-- manual:url /utilities/#dna-k-mer-counts -->
<!-- manual:description -->
Count the di-, tri- or tetranucleotides of a DNA sequence, over overlapping windows on the strand given.

<!-- manual:example -->
```sql
SELECT sequence_dna_kmer_counts('ACGTT', 2);
-- {AC=1, CG=1, GT=1, TT=1}
```

**Parameters:**

- `sequence` (VARCHAR): A DNA sequence.
- `k` (INTEGER): The k-mer length: 2, 3 or 4.

**Returns:** `MAP(VARCHAR, BIGINT)`: each k-mer that occurs, in upper case and in lexicographic order, with its count. A sequence of length L with only A, C, G and T has L - k + 1 windows. A window holding an ambiguity code or a gap names no single k-mer and is skipped. A sequence shorter than k gives an empty map, and a NULL sequence or `k` gives NULL.

A k-mer and its reverse complement are counted apart. Counts rather than frequencies add up across sequences; a frequency is a count over `list_sum(map_values(...))`.
