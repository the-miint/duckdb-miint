### RNA base counts

<!-- manual:url /utilities/#rna-base-counts -->
<!-- manual:description -->
Count each symbol of an RNA sequence: A, C, G, U, each IUPAC ambiguity code, and gaps.

<!-- manual:example -->
```sql
SELECT (sequence_rna_composition('ACGUUN')).U;
-- 2
```

As [`sequence_dna_composition`](#dna-base-counts), with `U` in place of `T`: `STRUCT(A, C, G, U, R, Y, S, W, K, M, B, D, H, V, N, gap)`.
