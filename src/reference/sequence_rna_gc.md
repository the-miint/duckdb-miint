### RNA GC content

<!-- manual:url /utilities/#rna-gc-content -->
<!-- manual:description -->
The fraction of an RNA sequence's A, C, G and U that are G or C.

<!-- manual:example -->
```sql
SELECT sequence_rna_gc('GCAU');
-- 0.5
```

As [`sequence_dna_gc`](#dna-gc-content), with `U` in place of `T`.
