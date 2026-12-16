### RNA GC content

<!-- manual:summary -->
The fraction of an RNA sequence that is G or C, with ambiguity codes treated as Biopython's gc_fraction treats them.

<!-- manual:example -->
```sql
SELECT sequence_rna_gc('GCAU');
-- 0.5
```

As [`sequence_dna_gc`](#dna-gc-content), with `U` in place of `T`, and the same `ambiguous` modes.
