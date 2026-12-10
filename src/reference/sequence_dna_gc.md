### DNA GC content

<!-- manual:url /utilities/#dna-gc-content -->
<!-- manual:description -->
The fraction of a DNA sequence's A, C, G and T that are G or C.

<!-- manual:example -->
```sql
SELECT sequence_dna_gc('ACGTSSNN');
-- 0.5
```

**Parameters:**

- `sequence` (VARCHAR): A DNA sequence.

**Returns:** `DOUBLE`: (G + C) / (A + C + G + T), counting either case. Ambiguity codes count in neither, so `S` (G or C) does not raise it and `N` does not lower it. NULL when the sequence has no A, C, G or T, and for a NULL sequence.

It is [`sequence_dna_composition`](#dna-base-counts)'s `(G + C) / (A + C + G + T)`. For the GC of several sequences together, sum the counts rather than averaging this fraction, which would weight a short sequence as much as a long one.
