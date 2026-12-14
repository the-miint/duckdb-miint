### DNA GC content

<!-- manual:summary -->
The fraction of a DNA sequence that is G or C, with ambiguity codes treated as Biopython's gc_fraction treats them.

<!-- manual:example -->
```sql
SELECT sequence_dna_gc('ACTGN'), sequence_dna_gc('ACTGN', 'ignore');
-- 0.5    0.4
```

**Parameters:**

- `sequence` (VARCHAR): A DNA sequence.
- `ambiguous` (VARCHAR, optional, default `'remove'`): how ambiguity codes count, as the `ambiguous` argument of Biopython's [`gc_fraction`](https://biopython.org/docs/latest/api/Bio.SeqUtils.html#Bio.SeqUtils.gc_fraction) takes it:
    - `'remove'`: G, C and S (G or C) are GC, over A, C, G, T, S and W (A or T). Every other code, and gaps, count in neither.
    - `'ignore'`: G, C and S are GC, over the whole sequence, other codes and gaps included.
    - `'weighted'`: as `'ignore'`, and each other code adds the share of its bases that are G or C: 0.5 for R, Y, K, M and N, 2/3 for B and V, 1/3 for D and H.

**Returns:** `DOUBLE`, counting either case. 0 when there is nothing to count (no A, C, G, T, S or W under `'remove'`, an empty sequence under the others), as Biopython returns. NULL for a NULL sequence or mode. Any other mode is an error.

The default is [`sequence_dna_composition`](#dna-base-counts)'s `(G + C + S) / (A + C + G + T + S + W)`. For the GC of several sequences together, sum the counts rather than averaging this fraction, which would weight a short sequence as much as a long one.
