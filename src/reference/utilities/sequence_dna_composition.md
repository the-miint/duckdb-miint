### DNA base counts

<!-- manual:summary -->
Count each symbol of a DNA sequence: A, C, G, T, each IUPAC ambiguity code, and gaps.

<!-- manual:example -->
```sql
SELECT sequence_dna_composition('ACGTNN-');
-- {'A': 1, 'C': 1, 'G': 1, 'T': 1, 'R': 0, 'Y': 0, 'S': 0, 'W': 0, 'K': 0, 'M': 0, 'B': 0, 'D': 0, 'H': 0, 'V': 0, 'N': 2, 'gap': 1}
```

**Parameters:**

- `sequence` (VARCHAR): A DNA sequence.

**Returns:** `STRUCT(A, C, G, T, R, Y, S, W, K, M, B, D, H, V, N, gap)`, each BIGINT. Lower case counts with upper case, and `gap` counts both `-` and `.`. An empty sequence counts zero of each; a NULL one returns NULL.

The counts of several sequences add up to the counts of the sequences joined, so a genome's composition is the sum of its contigs'. Its GC, as [`sequence_dna_gc`](#dna-gc-content) takes it by default:

<!-- manual:example -->
```sql
SELECT sum(c.G + c.C + c.S) / sum(c.A + c.C + c.G + c.T + c.S + c.W) AS gc
FROM (SELECT sequence_dna_composition(sequence1) AS c FROM read_fastx('genome.fa'));
```

Where a genome has none of A, C, G, T, S or W, this division is 0 / 0, which DuckDB gives as NaN; `sequence_dna_gc` gives 0 for such a sequence, and `nullif(sum(...), 0)` in the divisor gives NULL.
