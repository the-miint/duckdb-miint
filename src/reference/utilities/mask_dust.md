<!-- manual:requires vsearch -->
## Low-complexity masking

`mask_dust(sequence, [hardmask=false])`

<!-- manual:summary -->
Mask low-complexity regions of a DNA sequence, such as homopolymers and dinucleotide repeats, with DUST.

Masking is powered by the [vsearch](https://github.com/torognes/vsearch) library (Rognes et al. 2016, PeerJ 4:e2584).

<!-- manual:example -->
```sql
-- Soft-mask (lowercase low-complexity regions)
SELECT mask_dust('AAAAAAAAAAAACCCCCCCC');
```

**Parameters:**

| Parameter | Type and default | Description |
| --- | --- | --- |
| `sequence` | VARCHAR | DNA sequence to mask. |
| `hardmask` | BOOLEAN, default false | If false, soft-mask by lowercasing. If true, replace low-complexity regions with `N`. |

**Returns:** VARCHAR — the masked sequence.

**Behavior:**

- High-complexity sequences are returned unchanged
- NULL input returns NULL
- Empty string returns empty string

**Examples:**
<!-- manual:example -->
```sql
-- Hard-mask (replace with N)
SELECT mask_dust('AAAAAAAAAAAACCCCCCCC', true);

-- Mask sequences in a table
SELECT read_id, mask_dust(sequence1) AS masked_seq
FROM read_fastx('sequences.fasta');
```
