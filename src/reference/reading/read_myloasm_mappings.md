#### `read_myloasm_mappings(dir)`

<!-- manual:summary -->
myloasm's final mapping of each mapped read, contained ones included, to the unpolished contigs.

It is the input to polishing.

Intervals are 1-based half-open ([myloasm](#myloasm)): `position` and `stop_position` on the unpolished contig, `query_start` and `query_stop` on the original read as sequenced.

<!-- manual:parameters -->
##### `read_myloasm_mappings` parameters

- `dir` (VARCHAR): The myloasm output directory, its `-o`. It cannot be NULL or contain `*`, `?` or `[`.

<!-- manual:columns -->
##### `read_myloasm_mappings` output columns

- `read_id` (VARCHAR), `split_suffix` (VARCHAR, nullable), `piece_offset` (BIGINT), `piece_length` (BIGINT): The read, and the piece of it that was mapped
- `query_start`, `query_stop` (BIGINT): The aligned block on the original read
- `strand` (VARCHAR): `+` or `-`
- `contig_id` (VARCHAR), `contig_num`, `position`, `stop_position` (BIGINT): The aligned block on the unpolished contig
- `query_anchor_span`, `contig_anchor_span` (BIGINT): PAF columns 10 and 11, which myloasm fills with the distance from the first anchor's start to the last anchor's end, not residue matches and block length
- `shared_minimizers`, `shared_snpmers`, `differing_snpmers` (BIGINT): The strain-level evidence: minimizers the read shares with the contig, and SNPmers it shares and contradicts

myloasm's own SNPmer identity estimate for a mapping is `1 / (1 + differing_snpmers / shared_minimizers / c)`, with `c` from `read_myloasm_run`'s `compression`.

<!-- manual:examples -->
##### `read_myloasm_mappings` examples

<!-- manual:example -->
```sql
-- Reads a group of contigs was assembled from, gated on strain-level agreement
SELECT DISTINCT read_id
FROM read_myloasm_mappings('myloasm_out')
WHERE contig_id IN ('u491ctg', 'u826ctg') AND differing_snpmers = 0;

-- myloasm's own SNPmer identity estimate for every mapping
SELECT read_id, contig_id,
       1 / (1 + differing_snpmers / shared_minimizers
                / (SELECT compression FROM read_myloasm_run('myloasm_out') ORDER BY started_at DESC LIMIT 1))
           AS snpmer_identity
FROM read_myloasm_mappings('myloasm_out');

-- Reads that map to no contig, e.g. to recruit against another sample's contigs
SELECT r.read_id
FROM read_fastx('reads.fastq.gz') r
ANTI JOIN read_myloasm_mappings('myloasm_out') m ON m.read_id = r.read_id;

-- The bases of each read that align, cut from the read itself
SELECT m.read_id, m.contig_id, substr(r.sequence1, m.query_start, m.query_stop - m.query_start) AS aligned
FROM read_myloasm_mappings('myloasm_out') m
JOIN read_fastx('reads.fastq.gz') r USING (read_id);
```
