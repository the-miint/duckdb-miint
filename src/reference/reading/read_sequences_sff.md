### SFF

<!-- manual:summary -->
Read SFF (Standard Flowgram Format) files from 454/Roche sequencing platforms.

**Basic example:**

<!-- manual:example -->
```sql
SELECT * FROM 'reads.sff';
```

<!-- manual:parameters -->
#### SFF parameters

- `filename` (VARCHAR or VARCHAR[]): Path to SFF file(s) or glob pattern (e.g., `'data/*.sff'`)
    - **Glob patterns**: When a single VARCHAR contains glob characters (`*`, `?`, `[`), files are expanded and sorted alphabetically
    - **Arrays**: VARCHAR[] elements are treated as literal paths (no glob expansion)
    - **Stdin not supported**: SFF is a binary format that requires seeking, so `-` and `/dev/stdin` are not allowed
- `include_filepath` (BOOLEAN, optional, default false): Add filepath column to output
- `trim` (BOOLEAN, optional, default true): Apply quality and adapter clip positions from the SFF header to trim sequences and quality scores

<!-- manual:columns -->
#### SFF output columns

| Column | Type | Description |
| --- | --- | --- |
| `sequence_index` | BIGINT | 1-based sequential index per file (resets to 1 for each file) |
| `read_id` | VARCHAR | Read name from the SFF read header |
| `comment` | VARCHAR, nullable | Always NULL (SFF format has no comment field) |
| `sequence1` | VARCHAR | DNA sequence (trimmed by default) |
| `sequence2` | VARCHAR, nullable | Always NULL (SFF is single-end only) |
| `qual1` | UINT8[], nullable | Quality scores as array of integers (trimmed by default) |
| `qual2` | UINT8[], nullable | Always NULL (SFF is single-end only) |
| `filepath` | VARCHAR, optional | File path when include_filepath=true |

<!-- manual:notes -->
#### How SFF files are read

- Schema matches `read_fastx` for `UNION ALL` compatibility
- When `trim=true` (default), quality and adapter clip positions from the SFF header are applied. Overlapping clips produce an empty sequence
- When `trim=false`, the full untrimmed sequence and quality scores are returned
- SFF index blocks (if present) are automatically skipped
- Supports parallel processing (up to 8 threads, one per file)

<!-- manual:examples -->
#### Query SFF reads

<!-- manual:example -->
```sql
-- Read a single SFF file
SELECT * FROM read_sequences_sff('reads.sff');

-- Read without trimming
SELECT * FROM read_sequences_sff('reads.sff', trim=false);

-- Read multiple SFF files with glob
SELECT * FROM read_sequences_sff('data/*.sff', include_filepath=true);

-- Read multiple SFF files via array
SELECT * FROM read_sequences_sff(['batch1.sff', 'batch2.sff']);

-- Combine SFF and FASTQ data (schemas match)
SELECT sequence_index, read_id, comment, sequence1, sequence2, qual1, qual2
FROM read_sequences_sff('legacy_454.sff')
UNION ALL
SELECT * FROM read_fastx('modern_illumina.fastq');

-- Filter by average quality
SELECT read_id, list_avg(qual1)::INTEGER as avg_qual
FROM read_sequences_sff('reads.sff')
WHERE list_avg(qual1) >= 30;
```

<!-- manual:notes -->
#### SFF notes

- The `comment`, `sequence2`, and `qual2` columns are always NULL for SFF files
- The `sequence_index` resets to 1 for each file. Use `include_filepath=true` to distinguish sequences from different files
- Stdin is not supported because SFF is a binary format that requires file seeking
