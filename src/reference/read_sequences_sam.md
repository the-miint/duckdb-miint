#### `read_sequences_sam(filename)`

<!-- manual:description -->
Read SAM, BAM, and uBAM sequences in the same column layout as `read_fastx`.

<!-- manual:example -->
```sql
SELECT read_id, sequence1, qual1 FROM read_sequences_sam('reads.bam');
```

<!-- manual:example -->
```sql
SELECT * FROM read_sequences_sam('samples/*.bam', include_filepath = true);
```

Combine these rows with FASTQ reads using `UNION ALL`, or write them with `COPY ... (FORMAT FASTQ)`. The reader also accepts files written by [`COPY ... (FORMAT UBAM)`](writing.md#ubam).

| Parameter | Type | Default | Purpose |
| --- | --- | --- | --- |
| `filename` | `VARCHAR` or `VARCHAR[]` | Required | Path, glob, list of literal paths, or `-` / `/dev/stdin` as the only input. |
| `include_filepath` | `BOOLEAN` | `false` | Include the source path. |
| `max_batch_bytes` | `VARCHAR` | `'64MiB'` | Set the soft byte limit for each group of rows. See [Memory and parallel reads](#memory-and-parallel-reads). |

| Column | Type | Meaning |
| --- | --- | --- |
| `sequence_index` | `BIGINT` | 1-based record index within each file. |
| `read_id` | `VARCHAR` | Query name (QNAME). |
| `comment`, `sequence2` | `VARCHAR` | Always `NULL`. |
| `sequence1` | `VARCHAR` | Sequence as stored in the alignment record. |
| `qual1` | `UTINYINT[]` | Phred scores, or `NULL` if absent. |
| `qual2` | `UTINYINT[]` | Always `NULL`. |
| `filepath` | `VARCHAR` | Source path, returned with `include_filepath = true`. |

Each alignment record produces one row. Mates remain separate records even when they share a query name. Primary and unmapped records must carry SEQ. A secondary or supplementary record with SEQ of `*` has an empty `sequence1` and `NULL` for `qual1`. Reverse-strand records return the reverse-complemented sequence and reversed qualities as stored. Hard-clipped bases are absent. Use `read_alignments` for flags, coordinates, or alignment tags.

Rows come out in groups of up to 2,048 records. `max_batch_bytes` can close a group early, with the same grouping, output order, and memory tradeoffs as [`read_fastx`](#memory-and-parallel-reads). A record counts the bytes in its read ID and sequence plus one byte per quality score when present. See [Writing](writing.md) for which `COPY` formats preserve that order.

The reader uses one DuckDB thread per file, up to `threads`, and reads stdin on one thread. For a single file other than stdin, it also uses an htslib pool with `threads` minus one workers, capped at four, when `threads` is at least three.

<!-- manual:url /reading/#read_sequences_samfilename -->
