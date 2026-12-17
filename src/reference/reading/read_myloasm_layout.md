#### `read_myloasm_layout(dir)`

<!-- manual:summary -->
The read slices each unpolished myloasm contig is built from, in order: the contig is these slices laid end to end.

Only backbone reads are listed, a small fraction of the reads; `read_myloasm_mappings` has every mapped read.

<!-- manual:parameters -->
##### `read_myloasm_layout` parameters

- `dir` (VARCHAR): The myloasm output directory, its `-o`. It cannot be NULL or contain `*`, `?` or `[`.

<!-- manual:columns -->
##### `read_myloasm_layout` output columns

Intervals are 1-based half-open ([myloasm](#myloasm)): `position` and `stop_position` on the unpolished contig, `query_start` and `query_stop` on the original read as sequenced.

- `contig_id` (VARCHAR), `contig_num` (BIGINT), `layout_order` (BIGINT): The contig and the slice's 1-based place in it
- `position`, `stop_position` (BIGINT): The slice on the unpolished contig. Consecutive slices abut, and the last stops at `unpolished_length + 1`. A slice can be empty when its neighbours cover the read entirely.
- `read_id` (VARCHAR), `split_suffix` (VARCHAR, nullable), `piece_offset` (BIGINT), `piece_length` (BIGINT): The read, and the piece of it this is
- `query_start`, `query_stop` (BIGINT): The slice on the original read
- `strand` (VARCHAR): `-` when the read runs reverse-complemented along the contig
- `read_depth_identity_99`, `read_depth_identity_99_75`, `read_depth_identity_100` (DOUBLE): The read's minimum depth at each identity tier
- `next_overlap_length`, `next_shared_snpmers`, `next_differing_snpmers` (BIGINT, nullable): The overlap with the next read in the layout. NULL on a contig's last read, where myloasm writes 0.

<!-- manual:examples -->
##### `read_myloasm_layout` example

<!-- manual:example -->
```sql
-- The backbone of one contig, read by read, in order
SELECT layout_order, read_id, split_suffix, strand, position, stop_position
FROM read_myloasm_layout('myloasm_out')
WHERE contig_id = 'u491ctg'
ORDER BY layout_order;
```
