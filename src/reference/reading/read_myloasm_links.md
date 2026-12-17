#### `read_myloasm_links(dir)`

<!-- manual:summary -->
The myloasm contig graph's edges, from the GFA's `L` lines.

<!-- manual:parameters -->
##### `read_myloasm_links` parameters

- `dir` (VARCHAR): The myloasm output directory, its `-o`. It cannot be NULL or contain `*`, `?` or `[`.

<!-- manual:columns -->
##### `read_myloasm_links` output columns

- `from_contig_id` (VARCHAR), `from_contig_num` (BIGINT), `from_orientation` (VARCHAR), `to_contig_id` (VARCHAR), `to_contig_num` (BIGINT), `to_orientation` (VARCHAR): The edge
- `overlap_length` (BIGINT): Overlap between the two contig ends, in bases
- `shared_snpmers`, `differing_snpmers`, `shared_minimizers` (BIGINT): The overlap's evidence
- `snpmer_identity_percent` (DOUBLE, nullable): myloasm's identity estimate for the overlap; NULL when the ends share no minimizers
- `from_read_id`, `from_split_suffix`, `to_read_id`, `to_split_suffix` (VARCHAR): The reads at the two ends that meet. Leaving a contig on `+` leaves from its last read and on `-` from its first; entering on `+` enters at its first read and on `-` at its last.

myloasm 0.6.0 writes `L` lines without these tags, so for its links every column after the edge is NULL. The overlap length is unknown there, not 0: the GFA's overlap field is a `0M` placeholder in every version.

<!-- manual:notes -->
##### Links `read_myloasm_links` refuses

A link that has some of the tags but not all of them is an error, as is a tagless link whose overlap is not `0M` and a file with both tagged and tagless links.

<!-- manual:examples -->
##### `read_myloasm_links` example

<!-- manual:example -->
```sql
-- A contig's neighbours in the assembly graph
SELECT DISTINCT CASE WHEN from_contig_id = 'u491ctg' THEN to_contig_id ELSE from_contig_id END AS neighbour
FROM read_myloasm_links('myloasm_out')
WHERE 'u491ctg' IN (from_contig_id, to_contig_id);
```
