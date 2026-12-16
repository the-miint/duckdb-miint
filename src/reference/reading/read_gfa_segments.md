#### `read_gfa_segments(filename)`

<!-- manual:summary -->
Read the `S` (segment) records of a GFA file, with the specification's tags as typed columns.

- `segment_id` (VARCHAR): Segment name
- `sequence` (VARCHAR, nullable): Segment sequence; NULL when the file stores `*`
- `tag_ln`, `tag_rc`, `tag_fc`, `tag_kc` (BIGINT, nullable): The specification's `LN` (segment length), `RC` (read count), `FC` (fragment count) and `KC` (k-mer count) tags
- `tag_sh` (VARCHAR, nullable): `SH`, the sequence's SHA-256 checksum, in hex
- `tag_ur` (VARCHAR, nullable): `UR`, a URI or path for the sequence
- `tags` (MAP(VARCHAR, VARCHAR)): The segment's other tags, e.g. an assembler's depth tags

**Example:**
<!-- manual:example -->
```sql
-- Segment lengths, from the sequence when it is stored and from the LN tag otherwise
SELECT segment_id, coalesce(length(sequence), tag_ln) AS length
FROM read_gfa_segments('assembly_graph.gfa');
```
