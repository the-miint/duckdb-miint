#### `read_gfa_segments(filename)`

<!-- manual:summary -->
Read the `S` (segment) records of a GFA file, with the specification's tags as typed columns.

<!-- manual:parameters -->
##### `read_gfa_segments` parameters

- `path` (VARCHAR or VARCHAR[]): The paths `read_gfa` accepts: a path, a glob, or a list. For a `filepath` column, query `read_gfa` directly.

<!-- manual:columns -->
##### `read_gfa_segments` output columns

- `segment_id` (VARCHAR): Segment name
- `sequence` (VARCHAR, nullable): Segment sequence; NULL when the file stores `*`
- `tag_ln`, `tag_rc`, `tag_fc`, `tag_kc` (BIGINT, nullable): The specification's `LN` (segment length), `RC` (read count), `FC` (fragment count) and `KC` (k-mer count) tags
- `tag_sh` (VARCHAR, nullable): `SH`, the sequence's SHA-256 checksum, in hex
- `tag_ur` (VARCHAR, nullable): `UR`, a URI or path for the sequence
- `tags` (MAP(VARCHAR, VARCHAR)): The segment's other tags, e.g. an assembler's depth tags

A tag column is NULL when the segment does not carry the tag. An integer tag column (`tag_ln`, `tag_rc`, `tag_fc`, `tag_kc`) read with a value that is not a 64-bit integer (a file may give `LN` a type other than `i`) is an error naming the record.

<!-- manual:notes -->
##### How `read_gfa_segments` reads a file

`read_gfa_segments` reads through `read_gfa`, so a malformed record of any type fails it, as it fails `read_gfa`.

<!-- manual:examples -->
##### `read_gfa_segments` example

<!-- manual:example -->
```sql
-- Segment lengths, from the sequence when it is stored and from the LN tag otherwise
SELECT segment_id, coalesce(length(sequence), tag_ln) AS length
FROM read_gfa_segments('assembly_graph.gfa');
```
