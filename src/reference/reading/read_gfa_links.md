#### `read_gfa_links(filename)`

<!-- manual:summary -->
Read the `L` (link) records of a GFA file, with the specification's tags as typed columns.

<!-- manual:parameters -->
##### `read_gfa_links` parameters

- `path` (VARCHAR or VARCHAR[]): The paths `read_gfa` accepts: a path, a glob, or a list. For a `filepath` column, query `read_gfa` directly.

<!-- manual:columns -->
##### `read_gfa_links` output columns

- `from_segment` (VARCHAR), `from_orientation` (VARCHAR): The link's source segment and its orientation, `+` or `-`
- `to_segment` (VARCHAR), `to_orientation` (VARCHAR): The link's target segment and its orientation
- `overlap` (VARCHAR, nullable): The overlap CIGAR; NULL when the file stores `*`
- `tag_mq`, `tag_nm`, `tag_rc`, `tag_fc`, `tag_kc` (BIGINT, nullable): The specification's `MQ` (mapping quality), `NM` (mismatches and gaps), `RC` (read count), `FC` (fragment count) and `KC` (k-mer count) tags
- `tag_id` (VARCHAR, nullable): `ID`, the link's identifier
- `tags` (MAP(VARCHAR, VARCHAR)): The link's other tags

A tag column is NULL when the link does not carry the tag. An integer tag column (`tag_mq`, `tag_nm`, `tag_rc`, `tag_fc`, `tag_kc`) read with a value that is not a 64-bit integer is an error naming the record.

<!-- manual:notes -->
##### How `read_gfa_links` reads a file

`read_gfa_links` reads through `read_gfa`, so a malformed record of any type fails it, as it fails `read_gfa`. The functions named `_miint_gfa_*` in `duckdb_functions()` are internal helpers.

<!-- manual:examples -->
##### `read_gfa_links` example

<!-- manual:example -->
```sql
-- Every segment linked to one segment, in either direction
SELECT DISTINCT CASE WHEN from_segment = 'contig_1' THEN to_segment ELSE from_segment END AS neighbour
FROM read_gfa_links('assembly_graph.gfa')
WHERE 'contig_1' IN (from_segment, to_segment);
```
