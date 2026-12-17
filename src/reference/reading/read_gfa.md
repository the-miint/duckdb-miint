### GFA

<!-- manual:summary -->
Read GFA 1 assembly graphs (GFA 1.0–1.2), the format most assemblers use for their contig graphs.

`read_gfa` returns every record as it is written; `read_gfa_segments` and `read_gfa_links` give typed views of the two record types every graph has.

**Basic example:**

<!-- manual:example -->
```sql
SELECT * FROM 'assembly_graph.gfa';
```

#### `read_gfa(filename)`

<!-- manual:parameters -->
##### `read_gfa` parameters

- `filename` (VARCHAR or VARCHAR[]): Path to GFA file(s), or a glob pattern (e.g., `'graphs/*.gfa'`)
    - **Glob patterns**: When a single VARCHAR contains glob characters (`*`, `?`, `[`), files are expanded and sorted alphabetically
    - **Arrays**: VARCHAR[] elements are treated as literal paths (no glob expansion)
- `include_filepath` (BOOLEAN, optional, default false): Add a `filepath` column to the output

<!-- manual:columns -->
##### `read_gfa` output columns

- `line_number` (BIGINT): 1-based line of the record in its file. Comment lines are counted, so this matches what an editor shows; it is also the record order, which matters for records such as myloasm's read placements
- `record_type` (VARCHAR): The first field: `H`, `S`, `L`, `C`, `P`, `W`, `J`, or any other printable text as written
- `fields` (VARCHAR[]): The record type's mandatory positional fields, verbatim (table below). For a record type GFA 1 does not define, every field after the type
- `tags` (MAP(VARCHAR, VARCHAR), nullable): Optional `TAG:TYPE:VALUE` fields as `tag → value`. Empty for a known record with no tags; NULL for an unknown record type, whose fields are never split into positional fields and tags
- `filepath` (VARCHAR, optional): File path when `include_filepath=true`

| Record type | Positional fields |
|---|---|
| `H` header | none |
| `S` segment | name, sequence (`*` when not stored) |
| `L` link | from, from orientation, to, to orientation, overlap (CIGAR or `*`) |
| `C` containment | container, container orientation, contained, contained orientation, position, overlap |
| `P` path | path name, segment names, overlaps |
| `W` walk | sample, haplotype index, sequence name, start, end, walk |
| `J` jump | from, from orientation, to, to orientation, distance (or `*`) |

<!-- manual:notes -->
##### How `read_gfa` reads a file

- Lines starting with `#` are comments and produce no row.
- `fields` are the file's own text. No coordinate conversion is applied: a `W` walk's start and end, and a `C` containment's position, stay 0-based as GFA writes them. See [Coordinate conventions](#coordinate-conventions).
- Tags must be typed (`TAG:TYPE:VALUE`); the type letter is validated and dropped. `read_gfa` keeps every record type, and each type has its own tags, so they stay in one text map: cast values when you need numbers, `tags['LN']::BIGINT`. `read_gfa_segments` and `read_gfa_links` type the specification's tags as columns. A float (`f`) may also be `nan`, `inf` or `infinity`, in any case and with an optional sign, as htslib reads one. A tag name may be any identifier (letters, digits and `_`, not starting with a digit), not only the specification's two characters: assemblers write longer ones, such as myloasm's `MEDIAN_DP1:f:33.0`.
- A header that declares a version other than GFA 1 (`VN:Z:1` or `VN:Z:1.x`) is rejected rather than read as GFA 1. GFA 2 (`VN:Z:2.0`) redefines the record types.
- gzip-compressed files (`.gz`) are decompressed transparently, including multi-member (bgzip) files. Remote paths are read through DuckDB's file system.
- Reads files in parallel, one thread per file, up to DuckDB's `threads` setting. Rows come out in groups of up to 2,048 records, closed early once a group's record lines reach 16 MiB (comments do not count), so segments that carry long sequences are not held thousands at a time. Under the default `preserve_insertion_order`, the output order, file by file and each file's records in `line_number` order, and the memory it costs to keep that order while reading several files, are as for `read_fastx` ([Memory and parallel reads](#memory-and-parallel-reads)), with this fixed cap in place of `max_batch_bytes`. `read_gfa_segments` and `read_gfa_links` read the same way.
- An empty file returns no rows. stdin is not supported.

**Malformed records fail the scan.** The error names the file, the line and the defect: a blank line, an empty record type, a record type that is not printable text (as when a gzipped file is named without `.gz`), a known record type with fewer positional fields than it needs, an `L`, `C` or `J` orientation other than `+` or `-`, a malformed or untyped tag, or a tag that appears twice on one line.

<!-- manual:examples -->
##### `read_gfa` examples

<!-- manual:example -->
```sql
-- Which record types a graph contains
SELECT record_type, count(*) AS n FROM read_gfa('assembly_graph.gfa') GROUP BY ALL;

-- Paths as lists of oriented segments
SELECT fields[1] AS path_name, string_split(fields[2], ',') AS steps
FROM read_gfa('assembly_graph.gfa')
WHERE record_type = 'P';
```
