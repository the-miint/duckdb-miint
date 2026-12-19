<!-- manual:names read_jplace read_jplace_newick -->
### jplace

<!-- manual:summary -->
Read jplace phylogenetic placement files: the placements with `read_jplace`, the reference tree with `read_jplace_newick`.

The jplace format stores query sequence placements onto a reference phylogenetic tree, as defined in [Matsen et al. 2012](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0031009).

**Basic example:**

<!-- manual:example -->
```sql
SELECT * FROM 'placements.jplace';

-- To read the reference tree, call the reader explicitly.
SELECT * FROM read_jplace_newick('placements.jplace');
```

<!-- manual:parameters -->
#### jplace parameters

- `path` (VARCHAR): Path to jplace file(s), supports glob patterns (e.g., `'data/*.jplace'`). gzip (`.gz`) and zstd (`.zst`) files are read as `read_json` reads them; zstd is read through DuckDB's parquet extension, so parquet must be loaded or loadable.
- `read_jplace_newick` also takes a list of literal paths (VARCHAR[], no glob expansion), and `include_filepath` (BOOLEAN, optional, default false) to add a `filepath` column.

<!-- manual:columns -->
#### jplace output columns

For `read_jplace`, the output schema is:

- `fragment` (VARCHAR): Fragment/sequence name (from `nm` or `n` field)
- `edge_num` (INTEGER): Edge number in the reference tree where placement occurs
- `likelihood` (DOUBLE): Log likelihood of the placement
- `like_weight_ratio` (DOUBLE): Likelihood weight ratio (proportion of total likelihood)
- `distal_length` (DOUBLE): Distance from distal end of edge to placement point
- `pendant_length` (DOUBLE): Pendant branch length (branch to the placed sequence)
- `filepath` (VARCHAR): Source file path

For `read_jplace_newick`, the output schema is consistent with `read_newick`:

- `node_index` (BIGINT): 0-based index of node in tree, in the same postorder numbering as `read_newick` (see [Newick](#newick), "Node numbering")
- `name` (VARCHAR): Node label (empty string for unlabeled internal nodes)
- `branch_length` (DOUBLE, nullable): Branch length
- `edge_id` (BIGINT, nullable): Edge identifier from `{n}` syntax, or `[n]`, read as `read_newick` reads it ([Newick](#newick), "Edge numbers written `[N]`")
- `parent_index` (BIGINT, nullable): Parent node's node_index (NULL for root)
- `is_tip` (BOOLEAN): Whether node is a tip/leaf
- `filepath` (VARCHAR, optional): File path when include_filepath=true

<!-- manual:notes -->
#### How jplace files are read

`read_jplace` specific items:

- Returns only the best placement (first in `p` array) for each fragment
- Supports both `nm` (named multiplicities) and `n` (names) formats

`read_jplace_newick` specific items:

- Reads the `"tree"` field from each jplace JSON file and parses it as Newick. The tree string's JSON escapes are decoded, `\uXXXX` included, so a name a writer escaped (Python's `json.dump` escapes every non-ASCII character) reads as written; an invalid escape, an unpaired surrogate, a `\u0000` escape, an unescaped control character or an unterminated string is an error
- The field is found by searching the file's text for the first `"tree"` key, not by parsing the JSON document: a `"tree"` key earlier in the file, such as one inside `metadata`, is taken in its place when its value is a string and makes the read fail when it is not, and a placement named `tree` written before the key makes the read fail. The whole file is held in memory while the tree is read
- Schema is UNION ALL-compatible with `read_newick`

General items:

- Supports glob patterns for reading multiple files
- Requires the json extension (automatically loaded)

<!-- manual:examples -->
#### Query jplace placements and trees

<!-- manual:example -->
```sql
-- Read a single jplace file
SELECT * FROM read_jplace('placements.jplace');

-- Read multiple jplace files with glob pattern
SELECT * FROM read_jplace('results/*.jplace');

-- Filter placements by likelihood weight ratio
SELECT fragment, edge_num, like_weight_ratio
FROM read_jplace('placements.jplace')
WHERE like_weight_ratio > 0.5
ORDER BY like_weight_ratio DESC;

-- Count placements per edge
SELECT edge_num, COUNT(*) AS num_placements
FROM read_jplace('placements.jplace')
GROUP BY edge_num
ORDER BY num_placements DESC;

-- Aggregate placements from multiple files
SELECT filepath, COUNT(*) AS num_fragments
FROM read_jplace('batch_*.jplace')
GROUP BY filepath;

-- Find high-confidence placements
SELECT fragment, edge_num, likelihood, like_weight_ratio
FROM read_jplace('placements.jplace')
WHERE like_weight_ratio >= 0.9;

-- Join with edge metadata (if available)
CREATE TABLE edge_taxa AS
SELECT 0 AS edge_num, 'Bacteria' AS taxon
UNION ALL SELECT 1, 'Archaea'
UNION ALL SELECT 2, 'Eukarya';

SELECT p.fragment, e.taxon, p.like_weight_ratio
FROM read_jplace('placements.jplace') p
JOIN edge_taxa e ON p.edge_num = e.edge_num;

-- Extract the reference tree from a jplace file
SELECT * FROM read_jplace_newick('placements.jplace');

-- Get tip names from the reference tree
SELECT name FROM read_jplace_newick('placements.jplace')
WHERE is_tip = true;

-- Combine with placement data for a full workflow
CREATE TABLE ref_tree AS
SELECT * FROM read_jplace_newick('placements.jplace');

CREATE TABLE placements AS
SELECT fragment AS fragment_id, edge_num::BIGINT AS edge_id,
       like_weight_ratio, distal_length, pendant_length
FROM read_jplace('placements.jplace');

-- Now use tree_resolve_placement to insert placements into the tree
SELECT * FROM tree_resolve_placement('ref_tree', 'placements');

-- Compare trees across multiple jplace files
SELECT filepath, COUNT(*) AS num_nodes,
       COUNT(*) FILTER (WHERE is_tip) AS num_tips
FROM read_jplace_newick('results/*.jplace', include_filepath=true)
GROUP BY filepath;
```

<!-- manual:notes -->
#### jplace format notes and compatibility

**jplace Format Notes:**

- Standard format for phylogenetic placement tools (pplacer, EPA-ng, etc.)
- The `fields` array in the file defines column order: typically `[edge_num, likelihood, like_weight_ratio, distal_length, pendant_length]`
- Multiple placements per fragment are supported in the format, but this function returns only the best (first) placement
- The `nm` field contains `[[name, multiplicity], ...]` pairs; `n` field contains simple name arrays

**Compatibility:**

- Reads jplace files created by:
    - pplacer
    - EPA-ng
    - SEPP
    - Other tools following the jplace specification

**Implementation note:** `read_jplace` is implemented as a DuckDB macro using `read_json` with JSON path extraction.
