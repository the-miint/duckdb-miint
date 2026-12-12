<!-- manual:kind copy -->
<!-- manual:names newick -->
## Newick

<!-- manual:summary -->
Write query results to Newick phylogenetic tree format. Reconstructs a tree from tabular node data and serializes to standard Newick format.

**Required columns:**

| Column | Type | Description |
| --- | --- | --- |
| `node_index` | BIGINT | Unique identifier for each node |
| `parent_index` | BIGINT, nullable | Parent node's node_index (NULL for root) |

**Optional columns:**

| Column | Type | Description |
| --- | --- | --- |
| `name` | VARCHAR, BIGINT or UUID | Node name, an id such as a tip's feature id, written as its text |
| `label` | VARCHAR | Text label, written where the node has no `name` |
| `branch_length` | DOUBLE | Branch length |
| `edge_id` | BIGINT | Edge identifier for jplace format |

Each column takes only the types listed. A column of another type, such as the INTEGER and DECIMAL that untyped literals like `1` and `0.1` are, is refused when the COPY is planned; cast it in the query (`node_index::BIGINT`). `name` takes the types a `read_id` does. An untyped `NULL` column is cast to the column's type, so `NULL AS name` writes no names.

A node's Newick label is its `name`, or its `label` where the name is NULL or `''`, so a tree with BIGINT or UUID tip ids and text labels on its internal nodes (see "Tree tables" under [Newick](reading.md#newick)) is written whole. A `label` of `''` is no label. Newick holds one label per node, so a node with both a non-empty `name` and a non-empty `label` is an error naming its `node_index`. `read_newick` reads every label back into `name`.

**Parameters:**

- `EDGE_IDS` (BOOLEAN, default: auto): Include edge identifiers `{n}` in output
    - Default: true if `edge_id` column exists, false otherwise
    - Set to `false` to explicitly exclude edge IDs
- `COMPRESSION` (default: auto): Enable gzip compression, auto-detected from the `.gz` extension; values as for the other text formats, [above](#writing-files)
- `COMPRESSION_LEVEL` (0-9, default: 6): BGZF compression level for local `.gz` output, as for FASTQ and FASTA. Refused for uncompressed output and for remote targets, whose gzip writer takes no level.
- `PLACEMENTS` (VARCHAR): Name of a table containing phylogenetic placement data to insert
    - Inserts fragment sequences into the tree at their placement locations
    - Requires tree to have `edge_id` column with valid edge identifiers
    - Required table columns: `fragment_id` (VARCHAR, BIGINT or UUID, as a `read_id`; the placed tip is named with its text), `edge_id` (BIGINT, INTEGER, UBIGINT or UINTEGER), `like_weight_ratio`, `distal_length` and `pendant_length` (each DOUBLE or FLOAT). A column of another type is refused, when the COPY is planned and again when the placements are read
    - Duplicate fragment_ids are deduplicated as in [`tree_resolve_placement`](phylogeny.md#resolve-placements), which does not always keep the placement with the highest `like_weight_ratio`
    - Multiple placements on same edge are handled correctly

**Behavior:**

- Reconstructs tree structure from parent-child relationships
- Validates tree structure:
    - Exactly one root (node with NULL parent_index)
    - All parent references valid
    - No cycles
    - All nodes connected
- Serializes to standard Newick format with semicolon terminator
- Extra columns (e.g., `is_tip`, `filepath`) are ignored
- Writes one tree to one file: `PER_THREAD_OUTPUT`, `PARTITION_BY` and `ORDER_BY` (which DuckDB writes as a directory of files) are refused, as each file would hold only part of the tree. The error comes when the COPY runs, not when it is planned (`EXPLAIN` and `PREPARE` do not raise it), and a partitioned or ordered COPY of no rows succeeds and writes no file

**Examples:**
<!-- manual:example -->
```sql
-- Basic roundtrip: read and write tree
COPY (SELECT * FROM read_newick('input.nwk'))
TO 'output.nwk' (FORMAT NEWICK);

-- Write compressed tree
COPY (SELECT * FROM read_newick('input.nwk'))
TO 'output.nwk.gz' (FORMAT NEWICK);

-- Explicit compression parameter
COPY (SELECT * FROM read_newick('input.nwk'))
TO 'output.nwk' (FORMAT NEWICK, COMPRESSION 'gzip');

-- Include edge IDs (for jplace compatibility)
COPY (SELECT * FROM read_newick('reference.nwk'))
TO 'with_edges.nwk' (FORMAT NEWICK, EDGE_IDS true);

-- Exclude edge IDs even if present in input
COPY (SELECT * FROM read_newick('reference.nwk'))
TO 'no_edges.nwk' (FORMAT NEWICK, EDGE_IDS false);

-- Modify tree before writing (e.g., scale branch lengths)
COPY (
    SELECT node_index, name, branch_length * 2.0 AS branch_length,
           edge_id, parent_index
    FROM read_newick('input.nwk')
) TO 'scaled.nwk' (FORMAT NEWICK);

-- Create tree from scratch (the casts give each column its type)
CREATE TABLE my_tree AS
SELECT * FROM (VALUES
    (0::BIGINT, NULL::BIGINT, '', NULL::DOUBLE),  -- root
    (1, 0, 'A', 0.1),                              -- tip A
    (2, 0, 'B', 0.2)                               -- tip B
) AS t(node_index, parent_index, name, branch_length);

COPY (SELECT * FROM my_tree)
TO 'new_tree.nwk' (FORMAT NEWICK);
-- Produces: (A:0.1,B:0.2);

-- BIGINT tip ids, with a text label on the internal node
CREATE TABLE labeled_tree AS
SELECT * FROM (VALUES
    (0::BIGINT, NULL::BIGINT, NULL::BIGINT, 'g__Escherichia'),  -- root
    (1, 0, 101, NULL),                                          -- tip 101
    (2, 0, 102, NULL)                                           -- tip 102
) AS t(node_index, parent_index, name, label);

COPY (SELECT * FROM labeled_tree)
TO 'labeled_tree.nwk' (FORMAT NEWICK);
-- Produces: (101,102)g__Escherichia;

-- Filter to subtree (advanced - requires careful node_index management)
-- Note: Ensure parent references remain valid after filtering

-- Insert phylogenetic placements into a reference tree
-- First, create a placement table (e.g., from read_jplace output)
CREATE TABLE placements AS
SELECT * FROM (VALUES
    ('fragment_1', 0::BIGINT, 0.95::DOUBLE, 0.05::DOUBLE, 0.001::DOUBLE),
    ('fragment_2', 1::BIGINT, 0.80::DOUBLE, 0.10::DOUBLE, 0.002::DOUBLE)
) AS t(fragment_id, edge_id, like_weight_ratio, distal_length, pendant_length);

-- Write tree with placements inserted
COPY (SELECT * FROM read_newick('reference.nwk'))
TO 'with_placements.nwk' (FORMAT NEWICK, PLACEMENTS 'placements');

-- Combine with read_jplace for seamless jplace to newick workflow
CREATE TABLE jplace_placements AS
SELECT fragment_id, edge_id, like_weight_ratio, distal_length, pendant_length
FROM read_jplace('placements.jplace');

COPY (SELECT * FROM read_newick('reference.nwk'))
TO 'resolved_tree.nwk' (FORMAT NEWICK, PLACEMENTS 'jplace_placements');
```

**Validation errors:**

- "No data to write" - Empty result set
- "no root" - All nodes have a parent_index
- "multiple roots" - More than one node has NULL parent_index
- "invalid parent reference" - parent_index references non-existent node
- "cycle detected" - Circular parent-child relationship
- "disconnected nodes" - Nodes not reachable from root
- "node N has both a name ('...') and a label ('...')" - A node with a non-empty `name` and a non-empty `label`

**Placement-specific errors (when using PLACEMENTS):**

- "Placement table does not exist" - The specified table doesn't exist
- "Placement table is empty" - The table has no rows
- "missing required column" - Missing one of: fragment_id, edge_id, like_weight_ratio, distal_length, pendant_length
- "Tree has no edge_id values" - Tree data lacks edge identifiers
- "Unknown edge_id" - Placement references an edge_id not present in tree
- "distal_length is negative" - distal_length must be >= 0
- "pendant_length is negative" - pendant_length must be >= 0
- "distal_length exceeds edge length" - distal_length is larger than the edge's branch_length

**Roundtrip guarantee:**
Trees written with `COPY FORMAT NEWICK` can be read back with `read_newick` and will produce equivalent structure:
```sql
-- Write tree
COPY (SELECT * FROM read_newick('original.nwk'))
TO 'copy.nwk' (FORMAT NEWICK);

-- Read back - should have same structure
SELECT * FROM read_newick('copy.nwk');
```

**Newick Format Output:**

- Node names are included without quotes (unless containing special characters)
- Branch lengths are included after colon (`:0.123`)
- Edge IDs are included in braces when EDGE_IDS=true (`{0}`)
- Tree is terminated with semicolon (`;`)
