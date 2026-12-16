### Newick

<!-- manual:summary -->
Read Newick phylogenetic tree files and return a table with one row per node.

**Basic example:**

<!-- manual:example -->
```sql
SELECT * FROM 'tree.nwk';
```

**Parameters:**

- `filename` (VARCHAR or VARCHAR[]): Path to Newick file(s), glob pattern (e.g., `'data/*.nwk'`), or `-` / `/dev/stdin` for standard input
    - **Glob patterns**: When a single VARCHAR contains glob characters (`*`, `?`, `[`), files are expanded and sorted alphabetically
    - **Arrays**: VARCHAR[] elements are treated as literal paths (no glob expansion)
- `include_filepath` (BOOLEAN, optional, default false): Add filepath column to output

**Output schema:**

| Column | Type | Description |
| --- | --- | --- |
| `node_index` | BIGINT | 0-based index of node in tree, in postorder (see "Node numbering" below) |
| `name` | VARCHAR | Node label (empty string for unlabeled internal nodes) |
| `branch_length` | DOUBLE, nullable | Branch length (NULL if not specified in file) |
| `edge_id` | BIGINT, nullable | Edge identifier from jplace format `{n}` syntax, or `[n]` (see "Edge numbers written `[N]`" below); NULL if not specified |
| `parent_index` | BIGINT, nullable | Parent node's node_index (NULL for root) |
| `is_tip` | BOOLEAN | Whether node is a tip/leaf (has no children) |
| `filepath` | VARCHAR, optional | File path when include_filepath=true |

**Behavior:**

- Parses standard Newick format including:
    - Node names (quoted or unquoted)
    - Branch lengths (`:0.123`)
    - Edge identifiers for jplace compatibility (`{0}`, `{1}`, etc.), and the same numbers written `[0]`, `[1]`
- Supports gzip-compressed files (auto-detected from `.gz` extension)
- Supports stdin input using `-` or `/dev/stdin` (single file only)
- Returns exactly one row per node in the tree
- Root node has `parent_index = NULL`

**Edge numbers written `[N]`:** some jplace files number a tree's edges `[N]` rather than `{N}`, so `read_newick`
reads both, as [`read_jplace_newick`](#jplace) does. A jplace's tree saved to a `.nwk` file then
reads with the edge numbers its placements name.

- A comment that is only digits is the edge number where a `{N}` would be: after the branch length, or after the
  label when there is no length. `((A:0.1[0],B:0.2[1]):0.3[2]);` gives A 0, B 1 and their parent 2, and
  `([0],[1]);` numbers its two unlabelled tips 0 and 1.
- A `{N}` on the same node wins over any `[N]` there, in either order; the `[N]` are then comments.
- Two such numbers in that place, with no `{N}`, are an error, and so is one too large for a 64-bit integer.
- Every other comment is dropped: one with anything but digits (a sign, a point, a space, NHX's `[&&NHX:...]`), one
  nested in another comment, and numbers before a `(`, a `:` or a label, however many and however large. A bracket
  inside a quoted label is part of the name: `'x[7]'` is named `x[7]`. `read_jplace_newick` instead refuses a number
  before a `(`, a `:` or a label, since a placement could not join to the edge it was meant to number.
- A tree that puts other numbers there, such as support values written `[95]`, gets them as `edge_id`. They can
  then be on only some nodes, or repeat. Before joining placements on `edge_id`, or numbering a tree only when it
  has no edge numbers, check that every edge has one and no two share it:
  `SELECT count(*) FILTER (edge_id IS NULL), count(edge_id) - count(DISTINCT edge_id) FROM read_newick('t.nwk') WHERE parent_index IS NOT NULL`.

**Node numbering:** `node_index` is a postorder numbering, and code may rely on it:

- every node's children come before it, and every subtree occupies a contiguous range of indices ending at its
  root, so a node with `d` descendants has exactly the indices `node_index - d` to `node_index - 1` below it;
- siblings are numbered in their Newick (left-to-right) order;
- the root is last, so indices run from 0 to the node count minus 1;
- with several files, each tree is numbered from 0 on its own.

For `((A,B)C,(D,E)F)G;` the indices are A 0, B 1, C 2, D 3, E 4, F 5, G 6. [`shear_tree`](phylogeny.md#shear-subset-to-tips)
keeps this order, and so does [`tree_insert_name_holders`](phylogeny.md#name-holders), which numbers each holder
right after its tip; `tree_resolve_multifurcations` and `tree_resolve_placement` append the nodes they create, and
[`tree_reroot`](phylogeny.md#reroot) numbers each node on the path it reverses before the node now below it, so
their output is not postorder.

**Tree tables:** the functions that take a tree read it from a table or view in this schema, so a tree can be built in
SQL or persisted (in Parquet, say) as well as read from Newick.

- `name` holds the nodes' names, which are ids, such as a tip's feature id: VARCHAR, BIGINT or UUID, the types a
  `read_id` takes. The functions that take a tree and return one, such as
  [`shear_tree`](phylogeny.md#shear-subset-to-tips), return `name` in the type it came in, so tip ids keep their
  type, and refuse a `name` of another type (cast it).
- Text labels, such as taxonomy names on internal nodes, go in an optional `label` column (VARCHAR), so that a tree
  with BIGINT or UUID tip ids can still carry them. The functions that take a tree and return one return `label`
  when the input has it: each node keeps its label, and the nodes a function creates have none (NULL). The exceptions
  are the functions that change labels: [`tree_decorate`](taxonomy.md#decorate-with-a-taxonomy) replaces them,
  [`tree_promote_to_multifurcation`](phylogeny.md#promote-to-multifurcation) moves them between nodes (in a VARCHAR
  tree without `label`, within the internal names it reads them from), and [`tree_reroot`](phylogeny.md#reroot)
  clears them, with the names, on the nodes whose clades it changes.
- An unnamed node's `name` is `''` in a VARCHAR tree, as `read_newick` writes it, and NULL in a BIGINT or UUID tree.
- The functions that take a tree and return one hold an unspecified length as NaN, so a NaN `branch_length` comes
  back NULL, and a VARCHAR tree's NULL `name` comes back `''`. `tree_decorate` returns each length as it was read.
- Newick holds one label per node, so `read_newick` puts every node's text in `name` and returns no `label`.
  [`COPY ... (FORMAT NEWICK)`](writing.md#newick) writes a node's `label` where its `name` is NULL or `''`, so a
  tree written out and read back has its labels in `name`.

<!-- manual:examples -->
#### Query Newick trees

<!-- manual:example -->
```sql
-- Read a single Newick file
SELECT * FROM read_newick('tree.nwk');

-- Get tip names only
SELECT name FROM read_newick('tree.nwk')
WHERE is_tip = true;

-- Count nodes in tree
SELECT COUNT(*) AS total_nodes,
       COUNT(*) FILTER (WHERE is_tip) AS tips,
       COUNT(*) FILTER (WHERE NOT is_tip) AS internal_nodes
FROM read_newick('tree.nwk');

-- Read tree with edge IDs (jplace format)
SELECT name, edge_id, branch_length
FROM read_newick('reference.nwk')
WHERE edge_id IS NOT NULL;

-- Read multiple trees with glob pattern
SELECT filepath, COUNT(*) AS num_nodes
FROM read_newick('trees/*.nwk', include_filepath=true)
GROUP BY filepath;

-- Read gzip-compressed tree
SELECT * FROM read_newick('tree.nwk.gz');

-- Read from stdin
SELECT * FROM read_newick('/dev/stdin');

-- Find the root node
SELECT * FROM read_newick('tree.nwk')
WHERE parent_index IS NULL;

-- Calculate tree depth (number of edges from the root)
WITH RECURSIVE node_depth AS (
    SELECT node_index, name, parent_index, is_tip, 0 AS depth
    FROM read_newick('tree.nwk')
    WHERE parent_index IS NULL
    UNION ALL
    SELECT t.node_index, t.name, t.parent_index, t.is_tip, nd.depth + 1
    FROM read_newick('tree.nwk') t
    JOIN node_depth nd ON t.parent_index = nd.node_index
)
SELECT name, depth FROM node_depth
WHERE is_tip ORDER BY depth DESC;
```

<!-- manual:notes -->
#### Newick standard input and format notes

**Stdin limitations:**

- Cannot be used in multi-file arrays (e.g., `['/dev/stdin', 'file.nwk']` will error)
- User must know the format of their stdin data

**Newick Format Notes:**

- Standard format for representing phylogenetic trees as text
- Parentheses denote tree structure: `(A,B)` means A and B share a parent
- Colons precede branch lengths: `A:0.1` means tip A with branch length 0.1
- Semicolons terminate the tree: `(A,B);`
- Edge IDs in braces are an extension for jplace: `A:0.1{0}` has edge_id 0
