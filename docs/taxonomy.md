# Taxonomy

Methods for obtaining, parsing and checking taxonomies, and for decorating a tree with one.

## Table of contents

- [Taxonomies and lineages](#taxonomies-and-lineages) - Obtain and use taxonomies: the full NCBI tree (bulk/offline), online lineage lookups, offline lineage collapse, parsing prefixed lineage strings, checking a taxonomy, mapping NCBI ranks, and GTDB's labels and genome metadata.
    - [Read the taxonomy tree (`read_ncbi_taxdump`)](#read-the-taxonomy-tree-read_ncbi_taxdump) - Bulk/offline: download + cache the taxonomy tree.
    - [Remap retired taxids (`read_ncbi_taxdump_merged`)](#remap-retired-taxids-read_ncbi_taxdump_merged) - The retired→current taxid map.
    - [Read every name class (`read_ncbi_taxdump_names`)](#read-every-name-class-read_ncbi_taxdump_names) - All of `names.dmp`, including `genbank common name`.
    - [List deleted taxids (`read_ncbi_taxdump_deleted`)](#list-deleted-taxids-read_ncbi_taxdump_deleted) - The taxids NCBI deleted outright.
    - [Look up lineages online (`read_ncbi_lineage`)](#look-up-lineages-online-read_ncbi_lineage) - Online/rate-limited: resolve a handful of taxids via E-utilities.
    - [Collapse the tree to lineages (`taxonomy_lineage`)](#collapse-the-tree-to-lineages-taxonomy_lineage) - Offline: rank-collapse a taxdump tree, identical schema to `read_ncbi_lineage`.
    - [Parse lineage strings (`parse_lineage`)](#parse-lineage-strings-parse_lineage) - Turn a `d__…; p__…` lineage string (GTDB, Greengenes2, tax2tree) into the shared schema's rank columns.
    - [Check a taxonomy (`taxonomy_violations`)](#check-a-taxonomy-taxonomy_violations) - Every problem in a taxonomy (`feature_id` and the shared schema's rank columns), as rows: bad ids and values, repeated ids, gaps, and names under more than one parent.
    - [Map an NCBI rank to its column (`lineage_rank`)](#map-an-ncbi-rank-to-its-column-lineage_rank) - The shared schema's column an NCBI rank collapses into, so `superkingdom` and `domain` look up alike.
    - [Split GTDB labels (`gtdb_label`, `gtdb_species_label`)](#split-gtdb-labels-gtdb_label-gtdb_species_label) - A GTDB name's base and the suffix GTDB gives the parts of a split taxon (`Bacillota_A`), to find split and polyphyletic taxa.
    - [Read GTDB's genome metadata (`read_gtdb_metadata`, `read_gtdb_qc_failed`)](#read-gtdbs-genome-metadata-read_gtdb_metadata-read_gtdb_qc_failed) - Download and cache a GTDB release's genome metadata and its list of genomes that failed GTDB's quality checks, or read the files; link an NCBI species to its type strain's genome.
- [Tree decoration (tax2tree)](#tree-decoration-tax2tree) - Label a tree's internal nodes from a taxonomy, and read lineages back from a labeled tree.
    - [Decorate with a taxonomy](#decorate-with-a-taxonomy) - Label a tree's internal nodes with the taxonomy names of the tips below them (tax2tree's decorate).
    - [Decoration diagnostics](#decoration-diagnostics) - What decorating a tree passed over or changed, one row per event.
    - [Decoration scores](#decoration-scores) - The node each name was placed on, with its F-measure.
    - [Lineages from a labeled tree](#lineages-from-a-labeled-tree) - Each tip's lineage from the taxonomy labels above it.

## Taxonomies and lineages

[`read_ncbi(...)`](insdc_ncbi.md#read-metadata) returns a `taxonomy_id` per accession, but a bare taxid is not very
useful on its own. These functions turn taxids into ranks, scientific names, and full
lineages, and let you navigate the NCBI taxonomy as a tree.

There are **two acquisition paths**, chosen by how much of the taxonomy you need:

| | Function | Use when |
|---|---|---|
| **Bulk / offline** | `read_ncbi_taxdump` (+ `taxonomy_lineage`) | You need the whole taxonomy, join against many taxids, or want to work without repeated network calls. Downloads the full dump once (~450 MB extracted) and caches it. |
| **Online / rate-limited** | `read_ncbi_lineage` | You have a handful of taxids and just want their lineages. One E-utilities round-trip per batch; subject to NCBI rate limits. |

`taxonomy_lineage` (offline) and `read_ncbi_lineage` (online) emit the **identical
schema**, so you can develop against the API and switch to the cached dump at scale
without changing downstream SQL.

The NCBI taxonomy is a tree in the exact shape `read_newick` emits, so `read_ncbi_taxdump`
output (`node_index`, `parent_index`, `name`, `is_tip`, plus `rank`) drops straight into
the existing tree tooling.

**Malformed input fails loudly.** All four taxdump readers validate what they parse rather
than coercing it, because a taxonomy that silently reads *slightly* wrong is worse than one
that refuses to read:

- **Field widths are checked exactly** for `names.dmp` (4), `merged.dmp` (2) and
  `delnodes.dmp` (1) — the widths NCBI's `taxdump_readme.txt` documents and whose every
  field is consumed. A row of a different width means the layout moved, and reading it
  positionally would return a `name_class` that is really a `unique_name`: well-formed to
  every downstream check. Errors name the member and line. `nodes.dmp` is checked as a
  lower bound instead, since its documented width differs between `taxdump` (13 fields) and
  `new_taxdump` (18) and only the first three are read.
- **Taxids must be integers outright.** A non-numeric, partially-numeric (`123abc`) or
  out-of-range value is rejected rather than becoming `0`, being truncated, or clamping to
  `INT64_MAX` — the latter two land inside the valid taxid range where no caller could tell
  them from real data.
- **A reader requires the member it reads**, and only that member (see
  [`read_ncbi_taxdump_deleted`](#list-deleted-taxids-read_ncbi_taxdump_deleted)).

### Read the taxonomy tree (`read_ncbi_taxdump`)

Reads NCBI's taxonomy dump into the tree-table schema. With no argument it downloads the
canonical dump from NCBI and caches the extracted files locally, so subsequent calls are
fast and offline.

**Requirements:**

- Requires the `httpfs` extension (automatically loaded) only when downloading or reading a remote source
- Network access to NCBI (ftp.ncbi.nlm.nih.gov) for the default download, which is retried as [Requests: waits and where they go](insdc_ncbi.md#requests-waits-and-where-they-go) describes

```sql
-- Download (once) and read the whole NCBI taxonomy
SELECT COUNT(*) FROM read_ncbi_taxdump();
```

**Parameters:**

- `source` (VARCHAR, positional, optional): where to read the dump from. Omit (or pass NULL) to auto-download the default dump. May be:
    - a **directory** of already-extracted `.dmp` files (read directly; no download/untar)
    - a local or remote (`http://`/`https://`) `taxdump.tar.gz` archive (streamed, gunzipped, and untarred)
- `refresh` (BOOLEAN, optional, default false): re-download the default dump even if a cached copy exists

**Output schema (tree-table + `rank`, consistent with `read_newick`):**

- `node_index` (BIGINT): the tax_id
- `parent_index` (BIGINT, nullable): the parent tax_id; **NULL for the root** (NCBI self-parents taxid 1)
- `name` (VARCHAR): scientific name (`name_class = 'scientific name'`). Every other name class — synonyms, `genbank common name`, authorities — is reached via [`read_ncbi_taxdump_names`](#read-every-name-class-read_ncbi_taxdump_names), not here
- `rank` (VARCHAR): raw NCBI rank string (e.g. `superkingdom`, `domain`, `phylum`, ..., `strain`, `no rank`)
- `is_tip` (BOOLEAN): true iff no node lists this node as its parent

**Behavior:**

- Default source is `https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz`
- The **extracted** `.dmp` files are cached under `${XDG_CACHE_HOME:-$HOME/.cache}/miint/taxonomy/`, so download + gunzip + untar happen once; later reads hit the fast local-directory path. Set `MIINT_TAXONOMY_CACHE_DIR` to override the cache location.
- The tree contains **live nodes only**. Merged-away taxids live in `read_ncbi_taxdump_merged`, deleted ones in `read_ncbi_taxdump_deleted`; neither appears here.
- Emitted faithfully — `unclassified`/`environmental`/`no rank` nodes are included, not filtered.

**Examples:**
```sql
-- Read a previously extracted dump directory (fully offline)
SELECT node_index, parent_index, name, rank
FROM read_ncbi_taxdump('/data/taxonomy/')
WHERE node_index = 562;

-- Read a specific archive (local or remote)
SELECT * FROM read_ncbi_taxdump('/downloads/taxdump.tar.gz');

-- Force a fresh download of the default dump
SELECT COUNT(*) FROM read_ncbi_taxdump(refresh := true);

-- Join sequence metadata's taxonomy_id against the tree
SELECT m.accession, t.name AS organism, t.rank
FROM read_ncbi(['NC_001416.1', 'NC_000913.3']) m
JOIN read_ncbi_taxdump() t ON t.node_index = m.taxonomy_id;
```

### Remap retired taxids (`read_ncbi_taxdump_merged`)

NCBI periodically merges taxids; the merged (retired) ids never appear in the live tree.
This exposes the retired→current map from `merged.dmp` so you can remap taxids in your own
data **before** joining against the tree — a naive join would silently drop merged taxids.

**Parameters:** same `source` / `refresh` as `read_ncbi_taxdump`.

**Output schema:**

| Column | Type | Description |
| --- | --- | --- |
| `old_taxid` | BIGINT | the retired taxid |
| `new_taxid` | BIGINT | the current taxid it was merged into |

**Example:**
```sql
-- Remap possibly-retired taxids to current ones, then join the tree
WITH remap AS (SELECT * FROM read_ncbi_taxdump_merged())
SELECT d.my_taxid, COALESCE(r.new_taxid, d.my_taxid) AS current_taxid, t.name
FROM my_data d
LEFT JOIN remap r ON r.old_taxid = d.my_taxid
LEFT JOIN read_ncbi_taxdump() t ON t.node_index = COALESCE(r.new_taxid, d.my_taxid);
```

### Read every name class (`read_ncbi_taxdump_names`)

`read_ncbi_taxdump` collapses each taxon to its scientific name, which leaves the rest of
`names.dmp` unreachable. This is the **verbatim** view of that member: one row per name,
no class filtered out. Use it when you need a second name for a taxon — most often
`genbank common name`, which is what someone searching for a taxon is likely to type.

**Parameters:** same `source` / `refresh` as `read_ncbi_taxdump`.

**Output schema:**

| Column | Type | Description |
| --- | --- | --- |
| `taxid` | BIGINT | the taxon the name belongs to |
| `name` | VARCHAR | the name itself (`name_txt`) |
| `unique_name` | VARCHAR | NCBI's disambiguator, supplied when a name string is shared across taxa; **empty string** (not NULL) on most rows |
| `name_class` | VARCHAR | which kind of name this is |

**Behavior:**

- Rows are emitted in file order, so a taxon's names are grouped but not sorted by class
- A taxon has exactly one `scientific name` but may carry several rows of another class, so aggregate rather than assuming one row per (taxid, class) pair
- Reads **only** `names.dmp` — not the whole dump — so it can be joined against the other readers without each one paying for members it does not use
- The classes present in the current dump, by frequency: `scientific name`, `authority`, `type material`, `synonym`, `includes`, `equivalent name`, `genbank common name`, `common name`, `acronym`, `in-part`, `blast name`. Only ~1% of taxa have a `genbank common name`, so expect NULL for most.

**Examples:**
```sql
-- Scientific name alongside the genbank common name, one row per taxon
SELECT taxid,
       MAX(name) FILTER (name_class = 'scientific name')     AS scientific_name,
       MAX(name) FILTER (name_class = 'genbank common name') AS common_name
FROM read_ncbi_taxdump_names()
WHERE taxid IN (9606, 10090, 562)
GROUP BY taxid;
-- 9606  | Homo sapiens     | human
-- 10090 | Mus musculus     | house mouse
-- 562   | Escherichia coli | NULL      <- no genbank common name

-- Every name NCBI records for one taxon
SELECT name_class, name FROM read_ncbi_taxdump_names() WHERE taxid = 9606;

-- Resolve a free-text name to a taxid across all classes
SELECT DISTINCT taxid FROM read_ncbi_taxdump_names() WHERE name ILIKE 'house mouse';
```

### List deleted taxids (`read_ncbi_taxdump_deleted`)

NCBI deletes taxids outright as well as merging them. A deleted taxid appears in neither
the live tree nor `read_ncbi_taxdump_merged`, so without this member it is
indistinguishable from a taxid that never existed — and a stored taxid that stops
resolving cannot be told apart from bad input. This exposes `delnodes.dmp`.

**Parameters:** same `source` / `refresh` as `read_ncbi_taxdump`.

**Output schema:**

- `taxid` (BIGINT): the deleted taxid

There is no replacement column: unlike a merge, a deletion names no successor.

**Behavior:**

- A dump carrying no `delnodes.dmp` is an **error**, not zero rows. "Nothing was deleted" and "the extraction was incomplete" must not look alike to a caller that treats the result as authoritative — an empty answer read as truth would un-retire every taxid NCBI has deleted. Each reader requires only the member it reads, so a dump without `delnodes.dmp` is still perfectly usable via `read_ncbi_taxdump` and `read_ncbi_taxdump_names`.
- Deletions substantially outnumber merges (~778k vs ~100k in the current dump)
- The live, merged, and deleted id sets are mutually disjoint — a taxon is exactly one of the three

**Examples:**
```sql
-- Classify stored taxids as live, merged away, or deleted
SELECT d.my_taxid,
       CASE WHEN t.node_index IS NOT NULL THEN 'live'
            WHEN m.old_taxid  IS NOT NULL THEN 'merged'
            WHEN x.taxid      IS NOT NULL THEN 'deleted'
            ELSE 'unknown' END AS status,
       m.new_taxid AS replaced_by
FROM my_data d
LEFT JOIN read_ncbi_taxdump()         t ON t.node_index = d.my_taxid
LEFT JOIN read_ncbi_taxdump_merged()  m ON m.old_taxid  = d.my_taxid
LEFT JOIN read_ncbi_taxdump_deleted() x ON x.taxid      = d.my_taxid;

-- How many taxids has NCBI deleted?
SELECT COUNT(*) FROM read_ncbi_taxdump_deleted();
```

### Look up lineages online (`read_ncbi_lineage`)

Resolves a small set of taxids to full lineages via NCBI E-utilities (`efetch`,
`db=taxonomy`). This is the **online** path — for large taxid sets or repeated use, prefer
the cached `read_ncbi_taxdump` + `taxonomy_lineage`, which emit the identical schema.

**Requirements:**

- Requires the `httpfs` extension (automatically loaded)
- Network access to NCBI (eutils.ncbi.nlm.nih.gov)

```sql
-- One taxid
SELECT * FROM read_ncbi_lineage(562);
```

**Parameters:**

| Parameter | Type and default | Description |
| --- | --- | --- |
| `taxid` | BIGINT or BIGINT[] | the taxon(s) to resolve |
| `api_key` | VARCHAR, optional | NCBI API key for higher rate limits (10 req/s vs 3 req/s) |
| `batch_size` | BIGINT, optional, default 500, max 10000 | taxids per `epost`+`efetch` round-trip |

**Output schema (the shared lineage schema, identical to `taxonomy_lineage`):**

- `taxid` (BIGINT): the query taxon
- `name` (VARCHAR): its scientific name
- `rank` (VARCHAR): its rank
- `domain`, `phylum`, `class`, `"order"`, `family`, `genus`, `species`, `strain` (VARCHAR): the rank-collapsed lineage; NULL where that rank is absent. `class` and `order` are SQL reserved words — quote `"order"` (and, when needed, `"class"`) in queries.
- `lineage` (VARCHAR): formatted `d__…;p__…;c__…;o__…;f__…;g__…;s__…`, with `;t__<strain>` appended when a strain is present

**Behavior:**

- Both the legacy `superkingdom` and the newer `domain` rank collapse to the `domain` column (NCBI is mid-transition)
- Taxids silently omitted by NCBI are reported via `miint_warnings()`, not raised; a taxid that NCBI has since merged is recognised as resolved (via the response's `AkaTaxIds`) rather than reported as missing
- Rate-limited and retried on transient failures with exponential backoff; [Requests: waits and where they go](insdc_ncbi.md#requests-waits-and-where-they-go) gives the limits, the waits and the `miint_ncbi_eutils_url` mirror setting

**Examples:**
```sql
-- Several taxids
SELECT taxid, name, genus, species, lineage
FROM read_ncbi_lineage([562, 9606]);

-- Higher rate limit with an API key
SELECT taxid, lineage FROM read_ncbi_lineage([562, 9606], api_key := 'your_ncbi_api_key');
```

### Collapse the tree to lineages (`taxonomy_lineage`)

The **offline** counterpart to `read_ncbi_lineage`: walks a taxdump tree (read internally
via `read_ncbi_taxdump`) from each taxon up to the root and rank-collapses the path into
the **same schema** `read_ncbi_lineage` emits. Because the schema is identical, offline and
online are drop-in interchangeable.

```sql
-- Same call shape and schema as read_ncbi_lineage, but offline over the cached dump
SELECT * FROM taxonomy_lineage(taxids := [562, 9606]);
```

**Parameters:**

| Parameter | Type and default | Description |
| --- | --- | --- |
| `taxids` | BIGINT[], optional, default NULL | the taxa to resolve. NULL collapses **every** live node (see the memory note below). |
| `source` | optional, default NULL | passed straight to `read_ncbi_taxdump` — NULL auto-downloads/uses the cache; a directory or `.tar.gz` reads that instead |
| `refresh` | BOOLEAN, optional, default false | passed to `read_ncbi_taxdump` |

**Output schema:** identical to [`read_ncbi_lineage`](#look-up-lineages-online-read_ncbi_lineage).

**Behavior:**

- Rank→column mapping (the one [`lineage_rank`](#map-an-ncbi-rank-to-its-column-lineage_rank) gives, shared with `read_ncbi_lineage`): `superkingdom` **or** `domain` → `domain`; `phylum`/`class`/`order`/`family`/`genus`/`species`/`strain` → their like-named columns; all other ranks (`clade`, `subspecies`, `no rank`, …) are dropped. Absent ranks are NULL in their column but rendered empty (e.g. `p__`) in the formatted `lineage`.
- A requested taxid that is not a live node produces no row (same omission semantics as `read_ncbi_lineage`; remap first with `read_ncbi_taxdump_merged` if a taxid may be retired).
- The taxdump is parsed once per call, regardless of how many taxids are requested.

**Examples:**
```sql
-- Read from an extracted dump directory instead of the default cache
SELECT taxid, lineage
FROM taxonomy_lineage(taxids := [562], source := '/data/taxonomy/');

-- Attach lineages to sequence metadata by taxonomy_id
SELECT m.accession, l.lineage
FROM read_ncbi(['NC_001416.1', 'NC_000913.3']) m
JOIN taxonomy_lineage(source := '/data/taxonomy/') l ON l.taxid = m.taxonomy_id;
```

**Notes:**

- **Memory:** calling `taxonomy_lineage()` with `taxids := NULL` over the full NCBI tree materializes a lineage for every one of ~2.9M nodes and is memory-heavy (tens of GB peak). For typical use, always pass `taxids := [...]` — resolving thousands of taxids is fast and light. The unfiltered form is intended for whole-taxonomy exports on machines with ample RAM.

### Parse lineage strings (`parse_lineage`)

Turns a prefixed lineage string, as written by GTDB, Greengenes2, tax2tree and
`taxonomy_lineage` itself, into the eight rank columns of the
[shared lineage schema](#look-up-lineages-online-read_ncbi_lineage). Use it to turn a
`(feature_id, lineage)` taxonomy into those columns. It works on any prefixed lineage, not
only NCBI ones.

```sql
-- A QIIME 2 taxonomy.tsv (header: Feature ID, Taxon, Confidence). The classifier writes
-- 'Unassigned', which has no prefix, for features it could not classify.
SELECT "Feature ID" AS feature_id, unnest(parse_lineage(Taxon))
FROM read_csv('taxonomy.tsv', delim = '\t', header = true)
WHERE Taxon <> 'Unassigned';
```

**Parameters:**

- `lineage` (VARCHAR): for example `d__Bacteria; p__Bacillota; c__Bacilli` or `d__Bacteria;p__Bacillota;c__Bacilli`
- `domain_letter` (VARCHAR, named only, default `'d'`): the prefix letter of the domain, `'d'` or `'k'`. Greengenes 13_8 writes `k__Bacteria`; pass `domain_letter := 'k'` to read it. It must be a constant, so one call cannot mix `d__` and `k__` rows.
- `allow_subset` (BOOLEAN, named only, default `false`): accept a lineage that starts below the domain, such as `c__Bacilli; o__Lactobacillales` or `p__Bacillota`. The internal node labels of a tree decorated by tax2tree are like this: each starts at the rank where decoration began. The ranks above the first field are NULL, and the result type is the same. It must be a constant.

**Returns:** `STRUCT(domain, phylum, class, "order", family, genus, species, strain)`, all
VARCHAR: the shared schema's rank columns, in its order. A NULL `lineage` returns NULL.
DuckDB 2.0 does not accept `(expr).*`, so use `unnest(parse_lineage(lineage))` to turn
the struct into columns.

**Rules:**

- Fields are separated by `;`, and whitespace around a field is ignored, so `'; '` and `';'` both work.
- Each field is `<letter>__<name>`, and its letter must match its position: `d p c o f g s t` (domain through strain). A skipped rank therefore errors rather than shifting the names below it into the wrong columns.
- With `allow_subset := true`, the first field's letter picks the rank the lineage starts at, and each later field must carry the next rank's letter. `c__A; o__B` gives class `A` and order `B`; `c__A; f__B` (order skipped) and `o__B; c__A` (reversed) are errors.
- An empty name (`p__`) is NULL, and a lineage with fewer than eight fields leaves the deeper ranks NULL. `d__A;p__;c__;o__;f__;g__;s__` gives domain `A` and seven NULLs.
- Lineages without rank prefixes are not supported: raw SILVA, and the QIIME releases of SILVA up to 132, whose `D_0__`, `D_1__`, ... prefixes name a depth rather than a rank.
- A `lineage` written by `taxonomy_lineage` or `read_ncbi_lineage` parses back into the columns it was written from, provided no name contains `;`, starts or ends with whitespace, or itself starts with a rank prefix such as `p__`. NCBI has a few names containing `;`, such as the species `Rhodococcus sp. SJ-2;3`; each splits into an extra field that fails its prefix check, so `parse_lineage` errors on those lineages.
- `parse_lineage` does not reject gaps: `d__A; p__; c__C` returns phylum NULL and class `C`. Consumers that need gap-free lineages check that themselves: [`taxonomy_violations`](#check-a-taxonomy-taxonomy_violations) lists the gaps, and a taxonomy's other problems.

**Errors** quote the lineage and name the field:

- an empty lineage, or an empty field (a trailing or doubled `;`)
- a prefix letter out of position, or `k__` without `domain_letter := 'k'` (and `d__` with it)
- a lineage that starts below the domain without `allow_subset := true`
- a field after strain (in a lineage from the domain, a ninth field)
- a name with whitespace after its prefix (`d__ Bacteria`) or a second prefix (`p__p__Bacillota`, usually a prefix that should have been stripped)

**Examples:**
```sql
-- Greengenes 13_8, which writes k__ for the domain
SELECT feature_id, unnest(parse_lineage(lineage, domain_letter := 'k'))
FROM gg_13_8_taxonomy;

-- The internal node labels of a tree decorated by tax2tree, such as
-- 'f__Lachnospiraceae; g__Blautia'. (When tax2tree keeps support values it writes
-- '95:f__Lachnospiraceae; g__Blautia'; strip the support first.) read_newick gives an
-- unlabeled node the name ''.
SELECT node_index, unnest(parse_lineage(name, allow_subset := true))
FROM read_newick('decorated.nwk')
WHERE NOT is_tip AND name <> '';

-- An error stops at the first bad row. TRY lists them all.
SELECT feature_id, lineage
FROM raw_taxonomy
WHERE lineage IS NOT NULL AND TRY(parse_lineage(lineage)) IS NULL;
```

### Check a taxonomy (`taxonomy_violations`)

Lists every problem in a taxonomy, a `feature_id` and the
[shared lineage schema](#look-up-lineages-online-read_ncbi_lineage)'s eight rank columns, one
row each, without raising an error for any of them. Use it to see whether a taxonomy is
consistent before a tool relies on it: one lineage per id, no NULL rank above a set one, and
every name under one parent. It also suits a pipeline that builds taxonomies and keeps their
problems, since every problem comes back, each with the `feature_id` of the row at fault.

```sql
-- tax2tree's input, (id, lineage) lines with no header, as in Greengenes2's backbone taxonomy.
-- A QIIME 2 taxonomy.tsv has a header instead: read it as parse_lineage's example does.
CREATE VIEW tx AS
SELECT column0 AS feature_id, unnest(parse_lineage(column1))
FROM read_csv('taxonomy.tsv', delim = '\t', header = false);

SELECT kind, count(*) FROM taxonomy_violations('tx') GROUP BY kind;
```

**Parameters:**

- `taxonomy` (VARCHAR): the name of a table or view with `feature_id` and the shared lineage schema's eight rank columns (`domain`, `phylum`, `class`, `"order"`, `family`, `genus`, `species`, `strain`), in any order and any case. `feature_id` is VARCHAR, BIGINT or UUID; the rank columns are VARCHAR, NULL at a rank the lineage does not name. Other columns are ignored, so [`taxonomy_lineage`](#collapse-the-tree-to-lineages-taxonomy_lineage) output can be checked as it is once its `taxid` is renamed `feature_id`. [`parse_lineage`](#parse-lineage-strings-parse_lineage) turns lineage strings into these columns, as the examples do. A CTE cannot be named: use a view or a TEMP table (see [passing relations by name](table_of_contents.md#passing-relations-by-name)).

**Returns:** one row per problem, in no particular order:

- `kind` (VARCHAR): the problem, from the table below.
- `feature_id` (the input's type): the id of the row at fault.
- `rank` (VARCHAR): the rank column the problem is in, such as `genus`: a column name, as [`lineage_rank`](#map-an-ncbi-rank-to-its-column-lineage_rank) returns, not an NCBI rank.
- `name` (VARCHAR): the value at fault, as given.
- `parent` (VARCHAR): for `multiple_parents`, this row's value one rank up, as given; NULL when that rank is NULL.
- `detail` (VARCHAR): why an id or value is invalid.

A column a kind does not use is NULL.

| `kind` | One row per | `rank` | `name` | `parent` | `detail` |
|---|---|---|---|---|---|
| `invalid_id` | row whose `feature_id` is NULL or `''` | | | | `is NULL`, `is empty` |
| `invalid_value` | value that is not a bare name | its column | the value | | `is empty`, `starts or ends with whitespace`, `starts with a rank prefix such as 'p__'`, `contains ';'` |
| `duplicate_id` | row whose `feature_id` is on more than one row | | | | |
| `gap` | row with a NULL rank above a set one | the first NULL rank | | | |
| `multiple_parents` | row that puts a name under one of its several parents | the name's rank | the name | the parent | |

**Rules:**

- A name is taken together with its rank and compared whole: `Bacillus` and `Bacillus_A` are two names, and so are a family and a genus both called `X`. Its parent is the value one rank up, so a species' parent is its genus; a domain has none.
- A NULL rank counts as a parent. A genus under a NULL family in one row and a named family in another is under two parents, and the first row has a gap too. An empty value, `''`, is not a NULL rank: it is an `invalid_value`, a parent of its own (distinct from NULL), and no gap.
- Names are taken as given: nothing is trimmed, nothing is cut at a placeholder such as `uncultured` or `Incertae Sedis`, and no row is left out. So an invalid value is a name of its own in the parent check: `' fA'` is not `fA`, and fixing it can remove a `multiple_parents` row as well as its `invalid_value` row.
- Each row of a repeated id is reported, and each still takes part in the parent check. To check parents across files that may share ids, but ids within each file, run it on the union for `multiple_parents` and on each file for the rest (last example).
- Trailing NULL ranks are not gaps: a lineage may stop at any rank, or be NULL throughout.
- Ids and names compare byte for byte, whatever the columns' collation, as tax2tree and the files it reads compare them: under `COLLATE NOCASE`, `Bacillus` and `bacillus` are still two names, and `a` and `A` two ids.
- To count how many rows carry a repeated id, or put a name under a parent, group the rows: `count(*)`.

**Errors**, raised when the statement is bound, before any row is read (so `EXPLAIN` and `PREPARE` raise them too):

- a NULL relation name, a relation that does not exist, or a CTE ([passing relations by name](table_of_contents.md#passing-relations-by-name))
- a missing `feature_id` or rank column; a misspelled rank column is reported as missing, since other columns are ignored
- a `feature_id` that is not VARCHAR, BIGINT or UUID, or a rank column that is not VARCHAR

Raised at execution instead, so `EXPLAIN` and `PREPARE` do not catch it: a column read with a type other than the one the statement was bound with, such as a view over a file that was rewritten after `PREPARE`. Run or prepare the statement again.

**Examples:**
```sql
-- Each name under more than one parent, with each parent and how many rows put it there
SELECT rank, name, parent, count(*) AS n_rows
FROM taxonomy_violations('tx')
WHERE kind = 'multiple_parents'
GROUP BY ALL
ORDER BY rank, name, parent;

-- Two files that may share ids: parents over both, everything else per file
CREATE VIEW both_files AS SELECT * FROM primary_tx UNION ALL SELECT * FROM secondary_tx;

SELECT * FROM taxonomy_violations('both_files') WHERE kind = 'multiple_parents';

SELECT 'primary' AS file, * FROM taxonomy_violations('primary_tx') WHERE kind <> 'multiple_parents'
UNION ALL
SELECT 'secondary', * FROM taxonomy_violations('secondary_tx') WHERE kind <> 'multiple_parents';
```

### Map an NCBI rank to its column (`lineage_rank`)

Names the [shared lineage schema](#look-up-lineages-online-read_ncbi_lineage)'s column that
an NCBI rank collapses into, the mapping `read_ncbi_lineage` and `taxonomy_lineage` use.
Older taxdumps write the rank `superkingdom` and newer ones `domain`, so a lookup that
filters on the raw rank finds nothing in a taxdump written with the other one;
`lineage_rank` gives `domain` for both.

```sql
-- The domains of a taxdump, whether it ranks them superkingdom or domain.
SELECT node_index, name, rank
FROM read_ncbi_taxdump()
WHERE lineage_rank(rank) = 'domain';
```

**Parameters:**

- `ncbi_rank` (VARCHAR): an NCBI rank, as in `read_ncbi_taxdump`'s `rank` column.

**Returns:** VARCHAR, one of `domain`, `phylum`, `class`, `order`, `family`, `genus`,
`species` or `strain`:

- `superkingdom` and `domain` give `domain`; `phylum`, `class`, `order`, `family`, `genus`, `species` and `strain` give their own name.
- Every other rank (`clade`, `kingdom`, `subspecies`, `no rank`, ...) gives NULL: the schema drops it, as the lineage functions do. So does a NULL `ncbi_rank`.
- Ranks are matched exactly as NCBI writes them, in lower case: `Phylum` and `' phylum'` give NULL.

**Examples:**
```sql
-- How many nodes of each NCBI rank fall into each schema column.
SELECT lineage_rank(rank) AS column_name, rank, count(*) AS nodes
FROM read_ncbi_taxdump()
GROUP BY ALL
ORDER BY column_name NULLS LAST, rank;
```

### Split GTDB labels (`gtdb_label`, `gtdb_species_label`)

When GTDB splits a taxon, the part that holds its type keeps the name and the other parts
carry a suffix: `Bacillota_A`, `Pseudomonas_E`, and at species `Pseudomonas_E fluorescens_B`.
These functions split a name into its base name, which the parts share, and its suffix, so a
split taxon, polyphyletic ones included, can be found by grouping on the base. [`parse_lineage`](#parse-lineage-strings-parse_lineage) keeps names
whole, as the shared schema does; split them afterwards. The functions only split: any
grouping key is the caller's to build from the parts. GTDB's lineages come in its taxonomy
files, as in the examples below, and in the `gtdb_taxonomy` column of
[`read_gtdb_metadata`](#read-gtdbs-genome-metadata-read_gtdb_metadata-read_gtdb_qc_failed).

**Parameters:**

- `name` (VARCHAR): one name, without its rank prefix, as `parse_lineage` returns it (`Bacillota_A`, not `p__Bacillota_A`).

**Returns:** all fields VARCHAR.

- `gtdb_label(name)`: `STRUCT(base, suffix)`, for the ranks above species.
- `gtdb_species_label(name)`: `STRUCT(genus_base, genus_suffix, epithet, epithet_suffix)`. `epithet` is everything after the genus label and its space, without the epithet's suffix: the specific epithet, or for a name such as `Foo bar subsp. baz`, all of `bar subsp. baz`.

A suffix is returned without its underscore (`Bacillota_A` gives `Bacillota` and `A`), and a
name without one has a NULL suffix. A name that does not fit the rules below, or a NULL
name, gives NULL rather than an error, and so do its fields.

**Rules:**

- A base name is ASCII letters, digits and `-`: `CAG-41`, `UBA1234`.
- A suffix is `_` followed by runs of capital letters and digits joined by single underscores: `_A`, `_A1`, or `_Y_123`, which is one suffix, `Y_123`. `Foo_A_`, `Foo__A` and `Foo_a` do not fit.
- A species is the genus label, one space, then the epithet, each with its own optional suffix. The epithet may hold single spaces and dots, as in `bar subsp. baz`, and its suffix may only sit at its very end: `bar subsp. baz_A` fits, `bar_A subsp. baz` does not.

**Examples:**
```sql
-- A GTDB taxonomy file (bac120_taxonomy.tsv: accession, then the lineage), in the
-- shared schema's columns.
CREATE TABLE gtdb AS
SELECT column0 AS accession, unnest(parse_lineage(column1))
FROM read_csv('bac120_taxonomy.tsv', delim = '\t', header = false);

-- Phyla that GTDB splits: a base name some of whose labels carry a suffix.
SELECT gtdb_label(phylum).base AS base, list(DISTINCT phylum ORDER BY phylum) AS labels
FROM gtdb
GROUP BY base
HAVING bool_or(gtdb_label(phylum).suffix IS NOT NULL);

-- Species that share a genus base and an epithet but differ by suffix. The key, here
-- the genus base and the epithet, is the caller's choice.
SELECT s.genus_base, s.epithet, list(DISTINCT species ORDER BY species) AS labels
FROM (SELECT species, gtdb_species_label(species) AS s FROM gtdb)
WHERE s IS NOT NULL
GROUP BY ALL
HAVING count(DISTINCT species) > 1;

-- Names that do not fit the rules.
SELECT DISTINCT genus FROM gtdb WHERE genus IS NOT NULL AND gtdb_label(genus) IS NULL;
```

### Read GTDB's genome metadata (`read_gtdb_metadata`, `read_gtdb_qc_failed`)

With each release, GTDB (the Genome Taxonomy Database) publishes a table of every genome
it places: its GTDB and NCBI taxonomies, its quality estimates, and whether it is type
material. `read_gtdb_metadata` reads it, from GTDB's `bac120` (bacterial) and `ar53`
(archaeal) files. `read_gtdb_qc_failed` reads the list of genomes that failed GTDB's
quality checks and were left out. The `gtdb_taxonomy` column is a lineage string, which
[`parse_lineage`](#parse-lineage-strings-parse_lineage) turns into the shared schema's ranks
and [`gtdb_label`](#split-gtdb-labels-gtdb_label-gtdb_species_label) splits further.

GTDB's data are released under the [CC BY-SA 4.0 licence](https://gtdb.ecogenomic.org/licenses).
GTDB asks that work using them cite the papers on its [about page](https://gtdb.ecogenomic.org/about),
and the licence requires that data adapted from them and shared credit GTDB and carry the
same licence.

**Requirements:**

- Requires the `httpfs` extension (automatically loaded) only to download a release or read a URL
- Network access to GTDB (data.gtdb.ecogenomic.org) for a release not yet cached

**Parameters** (named only; pass exactly one of `release` and `source`):

- `release` (VARCHAR): a GTDB release, such as `'232'` or `'214.1'`. A bare number is the release's first, `.0`. Its files are downloaded into a cache when the query runs, and read from there after. Releases from 214.1 serve the files these functions read. Earlier ones ship `.tar.gz` archives: extract the `.tsv` and pass it as `source`.
- `source` (VARCHAR): what to read, as it is, never cached:
    - a `.tsv` or `.tsv.gz` file, local or remote: `http(s)://`, or any scheme a loaded DuckDB file system reads, such as `s3://`. Gzip is told by the `.gz` name, as `read_csv` tells it.
    - a directory holding one release's files, such as a release's cache directory. For `read_gtdb_metadata`, at most one `bac120_metadata_r<N>.tsv[.gz]` and one `ar53_metadata_r<N>.tsv[.gz]` (`ar122_` before release 207), at least one of the two, of the same release. For `read_gtdb_qc_failed`, exactly one `qc_failed_r<N>.tsv[.gz]`. Other files are ignored.
- `refresh` (BOOLEAN, default false): with `release`, download its files again though they are cached. With `source` it is an error.

**Output:**

- `read_gtdb_metadata`: `domain` (VARCHAR), then every column of the file, named and ordered as in its header, all VARCHAR, with GTDB's missing-value marker `none` read as NULL. NCBI's own `na`, which GTDB passes through in some `ncbi_` columns, is kept as written.
    - `domain` is `'Bacteria'` for a `bac120_` file and `'Archaea'` for an `ar53_` or `ar122_` one, matching `parse_lineage`'s domain and GTDB's `d__` names, so the two join.
    - The columns change between releases: release 232 has 113, and 214.1 has 110, without CheckM2's.
    - Cast what you need, for example `TRY_CAST(checkm2_completeness AS DOUBLE)`. GTDB writes booleans as `t` and `f`.
- `read_gtdb_qc_failed`: every column of the file, named as GTDB names them (`"Accession"`, `"NCBI species"`, `"CM1 completeness (%)"`; quote them in SQL), all VARCHAR, values as written (`-`, `s__` and `none` included). Its columns change between releases too: 232 has 26, and 214.1 has 20, before CheckM2.
- In both, an empty field is NULL, and the order of the rows is not promised.

**Linking an NCBI species to its type strain's genome:** `gtdb_type_designation_ncbi_taxa`
is GTDB's designation of the genome against NCBI's taxonomy (`type strain of species`,
`type strain of heterotypic synonym`, `not type material`, ...), not NCBI's own
`ncbi_type_material_designation`, and `ncbi_species_taxid` is the NCBI species the genome
belongs to. Together they take a species' NCBI taxid to the genomes of its type strain, and
so to GTDB's placement of that strain, without matching names. The examples below show the
join, which gives a row for each such genome.

**Behavior:**

- **The cache.** A release's files are kept, compressed as served, at `<cache>/<release>/<file name>`, such as `~/.cache/miint/gtdb/232.0/bac120_metadata_r232.tsv.gz`. `<cache>` is the `miint_gtdb_cache_dir` setting, or `${XDG_CACHE_HOME:-~/.cache}/miint/gtdb` when that is empty (the default). Every file sits in the release's directory, `qc_failed` included, so the directory is a `source` for either function. Only the files a call reads are downloaded: `read_gtdb_qc_failed` does not fetch the metadata.
- **Downloads.** A file is downloaded to a file of its own beside its final name, which is renamed into place once complete. So a file at its final name is complete, and it is trusted: nothing checks it against GTDB again until `refresh := true`. A failed or interrupted download removes its file. A killed process leaves `<name>.<id>.part`, which is never read and can be deleted.
- **Binding reads only header lines**, which name the columns, through DuckDB's file systems: from the file, or from GTDB for a release's file not yet cached and every file with `refresh := true`. For a remote file, httpfs fetches only the start: 64 KB of a plain file, and of a gzip file 16 MiB or the whole file if smaller, the piece DuckDB reads a remote compressed file in. So `DESCRIBE` or `EXPLAIN` of release 232 not yet cached fetches about 23 MB (16 MiB of `bac120`, all 7 MB of `ar53`) and caches nothing; the download happens when the query runs.
- **Each file's header is read again when the query runs.** A file whose header changed after binding, rewritten under a prepared statement, say, fails the query: prepare it again.
- **Rows are read by DuckDB's CSV reader** in GTDB's dialect: tab-separated, with a value holding `"` quoted and the quote doubled. A row with more or fewer fields than the header is an error.
- **Retries.** A download that fails with HTTP 5xx, 429 or 408 is tried again after 1, 2 and 4 s, and DuckDB's own HTTP retries (`http_retries`) run within each attempt. Ctrl-C and `max_execution_time` end a download or a wait ([Requests: waits and where they go](insdc_ncbi.md#requests-waits-and-where-they-go)).

**Settings:**

- `miint_gtdb_url` (default `https://data.gtdb.ecogenomic.org/releases`): where releases are downloaded from, as `<url>/release232/232.0/bac120_metadata_r232.tsv.gz` and `<url>/release232/232.0/auxillary_files/qc_failed_r232.tsv` (GTDB's spelling). A mirror with GTDB's layout works.
- `miint_gtdb_cache_dir` (default empty): where the cache is kept; see above.

**Errors:**

- both or neither of `release` and `source`, a `release` other than a number, or two joined by a dot, each without a leading zero, an empty `source`, or `refresh` with `source`
- an empty `miint_gtdb_url`, or no cache directory: `miint_gtdb_cache_dir` empty with neither `XDG_CACHE_HOME` nor `HOME` set
- a `source` that does not exist, or a directory that does not hold one release's files
- a metadata file named for neither domain
- `bac120` and `ar53` files whose headers differ (one release's never do)
- a header with an empty column name, a name that repeats another ignoring case, a name holding `"`, or, for `read_gtdb_metadata`, a column named `domain`
- a file with no header line, a header line over 1 MiB, or a file named `.gz` that is not valid gzip
- a release GTDB does not serve these files for, which fails with HTTP 404 and the hint to pass the extracted `.tsv` as `source`

**Examples:**
```sql
-- Release 232's genomes, downloaded once (about 300 MB) and read from the cache after
SELECT domain, count(*) FROM read_gtdb_metadata(release := '232') GROUP BY domain;

-- GTDB's representative genomes and their GTDB taxonomy, as the shared lineage schema
SELECT accession, unnest(parse_lineage(gtdb_taxonomy))
FROM read_gtdb_metadata(release := '232')
WHERE gtdb_representative = 't';

-- The genomes of each NCBI species' type strain, for records that carry a species taxid
SELECT r.record_id, m.accession, m.gtdb_taxonomy
FROM records r
JOIN read_gtdb_metadata(release := '232') m
  ON m.ncbi_species_taxid = r.species_taxid::VARCHAR
 AND m.gtdb_type_designation_ncbi_taxa = 'type strain of species';

-- Genomes that failed GTDB's CheckM2 completeness check, and why NCBI excludes them
SELECT "Accession", "GTDB taxonomy", "NCBI exclude from RefSeq"
FROM read_gtdb_qc_failed(release := '232')
WHERE "Failed CM2 completeness" = '1';

-- A release before 214.1: extract the file from GTDB's archive and read it
SELECT count(*) FROM read_gtdb_metadata(source := 'bac120_metadata_r207.tsv');

-- The cache directory is a source too, which reads it without going to GTDB
SELECT count(*) FROM read_gtdb_qc_failed(source := '~/.cache/miint/gtdb/232.0');
```

## Tree decoration (tax2tree)

<!-- BEGIN REFERENCE: tree_decorate -->
### Decorate with a taxonomy

Label a tree's internal nodes with the taxonomy names of the tips below them, as tax2tree's decorate does, and return the tree.

Taxonomy decoration names a tree's clades from its tips' lineages. Each name goes on the node that best holds the tips carrying it, the ranks between a node's names and its named ancestor's are filled from the taxonomy, and the labels are then checked and corrected against the taxonomy. [Pins](#pins), known lineages for listed tips, hold those tips to their lineages. It is tax2tree's `decorate`, with the differences listed below. Read each tip's lineage from the result with [`tree_lineages`](#lineages-from-a-labeled-tree), see what the run passed over or changed with [`tree_decorate_diagnostics`](#decoration-diagnostics), and see the score each name was placed with using [`tree_decorate_scores`](#decoration-scores).

**Function signature**:

`tree_decorate(tree_table, taxonomy_table, pins := NULL, min_count := 2, bad_name_tokens := NULL, recover_polyphyletic := false, correct_binomials := true, unique_names := true)`

```sql
CREATE TABLE backbone AS SELECT * FROM read_newick('backbone.nwk');
CREATE TABLE taxonomy AS
SELECT column0 AS feature_id, unnest(parse_lineage(column1))
FROM read_csv('taxonomy.tsv', delim = '\t', header = false);
SELECT node_index, label FROM tree_decorate('backbone', 'taxonomy') WHERE label IS NOT NULL;
```

#### Decoration parameters

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema (requires `node_index`, `parent_index` and `name`; `branch_length`, `edge_id` optional), with `name` VARCHAR, BIGINT or UUID and an optional `label` (VARCHAR) column (see "Tree tables" under [Newick](reading.md#newick)). A tip's name is its id, matched against the taxonomy's `feature_id`. Internal nodes' names and labels are discarded, and reported.
- `taxonomy_table` (VARCHAR): Name of a table or view with `feature_id` and the [shared lineage schema](#look-up-lineages-online-read_ncbi_lineage)'s eight rank columns (`domain`, `phylum`, `class`, `"order"`, `family`, `genus`, `species`, `strain`), in any order and any case; other columns are ignored. The rank columns are VARCHAR, bare names (`Bacillus`, not `g__Bacillus`), NULL where the lineage stops. [`parse_lineage`](#parse-lineage-strings-parse_lineage) turns lineage strings into these columns, as the example does. A VARCHAR tree takes a `feature_id` of VARCHAR, BIGINT or UUID, matched by its text; a BIGINT or UUID tree takes only its own type. A CTE cannot be named: use a view or a TEMP table (see [passing relations by name](table_of_contents.md#passing-relations-by-name)).
- `pins` (VARCHAR, default NULL): Name of a table or view of known lineages for listed tips, in the taxonomy's schema and under its rules on `feature_id`: each row pins the tip whose name is its `feature_id` to its lineage, which the decorated tree must give that tip; see [Pins](#pins). It cannot be the tree or the taxonomy, nor a CTE. NULL gives no pins.
- `min_count` (INTEGER, default `2`, at least `1`): The fewest of a name's tips a node must hold to be named with it, as tax2tree's `--min-count`. The strain rank always uses 1, so a strain can be named on its tip's [name-holder](phylogeny.md#name-holders).
- `bad_name_tokens` (VARCHAR[], default NULL): A name containing one of these, ignoring ASCII case, is no name: it and every rank below it are dropped from its lineage. NULL gives the default list, tax2tree's eight (`environmental sample`, `uncultured`, `UNNAMEABLE`, `unclassified`, `unidentified`, `cluster`, `isolate`, `environmental samples`), then `incertae sedis` and `incertae_sedis`. A list replaces the defaults, and `[]` turns the rule off. The list is yours to choose: `cluster` and `isolate` also match real names, such as RDP's `Clostridium cluster XIVa`, and drop every rank below them.
- `recover_polyphyletic` (BOOLEAN, default `false`): Let a name take a polyphyletic form of itself (its `_A`, `_B` forms) that a nearby label holds, before correction; see "Recovery". tax2tree's `--recover-polyphyletic`, off there too. It measures paths by `branch_length` only when a name has two or more forms to choose between.
- `correct_binomials` (BOOLEAN, default `true`): Rewrite a species named after another polyphyletic form of its genus to the form its path holds; see "Binomial correction". tax2tree's `--correct-binomials`, which is off by default there.
- `unique_names` (BOOLEAN, default `true`): Number a name that labels several nodes at one rank, so each label names one clade; see "Uniquing". tax2tree numbers names unless given `--no-suffix`.

A NULL parameter takes its default.

#### Decorated tree columns

The tree, every row, by ascending `node_index`: `node_index`, `name` (in the tree's type), `branch_length`, `edge_id` and `parent_index` as they were, `is_tip`, and `label` (VARCHAR) last. A tip keeps its name and has a NULL `label`. An internal node's `name` is `''` in a VARCHAR tree and NULL in a BIGINT or UUID tree, whatever the input held, and its `label` is its decoration, or NULL: its names in rank order, each after its rank's letter and two underscores, joined by `; ` (`c__Bacilli; o__Bacillales; f__Bacillaceae`). The result is a tree like any other, for functions such as [`tree_lineages`](#lineages-from-a-labeled-tree), [`tree_resolve_placement`](phylogeny.md#resolve-placements), [`tree_promote_to_multifurcation`](phylogeny.md#promote-to-multifurcation) and `COPY ... (FORMAT NEWICK)`, which writes each label as its node's name.

#### Decoration stages

The stages, in order:

1. **Cleaning.** Each lineage's names are checked (see [Decoration errors](#decoration-errors)). A name containing a bad-name token is dropped with every rank below it, and a lineage left without a domain or a phylum is dropped whole. A tip whose lineage is dropped, or that has none, is uninformative: it counts toward no name, but still gets the names of the clades it sits in.
2. **Placement.** A node is eligible for a name when it holds at least `min_count` of the name's tips and at least half of them. At each rank, a node picks the one name eligible there, and none when two are (it is not rank-safe at that rank); its picks are a run of ranks without a gap, from its shallowest pick down to the first rank it is not rank-safe at. Each name then goes to the node, among those that picked it, with the best F-measure, F1 = 2c / (total + m): c is the node's informative tips carrying the name, m the node's informative tips and total the tree's informative tips carrying the name. A tie goes to the node with fewer tips, then to the later one in postorder (children by ascending `node_index`). At the strain rank a node is a candidate only when every informative tip below it carries the strain (c = m); the best such candidate takes it, and with none the strain is placed nowhere (see Strains, below). A name placed nowhere is reported (`name_not_placed`).
3. **Backfill.** Each node keeps its deepest placed name and takes the ranks from there up to its nearest named ancestor's rank from the taxonomy: a node named at genus below one named at order gets the family too. A node with no named ancestor, the root included, takes every rank up to the domain. A node placed at a rank its named ancestor already reaches past (an inversion) keeps its name, and is reported (`inverted_rank_backfill`).
4. **Pin injection** (with `pins`). A pinned tip's parent takes the pin's names below the deepest name on the tip's path, when the path, the parent's other tips and the labels below it agree with them; see [Pins](#pins).
5. **Promotion.** A name moves up to the highest node whose named descendants all agree on it: when every nearest named descendant of a node holds the same shallowest name, the node takes it and they lose it. A name and its own polyphyletic form count as agreeing, and the form is kept: `g__Bacillus` and `g__Bacillus_A` give `g__Bacillus_A`. A node takes a name only when it is deeper than every rank the node's path from the root already holds, so a label never names a rank twice or out of order. A strain never moves.
6. **Recovery** (with `recover_polyphyletic := true`). A name takes a polyphyletic form of itself that a nearby label holds: `f__Bacillaceae` beside a clade labeled `f__Bacillaceae_G` becomes `f__Bacillaceae_G`. The labels looked at are the nearest labeled descendants of the node's nearest labeled ancestor (of the root when it has none), outside the node's own clade. With two or more different forms there, the name takes the one on the nearest node by path length (the sum of `branch_length` on the path), then the first by name. The root never changes, and a strain is never renamed. Each change is reported (`name_recovered`).
7. **Correction.** Each label is checked against the taxonomy, from the root down, the root included: at each rank from the domain to the label's deepest, the node's path from the root (its own label included, labels removed above it left out) must hold the name the taxonomy's lineage of the label's deepest name holds, polyphyletic suffixes aside. A label that fails is removed whole, its agreeing names too, since the conflict usually means a name was paired with the wrong ones. A conflict is a different name, no name, or the rank held twice. A removal can leave a label below it without a name its path needs, and that label goes too. Each removal is reported (`label_removed`).
8. **Binomial correction** (with `correct_binomials := true`). A species named after another polyphyletic form of its genus takes the form its path holds: `s__Bacillus cereus` below `g__Bacillus_A` becomes `s__Bacillus_A cereus`. The genus is the nearest on the node's path, its own label included. It must have a letters suffix, and its base must equal the base of the species' genus part exactly, so `s__Bacillus_B cereus` becomes `s__Bacillus_A cereus` too, and `s__Priestia megaterium` is left alone. A species with no space is left alone. Each rewrite is reported (`binomial_corrected`).
9. **Uniquing** (with `unique_names := true`). A name a label holds at one rank on two or more nodes is numbered on each, `_1`, `_2`, ..., in preorder (children by ascending `node_index`), skipping a number whose name the taxonomy, the pins or a label already holds at that rank. Each numbered name is reported (`name_made_unique`).
10. **The pin check** (with `pins`). Each pinned tip's lineage must hold its pin; see [Pins](#pins).

#### Pins

A pin holds a listed tip to a known lineage, such as a type strain's: the decorated tree must give that tip the pin's names, from the domain to the pin's deepest rank. Pins are tax2tree's secondary taxonomy, with the differences listed below. They are cleaned as the taxonomy is, and a pin cut short, emptied or on no tip is reported (`pin_truncated`, `pin_wiped`, `pin_without_tip`). They count toward no placement, so a pinned tip counts by its taxonomy row, if it has one.

**The form rule.** A name holds a pinned one when it is the pinned name, or that name with a polyphyletic suffix of capital letters: `g__Bacillus_A` holds a pin of `g__Bacillus`. It runs one way: neither `g__Bacillus` nor `g__Bacillus_B` holds a pin of `g__Bacillus_A`. A species compares its genus part so and the rest of its name exactly: `s__Bacillus_A cereus` holds `s__Bacillus cereus`, and `s__Bacillus cereus_A` does not. A number uniquing added is taken off first, so `p__Bacillota_2` holds `p__Bacillota`.

**Compatibility.** The taxonomy and the pins form one hierarchy, which correction judges labels against. A name the taxonomy has sits under the same parent in the pins, and a pinned id's taxonomy row holds, by the form rule, the pin's name at each rank both name, whether or not the id is a tip of this tree; otherwise it is an error before decorating, which lists the first 10 conflicts. These queries list every one, reading names as given rather than cleaned, so a lineage a bad-name token cuts short can add rows. The first gives each row of a name under two parents; the second, each rank at which a pinned id's row does not hold its pin (the error names only the first), matching ids by their text, as decoration does.

```sql
CREATE VIEW taxonomy_and_pins AS
SELECT 'taxonomy ' || feature_id AS feature_id, * EXCLUDE (feature_id) FROM taxonomy
UNION ALL BY NAME
SELECT 'pins ' || feature_id AS feature_id, * EXCLUDE (feature_id) FROM pins;
SELECT * FROM taxonomy_violations('taxonomy_and_pins');

CREATE MACRO holds_pin(name, pinned) AS name = pinned OR regexp_replace(name, '_[A-Z]+$', '') = pinned;
WITH t AS (UNPIVOT taxonomy ON domain, phylum, class, "order", family, genus, species, strain INTO NAME rank VALUE name),
     p AS (UNPIVOT pins ON domain, phylum, class, "order", family, genus, species, strain INTO NAME rank VALUE pinned)
SELECT p.feature_id, p.rank, pinned, name
FROM p JOIN t ON p.feature_id::VARCHAR = t.feature_id::VARCHAR AND p.rank = t.rank
WHERE NOT CASE WHEN p.rank = 'species'
               THEN holds_pin(split_part(name, ' ', 1), split_part(pinned, ' ', 1))
                    AND regexp_extract(name, ' .*') = regexp_extract(pinned, ' .*')
               ELSE holds_pin(name, pinned) END;
```

**Injection.** After backfill, tip by tip in ascending `node_index`, the pin's names below the deepest rank the tip's path holds (the anchor) go on the label of the tip's parent, since a tip's name is its id. They go on only when:

- the path holds, at every rank from the domain to the anchor, a name that holds the pin's;
- every other tip below the parent agrees with them: a pinned tip's pin names each of them, and an unpinned tip's taxonomy row names nothing at their ranks or a name that holds them, except that an informative row naming no strain disagrees with a strain (a tip with no row, or with an uninformative one, never disagrees);
- no labeled node below the parent would lose a name: it may hold the very names, which correction removes as a rank's second holder, but no other, a form of them included, and, if it holds one of them, no name deeper than the pin's.

A tip with no name on its path gets its whole pin. The parent's other tips take the names too, and one that names otherwise stops the pin, so a pin only its tip should carry, such as a strain, needs a parent of its own: insert [name-holders](phylogeny.md#name-holders) first. Each pin reads the labels as the pins before it left them.

**The pin check.** After the last stage, each pinned tip's lineage must hold its pin at every rank from the domain to the pin's deepest; the ranks below are free, so a strain under a pinned species passes. A pin can fail because it was not injected, because correction removed a label on its path, because recovery renamed a name on it, or because promotion merged a pinned species with a form of its epithet (`s__G1 bar` and `s__G1 bar_A` give `s__G1 bar_A`), as tax2tree's does. `tree_decorate` and `tree_decorate_scores` then fail, giving the count and the call that lists each pin not held, with every parameter not at its default: `tree_decorate: 1 of 5 pins not held (tree_decorate_diagnostics('backbone', 'taxonomy', pins := 'pins') lists each, kind 'pin_not_held')`. [`tree_decorate_diagnostics`](#decoration-diagnostics) does not fail: it gives the reason for each pin not held, and the forms of each pin held as a form.

#### Decoration notes

**Why recovery is off by default.** A polyphyletic form is often a different taxon. In GTDB, `Bacillus_A` is a genus of its own, and recovery would rename a clade of *Bacillus* genomes beside it as `g__Bacillus_A`. A form in another order or class then fails correction, and its label is removed, with every label below that relied on its ranks. Turn it on for a taxonomy whose suffixed forms are parts of one taxon.

**Polyphyletic suffixes.** Decoration reads one suffix at the end of a name. Promotion, recovery and binomial correction read `_` and capital letters (`_A`, `_AB`); correction reads capitals and digits (`_A`, `_7`), as tax2tree does, so SILVA's `Prevotella_7` and `Prevotella_9` are one taxon to correction. `g__Candidatus_Foo` has no suffix. [`gtdb_label`](#split-gtdb-labels-gtdb_label-gtdb_species_label) reads GTDB's suffix from the first underscore instead: it splits `Foo_A_1` into `Foo` and `A_1`, where correction takes one suffix off and compares `Foo_A`.

**A genus merged with its own form.** Promotion's merge (stage 5) is tax2tree's, and it can put `g__Bacillus_A` over *B. subtilis* genomes whose genus is `Bacillus`; binomial correction then names them `s__Bacillus_A subtilis`. `tree_decorate_diagnostics` reports each rewrite.

**Strains.** A strain names one genome or a few, so decoration gives it only to a clade whose informative tips all carry it: placement takes only such a node, promotion never moves a strain, recovery never renames one, and a strain pin is not injected over an informative tip without it. A tip below such a node with no informative row emits the strain too, as it emits every name there. A name-holder is the only node whose clade is one genome, so decorating down to strains needs them: insert name-holders first with [`tree_insert_name_holders`](phylogeny.md#name-holders). Without them, a strain whose informative tips are not a clade of their own is placed nowhere, and `tree_decorate_diagnostics` reports it (`name_not_placed`, `no clade of its own`).

**Where it fits.** Decoration is the third step of decorating a tree with placements (see [Name-holders](phylogeny.md#name-holders), "Where it fits"). Run on its own, it needs only the tree and the taxonomy.

#### Differences from tax2tree

- A name with a bad-name token drops every rank below it too, so a lineage never has a gap; tax2tree drops only that rank, and its correction then either fails on the empty rank (`o__`) or removes the valid labels below it, depending on the order of the rows. `incertae sedis` is a bad name by default, and the list is a parameter.
- A taxonomy with a gap, a name under two parents, a repeated `feature_id` or a value that is not a bare name is an error naming [`taxonomy_violations`](#check-a-taxonomy-taxonomy_violations), which lists every problem; tax2tree backfills such a name with one of its parents, which one depending on the order of the rows.
- F-measures are compared exactly; tax2tree compares floating-point values, which can split an exact tie.
- The strain rank uses `min_count` 1, and a strain goes only to a node whose informative tips all carry it, is never promoted and is never recovered; tax2tree has no strain rank of its own.
- A node with no named ancestor, the root included, takes every rank up to the domain; tax2tree leaves it only its deepest name, which its correction then removes unless the node is the root or the name a domain.
- A node at an inverted rank keeps its name through backfill, reported as `inverted_rank_backfill`, and correction then usually removes it, the path above already holding that rank; tax2tree clears it at backfill, unless the name is a domain.
- Promotion merges a name only with its own forms (`Baci` and `Bacillus_A` are two names), and never puts a name above a deeper one on the path; tax2tree matches names by substring, and can write a label out of rank order (`g__Y; d__Z`).
- Recovery never changes the root, measures paths only to choose between two or more different forms, and a missing length on such a path is an error; tax2tree fails on a root holding a name with a form elsewhere, measures every candidate, and reads a missing length as 0.
- Correction compares rank by rank, the root's label included, against the path as corrected above the node, and counts a missing name or a rank held twice as a conflict; tax2tree compares by position and leaves out the root's label, which deletes valid labels on any path that does not start at the domain, and compares every node with the paths as they were before any removal, so a label can survive below a removed one and its tips get a lineage with a gap.
- A suffix is read at the end of a name only, and every name parses: `g__Candidatus_Foo` has none, and `g__[Eubacterium]` is a name; tax2tree's correction cuts a name at its first underscore and fails on one it cannot read when the node's path differs from the taxonomy's, and its promotion, recovery and binomial correction read a suffix wherever an underscore is followed by a capital, so to them `g__Candidatus_Foo` is a form of `g__Candidatus`.
- Binomial correction runs before uniquing, reads the genus on the node's own label too, compares bases exactly, skips a species with no space and includes the root; tax2tree numbers first (so a number can land inside a binomial, `s__Bacillus_A_12 subtilis`), reads ancestors only, matches bases by substring, fails on a species with no space, and on one such as `s__Candidatus bar` below `g__Candidatus_Foo`. It is on by default here.
- Uniquing numbers 1, 2, ... in preorder and skips a number that would make a name already used; tax2tree appends each node's id, which depends on how the tree is numbered.
- Each tip's lineage has NULL where no label names a rank; tax2tree writes the rank's bare prefix, such as `s__`. See [`tree_lineages`](#lineages-from-a-labeled-tree).
- A pin binds every rank from the domain to its deepest, so one that disagrees with the path at or above its anchor is not injected, and is not held; tax2tree injects the ranks below the anchor without comparing those above.
- Pins must be compatible with the taxonomy, and each pinned id's taxonomy row with its pin; tax2tree accepts any secondary taxonomy.
- Correction judges a label whose deepest name only a pin gives against the hierarchy the taxonomy and the pins form; tax2tree's correction skips such a label.
- Injection fills the ranks below the anchor down to the pin's deepest, whatever the anchor's rank, so a strain pin under a species adds the strain; tax2tree's pins stop at the species (a pin with a strain fails to load), and it skips a tip whose path already ends in a species.
- A tip with no name on its path gets its whole pin; tax2tree skips it.
- Every other tip below the parent must agree with the names injected, pinned or not, and no label below the parent may lose a name; tax2tree refuses only a parent whose pinned tips have more than one deepest name, and reads no taxonomy row and no label below.
- Each pin is checked after the last stage, and one not held is an error, or a `pin_not_held` row; tax2tree checks none.

#### Decoration examples

```sql
-- Decorate, then read each tip's lineage.
CREATE TABLE decorated AS SELECT * FROM tree_decorate('backbone', 'taxonomy');
SELECT * FROM tree_lineages('decorated');

-- Hold the listed tips to their known lineages.
SELECT * FROM tree_decorate('backbone', 'taxonomy', pins := 'pins');

-- A taxonomy whose suffixed forms are parts of one taxon: recover them.
SELECT * FROM tree_decorate('backbone', 'taxonomy', recover_polyphyletic := true);

-- Keep the names as the taxonomy gives them: no binomial rewrite, no numbers.
SELECT * FROM tree_decorate('backbone', 'taxonomy', correct_binomials := false, unique_names := false);

-- Write the decorated tree out; each label becomes its node's name.
COPY (SELECT * FROM tree_decorate('backbone', 'taxonomy')) TO 'decorated.nwk' (FORMAT NEWICK);
```

#### Decoration errors

- `tree_table` or `taxonomy_table` is NULL; any of the three relations does not exist or names a common table expression; `taxonomy_table` or `pins` is the tree, or `pins` is the taxonomy.
- `tree_table` is missing the required `node_index`, `parent_index` or `name` column; its `name` is not VARCHAR, BIGINT or UUID, or its `label` is not VARCHAR.
- `taxonomy_table` or `pins` is missing `feature_id` or a rank column; `feature_id` is not VARCHAR, BIGINT or UUID, or a rank column is not VARCHAR; a BIGINT or UUID tree's `feature_id` is of another type.
- A column of any of them has changed type since the query was planned (a view under a prepared statement), when it is read.
- The tree has no rows, or its rows are not one rooted tree (two roots, a parent that is no row's `node_index`, a cycle, a NULL `node_index`).
- A tip has a NULL or empty name, or a tip name is on two tips.
- A taxonomy row has a NULL `feature_id`. The taxonomy has problems: an empty `feature_id` or one on two rows, a value that is empty, has whitespace at either end, starts with a rank prefix such as `p__` or contains `;`, a NULL rank above a set one, or a name under two parents. The error lists the first 10 and names `taxonomy_violations`, which returns every one.
- A pin has a NULL `feature_id` or every rank NULL. The pins have problems, as the taxonomy can, and the error names `taxonomy_violations` over them. The taxonomy and the pins conflict (see "Compatibility" under [Pins](#pins)).
- With `pins`, a pin is not held, in `tree_decorate` and `tree_decorate_scores`.
- `min_count` is below 1; a bad-name token is NULL or empty; a parameter is not of its type.
- With `recover_polyphyletic := true`, a path recovery measures to choose between two or more forms has an edge whose `branch_length` is NULL, NaN or infinite, or the tree has no `branch_length` column to measure it with. The error names the node, the name, its forms and the node whose edge has no length.
<!-- END REFERENCE: tree_decorate -->

<!-- BEGIN REFERENCE: tree_decorate_diagnostics -->
### Decoration diagnostics

What decorating a tree with a taxonomy passed over or changed, one row per event: lineages cut, ids on one side only, names placed nowhere, labels removed, names renamed, pins not held.

Decoration passes over parts of its inputs without an error: a lineage cut short by a bad name, a tip with no taxonomy, a name no clade holds. Its later stages change names: a label the taxonomy contradicts is removed, and names are recovered, rewritten or numbered. With [pins](#pins), a pin can be held as a form of its names, or not held. This function runs the same decoration as [`tree_decorate`](#decorate-with-a-taxonomy), with the same parameters, and returns each such event as a row instead of the tree. Given the same relations and parameters, it reports the run `tree_decorate` makes, and fails where decorating fails, except on a pin not held, which it reports. It reads the tree's `branch_length` and `edge_id` only with `recover_polyphyletic := true`, so without it a value in either that `tree_decorate` cannot read is an error there alone.

**Function signature**:

`tree_decorate_diagnostics(tree_table, taxonomy_table, pins := NULL, min_count := 2, bad_name_tokens := NULL, recover_polyphyletic := false, correct_binomials := true, unique_names := true)`

```sql
SELECT kind, count(*) FROM tree_decorate_diagnostics('backbone', 'taxonomy') GROUP BY kind;
```

**Parameters:** As [`tree_decorate`](#decorate-with-a-taxonomy)'s.

**Output schema:** One row per event: `kind` (VARCHAR), `rank` (VARCHAR), `name` (VARCHAR), `node_index` (BIGINT), `feature_id` (the tree's `name` type) and `detail` (VARCHAR). A column a kind does not use is NULL. `rank` holds the rank's column name in the shared lineage schema (`genus`), and `name` a bare name (`Bacillus`). Rows come by kind, in the table's order, and within a kind in the order the events arise, by node for the kinds that name one and by pin, in the pins' order, for the pin kinds.

| `kind` | One row per | Columns used | `detail` |
|---|---|---|---|
| `lineage_truncated` | lineage a bad-name token cut short | `feature_id`, `rank` (the first rank dropped) | the token, as given in the list |
| `lineage_wiped` | lineage left without a domain or a phylum, so its tip is uninformative | `feature_id` | |
| `taxonomy_without_tip` | taxonomy row whose `feature_id` is no tip's name | `feature_id` | |
| `tip_without_taxonomy` | tip with no taxonomy row | `feature_id` | |
| `internal_label_discarded` | non-empty internal `name`, and non-empty `label`, the input held | `node_index` | the text |
| `name_not_placed` | name no node was given | `rank`, `name` | `never eligible` (no node holds enough of its tips), `never rank-safe` (wherever it is eligible, another name of its rank is too), `blocked by contiguity` (rank-safe where eligible, but the node's run of ranks ended above it), or `no clade of its own` (a strain, and each node that picked it holds an informative tip without it) |
| `inverted_rank_backfill` | node placed at a rank its named ancestor already reaches past | `node_index`, `rank`, `name` (the node's own) | the ancestor's node and deepest rank: `its nearest named ancestor, node 6, is named at order` |
| `name_recovered` | name recovery replaced | `node_index`, `rank`, `name` (the new name) | the old name |
| `label_removed` | label correction removed | `node_index`, `rank` (the first rank the path disagrees at), `name` (the label's deepest name) | the label, then the conflict: `c__C2: P2 expected, P1 at node 6` (a different name), `g__G1: O1 expected, none on the path` (no name), or `c__C2: already held, C1 at node 6` (the rank held twice) |
| `binomial_corrected` | species binomial correction rewrote | `node_index`, `rank` (`species`), `name` (the new name) | the old name |
| `name_made_unique` | name uniquing numbered | `node_index`, `rank`, `name` (the numbered name, `Bacillaceae_G_1`) | the name it came from |
| `pin_truncated` | pin a bad-name token cut short | `feature_id`, `rank` (the first rank dropped) | the token, as given in the list |
| `pin_wiped` | pin left without a domain or a phylum, so it pins nothing | `feature_id` | |
| `pin_without_tip` | pin whose `feature_id` is no tip's name | `feature_id` | |
| `pin_not_held` | pin its tip's lineage does not hold | `feature_id`, `rank` (the first rank the pin and the lineage differ at), `name` (the pin's name there), `node_index` (as the reason says, or NULL) | the reason, then the pin and the lineage emitted: `not injected: the path names p__Bacillota at node 12; pin: d__Bacteria; p__Pseudomonadota; emitted: d__Bacteria; p__Bacillota; c__Clostridia; …` |
| `pin_held_as_form` | pin its tip's lineage holds, with a polyphyletic form of its name at one rank or more | `feature_id`, `rank` and `name` (the first form's rank, and the pin's name there), `node_index` (the node giving the form) | the forms, as the output names them (a number uniquing added included): `g__Bacillus_A; s__Bacillus_A cereus` |

Every node is named by its `node_index`, in `node_index` and in `detail`, and a tip in `detail` by its name. A pin held as written has no row. In `pin_not_held`'s `detail`, the pin is as cleaning left it, the lineage as `tree_decorate` emits it (numbers included, `none` for no name), and the reason is one of:

- `not injected: the path names g__Bar at node 6`: the path disagrees with the pin at or above its anchor; `node_index` is that node.
- `not injected: the parent holds tips of other names, first T5 at species; insert name-holders`: another tip below the parent names otherwise, at the strain rank a tip whose row names no strain included; `node_index` is the parent.
- `not injected: node 3 below the parent would lose g__Bacillus_A`: a label below the parent names otherwise; `node_index` is that node.
- `not injected: the tip is the root`; `node_index` is NULL.
- `correction removed node 6's label, ` then `label_removed`'s detail: a label on the path was removed; `node_index` is that node.
- `recovery renamed s__G1 bar to s__G1 bar_A at node 2`; `node_index` is that node.
- `the output names s__G1 bar_A where the pin names s__G1 bar`: no stage records the change, as when promotion merges a pinned species with a form of its epithet; `node_index` is the node the lineage takes the name from.

The reasons `the path names …` and `… below the parent would lose …` describe the labels when injection ran, after backfill and before promotion, which can move the name they give, so the output may not show it at that node.

**Examples:**
```sql
-- The labels correction removed, and why.
SELECT node_index, rank, name, detail
FROM tree_decorate_diagnostics('backbone', 'taxonomy')
WHERE kind = 'label_removed';

-- What recovery would change on this taxonomy, before turning it on.
SELECT node_index, rank, detail AS old_name, name AS new_name
FROM tree_decorate_diagnostics('backbone', 'taxonomy', recover_polyphyletic := true)
WHERE kind = 'name_recovered';

-- The tips without a taxonomy row, as their ids.
SELECT feature_id FROM tree_decorate_diagnostics('backbone', 'taxonomy') WHERE kind = 'tip_without_taxonomy';

-- The pin rows, as a TSV for a curator.
COPY (SELECT * FROM tree_decorate_diagnostics('backbone', 'taxonomy', pins := 'pins') WHERE kind LIKE 'pin_%')
TO 'pins.tsv' (FORMAT csv, DELIMITER E'\t', HEADER);
```

**Error conditions:** As [`tree_decorate`](#decoration-errors)'s, except a pin not held. A taxonomy with problems is an error here too: [`taxonomy_violations`](#check-a-taxonomy-taxonomy_violations) returns them as rows.
<!-- END REFERENCE: tree_decorate_diagnostics -->

<!-- BEGIN REFERENCE: tree_decorate_scores -->
### Decoration scores

The node each taxonomy name was placed on when decorating a tree, with its F-measure and the counts behind it.

Placement puts each name on the node with the best F-measure among those that can take it (see [Decoration stages](#decoration-stages)). This function runs the same decoration as [`tree_decorate`](#decorate-with-a-taxonomy), with the same parameters, and returns each placed name with its score and the counts behind it: what tax2tree writes to its `-fmeasures` file, which holds each name's score alone. A score near 1 means the node holds nearly all of the name's tips and few others.

**Function signature**:

`tree_decorate_scores(tree_table, taxonomy_table, pins := NULL, min_count := 2, bad_name_tokens := NULL, recover_polyphyletic := false, correct_binomials := true, unique_names := true)`

```sql
SELECT rank, name, node_index, f1 FROM tree_decorate_scores('backbone', 'taxonomy') WHERE f1 < 0.9;
```

**Parameters:** As [`tree_decorate`](#decorate-with-a-taxonomy)'s. Only the parameters that act before placement, `min_count` and `bad_name_tokens`, change the scores; those that act after it leave them as they are, but are taken, and checked, as `tree_decorate` takes them. A pin not held is an error here too.

**Output schema:** One row per placed name, by rank, then in the order the taxonomy first gives each name:

- `rank` (VARCHAR): the rank's column name in the shared lineage schema (`genus`).
- `name` (VARCHAR): the bare name.
- `node_index` (BIGINT): the node the name was placed on.
- `f1` (DOUBLE): 2 · `clade_count` / (`total` + `informative_tip_count`).
- `clade_count` (BIGINT): the node's informative tips carrying the name.
- `informative_tip_count` (BIGINT): the node's informative tips.
- `total` (BIGINT): the tree's informative tips carrying the name.

The node is placement's. The later stages can move a name (promotion takes it up to an ancestor), remove it (correction) or rename it (recovery, binomial correction, uniquing), so read the final labels from `tree_decorate`, and the changes from [`tree_decorate_diagnostics`](#decoration-diagnostics). A name placed nowhere has no row; `tree_decorate_diagnostics` reports it.

**Examples:**
```sql
-- The genera placed on a node that holds other genomes too.
SELECT name, node_index, clade_count, informative_tip_count
FROM tree_decorate_scores('backbone', 'taxonomy')
WHERE rank = 'genus' AND clade_count < informative_tip_count;
```

**Error conditions:** As [`tree_decorate`](#decoration-errors)'s.
<!-- END REFERENCE: tree_decorate_scores -->

<!-- BEGIN REFERENCE: tree_lineages -->
### Lineages from a labeled tree

Each tip's lineage, in the shared lineage schema's eight rank columns, read from the taxonomy labels on the internal nodes above it.

A decorated tree carries its taxonomy as labels on internal nodes (`f__Bacillaceae; g__Bacillus`), and each tip's lineage is every name on its path from the root. This function reads those labels and returns one lineage per tip, in the [shared lineage schema](#look-up-lineages-online-read_ncbi_lineage), so it can be joined, written or checked as any taxonomy can. It reads any labeled tree, such as [`tree_decorate`](#decorate-with-a-taxonomy)'s output, a tree after [`tree_resolve_placement`](phylogeny.md#resolve-placements) and [`tree_promote_to_multifurcation`](phylogeny.md#promote-to-multifurcation), and a tree labeled by another tool, such as tax2tree, read with [`read_newick`](reading.md#newick). It takes no taxonomy: a lineage has only the names its path's labels give.

**Function signature**:

`tree_lineages(tree_table, allow_repeated_ranks := false)`

```sql
CREATE TABLE decorated AS SELECT * FROM tree_decorate('backbone', 'taxonomy');
SELECT * FROM tree_lineages('decorated');
```

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema (requires `node_index`, `parent_index` and `name`), with `name` VARCHAR, BIGINT or UUID and an optional `label` (VARCHAR) column (see "Tree tables" under [Newick](reading.md#newick)). A tip's name is its id. An internal node's label is read from `label` when the tree has that column, and otherwise from a VARCHAR tree's `name`, which is where `read_newick` puts it; a BIGINT or UUID tree without `label` has no labels. A tip's label is never read.
- `allow_repeated_ranks` (BOOLEAN, default `false`): When a rank is named twice on a tip's path, take the shallower name, as tax2tree does, instead of failing. NULL is the default.

**Output schema:** One row per tip, by ascending `node_index`: `feature_id` (the tree's `name` type, the tip's name), then `domain`, `phylum`, `class`, `"order"`, `family`, `genus`, `species` and `strain` (VARCHAR): the bare name some label on the tip's path gives at that rank, NULL where none does.

**Labels.** A label is components separated by `;`, each trimmed of whitespace and written as a rank's letter, two underscores and a name: `d`, `p`, `c`, `o`, `f`, `g`, `s` and `t`, or `k` for the domain, as trees labeled with kingdoms have it. Components are read by their letter, so their order does not matter. The ranks a label names are contiguous, as decoration writes them: a component with an empty name (`s__`) is no name when the label names no deeper rank, as in Greengenes' `g__; s__`, and a gap otherwise. An empty or NULL label is no label.

**A rank named twice.** Decoration never names a rank twice on a path, but another tool's labels can, and which name the tips below belong to is then a guess. So it is an error, even when the two names are equal, unless `allow_repeated_ranks := true`.

**Examples:**
```sql
-- A tree labeled by tax2tree, read from its Newick file.
CREATE TABLE labeled AS SELECT * FROM read_newick('tax2tree_decorated.nwk');
SELECT * FROM tree_lineages('labeled');

-- Keep the lineages as a taxonomy, which tree_decorate and taxonomy_violations take.
COPY (SELECT * FROM tree_lineages('decorated')) TO 'lineages.parquet';
```

**Error conditions:**

- `tree_table` is NULL, does not exist, or names a common table expression.
- `tree_table` is missing the required `node_index`, `parent_index` or `name` column; its `name` is not VARCHAR, BIGINT or UUID, or its `label` is not VARCHAR; or either has changed type since the query was planned (a view under a prepared statement), when the tree is read.
- The tree has no rows, or its rows are not one rooted tree (two roots, a parent that is no row's `node_index`, a cycle, a NULL `node_index`).
- A tip has a NULL or empty name, or a tip name is on two tips.
- An internal node's label cannot be read: a component that is not a rank letter, two underscores and a name (a support value such as `95`), an unknown letter, a name starting with whitespace or with a rank prefix of its own (`c__c__A`), a rank given twice in one label, or a gap (`p__P; o__O`, `p__P; c__; o__O`). The error names the node and the label.
- A rank is named twice on a tip's path, unless `allow_repeated_ranks := true`. The error names the tip, the rank, and both names and their nodes.
<!-- END REFERENCE: tree_lineages -->
