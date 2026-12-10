### Decorate with a taxonomy

<!-- manual:url /taxonomy/#decorate-with-a-taxonomy -->
<!-- manual:description -->
Label a tree's internal nodes with the taxonomy names of the tips below them, as tax2tree's decorate does, and return the tree.

Taxonomy decoration names a tree's clades from its tips' lineages. Each name goes on the node that best holds the tips carrying it, the ranks between a node's names and its named ancestor's are filled from the taxonomy, and the labels are then checked and corrected against the taxonomy. It is tax2tree's `decorate`, with the differences listed below. Read each tip's lineage from the result with [`tree_lineages`](#lineages-from-a-labeled-tree), see what the run passed over or changed with [`tree_decorate_diagnostics`](#decoration-diagnostics), and see the score each name was placed with using [`tree_decorate_scores`](#decoration-scores).

**Function signature**:

`tree_decorate(tree_table, taxonomy_table, min_count := 2, bad_name_tokens := NULL, recover_polyphyletic := false, correct_binomials := true, unique_names := true)`

<!-- manual:example -->
```sql
CREATE TABLE backbone AS SELECT * FROM read_newick('backbone.nwk');
CREATE TABLE taxonomy AS
SELECT column0 AS feature_id, unnest(parse_lineage(column1))
FROM read_csv('taxonomy.tsv', delim = '\t', header = false);
SELECT node_index, label FROM tree_decorate('backbone', 'taxonomy') WHERE label IS NOT NULL;
```

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema (requires `node_index`, `parent_index` and `name`; `branch_length`, `edge_id` optional), with `name` VARCHAR, BIGINT or UUID and an optional `label` (VARCHAR) column (see "Tree tables" under [Newick](reading.md#newick)). A tip's name is its id, matched against the taxonomy's `feature_id`. Internal nodes' names and labels are discarded, and reported.
- `taxonomy_table` (VARCHAR): Name of a table or view with `feature_id` and the [shared lineage schema](#look-up-lineages-online-read_ncbi_lineage)'s eight rank columns (`domain`, `phylum`, `class`, `"order"`, `family`, `genus`, `species`, `strain`), in any order and any case; other columns are ignored. The rank columns are VARCHAR, bare names (`Bacillus`, not `g__Bacillus`), NULL where the lineage stops. [`parse_lineage`](#parse-lineage-strings-parse_lineage) turns lineage strings into these columns, as the example does. A VARCHAR tree takes a `feature_id` of VARCHAR, BIGINT or UUID, matched by its text; a BIGINT or UUID tree takes only its own type. A CTE cannot be named: use a view or a TEMP table (see [passing relations by name](table_of_contents.md#passing-relations-by-name)).
- `min_count` (INTEGER, default `2`, at least `1`): The fewest of a name's tips a node must hold to be named with it, as tax2tree's `--min-count`. The strain rank always uses 1, so a strain can be named on its tip's [name-holder](phylogeny.md#name-holders).
- `bad_name_tokens` (VARCHAR[], default NULL): A name containing one of these, ignoring ASCII case, is no name: it and every rank below it are dropped from its lineage. NULL gives the default list, tax2tree's eight (`environmental sample`, `uncultured`, `UNNAMEABLE`, `unclassified`, `unidentified`, `cluster`, `isolate`, `environmental samples`), then `incertae sedis` and `incertae_sedis`. A list replaces the defaults, and `[]` turns the rule off. The list is yours to choose: `cluster` and `isolate` also match real names, such as RDP's `Clostridium cluster XIVa`, and drop every rank below them.
- `recover_polyphyletic` (BOOLEAN, default `false`): Let a name take a polyphyletic form of itself (its `_A`, `_B` forms) that a nearby label holds, before correction; see "Recovery". tax2tree's `--recover-polyphyletic`, off there too. It measures paths by `branch_length` only when a name has two or more forms to choose between.
- `correct_binomials` (BOOLEAN, default `true`): Rewrite a species named after another polyphyletic form of its genus to the form its path holds; see "Binomial correction". tax2tree's `--correct-binomials`, which is off by default there.
- `unique_names` (BOOLEAN, default `true`): Number a name that labels several nodes at one rank, so each label names one clade; see "Uniquing". tax2tree numbers names unless given `--no-suffix`.

A NULL parameter takes its default.

**Output schema:** The tree, every row, by ascending `node_index`: `node_index`, `name` (in the tree's type), `branch_length`, `edge_id` and `parent_index` as they were, `is_tip`, and `label` (VARCHAR) last. A tip keeps its name and has a NULL `label`. An internal node's `name` is `''` in a VARCHAR tree and NULL in a BIGINT or UUID tree, whatever the input held, and its `label` is its decoration, or NULL: its names in rank order, each after its rank's letter and two underscores, joined by `; ` (`c__Bacilli; o__Bacillales; f__Bacillaceae`). The result is a tree like any other, for functions such as [`tree_lineages`](#lineages-from-a-labeled-tree), [`tree_resolve_placement`](phylogeny.md#resolve-placements), [`tree_promote_to_multifurcation`](phylogeny.md#promote-to-multifurcation) and `COPY ... (FORMAT NEWICK)`, which writes each label as its node's name.

**The stages, in order:**

1. **Cleaning.** Each lineage's names are checked (see "Error conditions"). A name containing a bad-name token is dropped with every rank below it, and a lineage left without a domain or a phylum is dropped whole. A tip whose lineage is dropped, or that has none, is uninformative: it counts toward no name, but still gets the names of the clades it sits in.
2. **Placement.** A node is eligible for a name when it holds at least `min_count` of the name's tips and at least half of them. At each rank, a node picks the one name eligible there, and none when two are (it is not rank-safe at that rank); its picks are a run of ranks without a gap, from its shallowest pick down to the first rank it is not rank-safe at. Each name then goes to the node, among those that picked it, with the best F-measure, F1 = 2c / (total + m): c is the node's informative tips carrying the name, m the node's informative tips and total the tree's informative tips carrying the name. A tie goes to the node with fewer tips, then to the later one in postorder (children by ascending `node_index`). A name placed nowhere is reported (`name_not_placed`).
3. **Backfill.** Each node keeps its deepest placed name and takes the ranks from there up to its nearest named ancestor's rank from the taxonomy: a node named at genus below one named at order gets the family too. A node with no named ancestor, the root included, takes every rank up to the domain. A node placed at a rank its named ancestor already reaches past (an inversion) keeps its name, and is reported (`inverted_rank_backfill`).
4. **Promotion.** A name moves up to the highest node whose named descendants all agree on it: when every nearest named descendant of a node holds the same shallowest name, the node takes it and they lose it. A name and its own polyphyletic form count as agreeing, and the form is kept: `g__Bacillus` and `g__Bacillus_A` give `g__Bacillus_A`. A node takes a name only when it is deeper than every rank the node's path from the root already holds, so a label never names a rank twice or out of order.
5. **Recovery** (with `recover_polyphyletic := true`). A name takes a polyphyletic form of itself that a nearby label holds: `f__Bacillaceae` beside a clade labeled `f__Bacillaceae_G` becomes `f__Bacillaceae_G`. The labels looked at are the nearest labeled descendants of the node's nearest labeled ancestor (of the root when it has none), outside the node's own clade. With two or more different forms there, the name takes the one on the nearest node by path length (the sum of `branch_length` on the path), then the first by name. The root never changes. Each change is reported (`name_recovered`).
6. **Correction.** Each label is checked against the taxonomy, from the root down, the root included: at each rank from the domain to the label's deepest, the node's path from the root (its own label included, labels removed above it left out) must hold the name the taxonomy's lineage of the label's deepest name holds, polyphyletic suffixes aside. A label that fails is removed whole, its agreeing names too, since the conflict usually means a name was paired with the wrong ones. A conflict is a different name, no name, or the rank held twice. A removal can leave a label below it without a name its path needs, and that label goes too. Each removal is reported (`label_removed`).
7. **Binomial correction** (with `correct_binomials := true`). A species named after another polyphyletic form of its genus takes the form its path holds: `s__Bacillus cereus` below `g__Bacillus_A` becomes `s__Bacillus_A cereus`. The genus is the nearest on the node's path, its own label included. It must have a letters suffix, and its base must equal the base of the species' genus part exactly, so `s__Bacillus_B cereus` becomes `s__Bacillus_A cereus` too, and `s__Priestia megaterium` is left alone. A species with no space is left alone. Each rewrite is reported (`binomial_corrected`).
8. **Uniquing** (with `unique_names := true`). A name a label holds at one rank on two or more nodes is numbered on each, `_1`, `_2`, ..., in preorder (children by ascending `node_index`), skipping a number whose name the taxonomy or a label already holds at that rank. Each numbered name is reported (`name_made_unique`).

**Why recovery is off by default.** A polyphyletic form is often a different taxon. In GTDB, `Bacillus_A` is a genus of its own, and recovery would rename a clade of *Bacillus* genomes beside it as `g__Bacillus_A`. A form in another order or class then fails correction, and its label is removed, with every label below that relied on its ranks. Turn it on for a taxonomy whose suffixed forms are parts of one taxon.

**Polyphyletic suffixes.** Decoration reads one suffix at the end of a name. Promotion, recovery and binomial correction read `_` and capital letters (`_A`, `_AB`); correction reads capitals and digits (`_A`, `_7`), as tax2tree does, so SILVA's `Prevotella_7` and `Prevotella_9` are one taxon to correction. `g__Candidatus_Foo` has no suffix. [`gtdb_label`](#split-gtdb-labels-gtdb_label-gtdb_species_label) reads GTDB's suffix from the first underscore instead: it splits `Foo_A_1` into `Foo` and `A_1`, where correction takes one suffix off and compares `Foo_A`.

**A genus merged with its own form.** Promotion's merge (stage 4) is tax2tree's, and it can put `g__Bacillus_A` over *B. subtilis* genomes whose genus is `Bacillus`; binomial correction then names them `s__Bacillus_A subtilis`. `tree_decorate_diagnostics` reports each rewrite.

**Strains.** A name-holder is the only node whose clade is one genome, so decorating down to strains needs them: insert name-holders first with [`tree_insert_name_holders`](phylogeny.md#name-holders). Without them almost no strain is placed, and `tree_decorate_diagnostics` reports each one (`name_not_placed`).

**Where it fits.** Decoration is the third step of decorating a tree with placements (see [Name-holders](phylogeny.md#name-holders), "Where it fits"). Run on its own, it needs only the tree and the taxonomy.

**Differences from tax2tree.**

- A name with a bad-name token drops every rank below it too, so a lineage never has a gap; tax2tree drops only that rank. `incertae sedis` is a bad name by default, and the list is a parameter.
- A taxonomy with a gap, a name under two parents, a repeated `feature_id` or a value that is not a bare name is an error naming [`taxonomy_violations`](#check-a-taxonomy-taxonomy_violations), which lists every problem; tax2tree backfills such a name with one of its parents, which one depending on the order of the rows.
- F-measures are compared exactly; tax2tree compares floating-point values, which can split an exact tie.
- The strain rank uses `min_count` 1; tax2tree has no strain rank of its own.
- A node with no named ancestor, the root included, takes every rank up to the domain; tax2tree leaves it only its deepest name.
- A node at an inverted rank keeps its name; tax2tree clears it, unless the name is a domain.
- Promotion merges a name only with its own forms (`Baci` and `Bacillus_A` are two names), and never puts a name above a deeper one on the path; tax2tree matches names by substring, and can write a label out of rank order (`s__Z; g__Y`).
- Recovery never changes the root, measures paths only to choose between two or more different forms, and a missing length on such a path is an error; tax2tree fails on a root holding a name with a form elsewhere, measures every candidate, and fails on any missing length.
- Correction compares rank by rank, the root's label included, against the path as corrected above the node, and counts a missing name or a rank held twice as a conflict; tax2tree compares by position and leaves out the root's label, which deletes valid labels on any path that does not start at the domain, and compares every node with the paths as they were before any removal, so a label can survive below a removed one and its tips get a lineage with a gap.
- A suffix is read at the end of a name only, and every name parses: `g__Candidatus_Foo` has none, and `g__[Eubacterium]` is a name; tax2tree's correction cuts a name at its first underscore and fails on one it cannot read, and its promotion, recovery and binomial correction read a suffix wherever an underscore is followed by a capital, so to them `g__Candidatus_Foo` is a form of `g__Candidatus`.
- Binomial correction runs before uniquing, reads the genus on the node's own label too, compares bases exactly, skips a species with no space and includes the root; tax2tree numbers first (so a number can land inside a binomial, `s__Bacillus_A_12 subtilis`), reads ancestors only, matches bases by substring, fails on a species with no space, and on one such as `s__Candidatus bar` below `g__Candidatus_Foo`, and skips the root. It is on by default here.
- Uniquing numbers 1, 2, ... in preorder and skips a number that would make a name already used; tax2tree appends each node's id, which depends on how the tree is numbered.
- Each tip's lineage has NULL where no label names a rank; tax2tree writes `x__`. See [`tree_lineages`](#lineages-from-a-labeled-tree).

**Examples:**
```sql
-- Decorate, then read each tip's lineage.
CREATE TABLE decorated AS SELECT * FROM tree_decorate('backbone', 'taxonomy');
SELECT * FROM tree_lineages('decorated');

-- A taxonomy whose suffixed forms are parts of one taxon: recover them.
SELECT * FROM tree_decorate('backbone', 'taxonomy', recover_polyphyletic := true);

-- Keep the names as the taxonomy gives them: no binomial rewrite, no numbers.
SELECT * FROM tree_decorate('backbone', 'taxonomy', correct_binomials := false, unique_names := false);

-- Write the decorated tree out; each label becomes its node's name.
COPY (SELECT * FROM tree_decorate('backbone', 'taxonomy')) TO 'decorated.nwk' (FORMAT NEWICK);
```

**Error conditions:**

- `tree_table` or `taxonomy_table` is NULL, does not exist, or names a common table expression; `taxonomy_table` is the tree.
- `tree_table` is missing the required `node_index`, `parent_index` or `name` column; its `name` is not VARCHAR, BIGINT or UUID, or its `label` is not VARCHAR.
- `taxonomy_table` is missing `feature_id` or a rank column; `feature_id` is not VARCHAR, BIGINT or UUID, or a rank column is not VARCHAR; a BIGINT or UUID tree's `feature_id` is of another type.
- A column of either has changed type since the query was planned (a view under a prepared statement), when it is read.
- The tree has no rows, or its rows are not one rooted tree (two roots, a parent that is no row's `node_index`, a cycle, a NULL `node_index`).
- A tip has a NULL or empty name, or a tip name is on two tips.
- A taxonomy row has a NULL `feature_id`. The taxonomy has problems: an empty `feature_id` or one on two rows, a value that is empty, has whitespace at either end, starts with a rank prefix such as `p__` or contains `;`, a NULL rank above a set one, or a name under two parents. The error lists the first 10 and names `taxonomy_violations`, which returns every one.
- `min_count` is below 1; a bad-name token is NULL or empty; a parameter is not of its type.
- With `recover_polyphyletic := true`, a path recovery measures to choose between two or more forms has an edge whose `branch_length` is NULL, NaN or infinite, or the tree has no `branch_length` column to measure it with. The error names the node, the name, its forms and the node whose edge has no length.
