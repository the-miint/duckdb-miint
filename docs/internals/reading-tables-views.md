# Reading from Tables and Views in Extensions

When extension code needs to read data from a user-specified table or view (e.g., `PLACEMENTS` parameter in `COPY FORMAT NEWICK`, or `REFERENCE_LENGTHS` in `COPY FORMAT SAM`), use the pattern documented here.

## The Problem
- `Catalog::GetEntry<TableCatalogEntry>` only works for tables, not views
- Views are stored query definitions without physical storage
- `context.Query()` causes deadlocks when called during bind or execution (the context is already locked)

## The Solution: Use a Separate Connection

```cpp
#include "catalog_utils.hpp"

// A helper connection that can resolve the caller's TEMP tables and views.
// Replaces the raw `DatabaseInstance::GetDatabase(context)` + `Connection conn(db)`
// pair — see "TEMP tables and views" below for why the raw form is wrong.
auto conn = MakeReadOnlyHelperConnection(context);

// Execute a query - works for both tables and views
std::string query = "SELECT col1, col2 FROM " + SQLIdentifier::ToString(table_name);
auto result = conn.Query(query);

if (result->HasError()) {
    throw InvalidInputException("Failed to read: %s", result->GetError());
}

// Query() materializes the whole result; Fetch() walks its chunks
while (auto chunk = result->Fetch()) {
    // Process chunk->data[0], chunk->data[1], etc.
}
```

`Connection::Query` holds the entire result in memory. For a relation that can be
large, stream it instead with `SubmitStream(conn, query)`
(`src/include/miint_streaming_query.hpp`): rows are then produced as `Fetch()` asks for
them (see "Streaming a relation" below). Its `HasError()` / `GetError()` / `Fetch()`
behave as above.

## TEMP tables and views

A bare `Connection conn(db)` **cannot see the caller's TEMP objects at all.** DuckDB
constructs `ClientData::temporary_objects` per `ClientContext` (`duckdb/src/main/client_data.cpp`),
so a helper connection starts with its own empty TEMP catalog.

The failure mode is nasty rather than obvious. Bind-time validation
(`GetTableOrViewColumns`) runs `Catalog::GetEntry` against the *caller's* context,
which does see TEMP objects, so bind succeeds; only execution fails, with a message
claiming a relation the user can plainly see does not exist. This was issue #193,
and it is worst under a read-only catalog, where a TEMP table is the only relation
a user can create at all.

Use `MakeReadOnlyHelperConnection(context)` (`src/include/catalog_utils.hpp`), which
shares the caller's `temporary_objects` pointer, or `InheritTempObjects(context, conn)`
when the connection has to be constructed separately (e.g. a `unique_ptr` member of a
global/local state).

**The constraint that comes with it:** an inheriting connection must not create TEMP
objects with fixed names. Anything it creates lands in the *caller's* catalog, so

- parallel workers sharing one fixed name collide there — a silent wrong answer,
  strictly worse than the resolution failure being fixed; and
- the object outlives the helper connection instead of dying with it.

A connection that must create a TEMP object may still inherit if it gives the object a
unique name **and** drops it on every exit path. Two forms, both in `catalog_utils.hpp`:

- `HelperTempRelation` — RAII, for an object created and finished with inside one
  function. `ReadBatchByIds` (`src/sequence_table_reader.cpp`) and
  `mzml_peak_pair_function.cpp` are the reference callers.
  `WaveDistanceBlockSource::Prefetch` (`src/unifrac_pcoa_function.cpp`) shows two
  wrinkles: it re-creates its two staging tables once per wave, so the guards are
  scoped to the wave rather than to the whole run; and it arms them *before* the
  `CREATE`s, because two statements are issued and a failure on the second would
  otherwise leak the first. Arming early is safe — the drop is `DROP ... IF EXISTS`.
- `DropHelperTempRelation` — call it from the destructor of whatever state owns the
  object, when it outlives the creating function. `MaterializeRypeInputTempTable` plus
  the `rype_*` global states are the reference callers.

Both report a failed drop through `miint::EmitWarning` rather than discarding it, because
on an inheriting connection a failed drop leaves an internal relation in the user's
session — it no longer disappears with the connection, so silence would hide a real leak.

Sites that fail either half of that condition therefore keep an isolated catalog and
still cannot read a TEMP relation. Today those all fail the *naming* half: the per-sample
(`sample_id := ...`) paths in `woltka_ogu`, `detect_chimera_uchime` and `sylph_profile`
create a fixed `__<tool>_per_sample` view, and `massql` creates fixed `__massql_base` /
`__massql_ms1` / `__massql_per_sample` / `__massql_src` — note that `__massql_base` is
created on *every* `massql()` call, not only the per-sample path, so `massql` cannot take
a TEMP source at all. Uniquifying those names so they can inherit too is tracked as #207.

`QuerySequenceStream`'s `Connection &` overload exists for exactly those callers — they
pass a connection they created a TEMP view on, so it deliberately does not inherit.

## Helper connections at EXECUTION time

A helper connection works in `Bind`, for a schema probe, and at execution, where the rows
are read: from `InitGlobal` (`DeblurInitGlobal`) and from `Execute` — the progressive PCoA
functions run their whole wave-fill (`CREATE TEMPORARY TABLE`, an `Appender`, and three
large joins) from inside `ProgressivePcoaExecute`, once per wave, so a run can emit rows
as it goes instead of computing everything up front. That means the queries run on a
task-scheduler worker thread rather than the client thread, and it is fine for the same
reason the recipe works at all: the helper has its own `ClientContext`, so there is no
re-entrant lock, and a nested query drives its own execution on the calling thread rather
than waiting for a free worker. Verified by `test/sql/temp_table_resolution_unifrac.test`,
which reads a TEMP distance table through that path and then asserts no `_miint_wave_%`
staging table survived.

Two things to keep in mind if you do this:

- The scan must be single-threaded (`MaxThreads() == 1`) if the helper work is stateful,
  as it is here — otherwise several `Execute` calls issue overlapping nested queries.
- Call `context.BlockingInterruptCheck()` between the steps of the work. Nothing else
  will: a blocked `Execute` is not a place DuckDB can cancel on its own, so long work
  behind a helper connection is uninterruptible unless the caller checks. Not
  `IsInterrupted()`, which misses `max_execution_time` (`duckdb-engine-notes.md`,
  "Interrupts and `max_execution_time`").

Failing only the *drop* half is cheap to fix rather than document around, and worth
checking for before writing a caveat: `mzml_peak_pair` already suffixed its two temp
tables from a process-wide counter, so it needed a `HelperTempRelation` guard and
nothing else.

## Streaming a relation

Stream with `SubmitStream`, as above. Precedents: `src/alignment_slice.cpp` and
`src/rype_input_stream.cpp`. Check streaming by measurement: peak RSS stays flat as the
input grows.

**A streamed result does not read ahead (DuckDB 2.0).** The thread calling `Fetch()` runs
the producer, so rows are decoded while the consumer fetches and not while it computes.
`max_streaming_buffer_size` does not change that: with `rype_filter` over `read_fastx`,
decoding and RYpe ran one after the other whatever the helper's buffer size. To overlap the
scan with heavy work per batch, fetch on a job of your own into a byte-capped queue, as
`RypeInputStream::SetReadAhead` (`src/rype_input_stream.cpp`) does.

**Fetched chunks are flat copies.** `BufferedData::CopyForBuffering` copies each chunk
(`DataChunk::Copy`) before it is buffered, so a fetched chunk's vectors are flat and share no
buffer with the scan. Holding one, or reading it from another thread, is safe.

**A cast in the helper's SELECT is not free of side effects.** A VARCHAR→BLOB cast reads a
backslash escape (`'\x47'`) as the byte it names, fails the query on a malformed one
(`'\z'`), and refuses a byte above 127. Select the column as it is and reinterpret it on the
C++ side: `RypeInputStream` reads a VARCHAR sequence as BLOB in place, since the two share
a physical type, and the RYpe functions refuse a sequence column of any other type at bind.

## Read the relation ONCE (#229)

A relation passed by name is not guaranteed to return the same rows twice. Reading
it more than once is a correctness bug, not a performance choice.

Exposed relations include volatile views (`nextval()`, `random()`, `now()`), views
over a table another connection is writing, views over a file still being written,
and registered Arrow relations — a `RecordBatchReader` is consumed exactly once, so
a second read yields **zero** rows. A zero-row read is indistinguishable from
end-of-input, which is what makes the failure silent.

Measured before the fix, on a 2000-row input behind a `nextval()` view: the row
*count* came back correct (2000) while the rows were wrong — ids 1..1024 and
3025..4000, with 1025..2000 never processed at all.

Three remedies are in use. Pick by what the consumer actually needs:

1. **One streaming pass** — `QuerySequenceStream`. Correct and cheapest whenever
   the consumer needs every row anyway. `align_minimap2`'s
   `per_subject_database` path uses this; it replaced a
   `ORDER BY ... LIMIT n OFFSET k` pager, which is why no such pager exists in
   `sequence_table_reader.hpp` any more.
2. **One pass into a TEMP snapshot, replayed as streams** — `MaterializeQueryReads`
   plus a `QuerySequenceStream` per replay. For consumers that genuinely need
   repeated passes. `align_minimap2` with a multi-part index replays the whole
   snapshot once per part. `align_minimap2_sharded` streams it once per shard and
   part, filtered by `BuildShardReadsSelect` — and snapshots its **routing**
   relation (`read_to_shard`) the same way, because that filter re-reads routing
   on exactly the same schedule as the reads. Note that a snapshot is only as
   faithful as its DDL: `MaterializeSelectIntoTemp` has to re-emit `COLLATE`
   explicitly, because `LogicalType::ToString()` renders a collated VARCHAR as
   plain `VARCHAR` and the lost collation turns every later comparison
   case-sensitive without an error. Snapshot the relation itself,
   **never** a join that fans it out: an earlier `align_minimap2_sharded`
   snapshotted `query JOIN read_to_shard`, one copy of each read per shard. With
   all-shards routing (1M HiFi reads × 1000 shards) that was about a thousand
   copies of the corpus, >8 TB spilled before the first alignment. The per-shard
   filter needs care too. A JOIN (or `IN` in WHERE) can be flipped to build its
   hash table on the snapshot side, sequences included, once per shard.
   `BuildShardReadsSelect` explains the MARK-join shape that prevents that.
3. **Keep streaming and fail loud** — for consumers whose whole value is bounded
   memory, where buffering would be the worse bug. `align_bowtie2_sharded` uses
   this: it counts reads delivered per shard and throws when the cursor comes up
   short, telling the user to materialize the relation.

For (3), derive the expected count from the **same query the consumer runs**, not
from a related table. `align_bowtie2_sharded` counts
`query JOIN read_to_shard`, deliberately not `COUNT(*)` over `read_to_shard`
alone — a mapping that legitimately lists reads absent from the query relation
would otherwise look like data loss and fail a valid workload.

Removing a snapshot moves every query that read it into the single pass; re-pointing
those queries at the source relation turns one read into several.

### Audit status

Only the alignment, RYpe and sc paths have been fixed. The rest of the codebase has **not**
been audited, and at least one shared helper is known to be exposed — record findings
here so the remaining surface stays visible rather than being rediscovered.

A warning from the RYpe fix, for whoever writes the next regression test here: the
obvious construction — `nextval() AS read_id` over a stable body, then assert the ids
stay in `1..N` — can pass against code that genuinely re-reads. If the extra read
projects only the sequence columns and never references the id, column pruning deletes
the `nextval()` from that plan and the sequence is never advanced. Put the volatility
in a column every reader must evaluate, and verify the test fails against the defect
before trusting it. `test/sql/rype_single_read.test` documents both forms.

| Reader | Reads relation | Status |
| --- | --- | --- |
| `align_minimap2` (default + `per_subject_database`) | once | fixed, remedy (1); multi-part index uses remedy (2) |
| `align_minimap2_sharded` | query once; routing once in the scan, plus a separate bind-time scan for shard discovery | fixed, remedy (2) on both relations |
| `align_bowtie2_sharded` | once per shard | fixed by remedy (3) — fails loud |
| `rype_classify`, `rype_log_ratio`, `rype_extract_*` | once | fixed, remedy (1) — guarded by `test/sql/rype_single_read.test` |
| `rype_filter` | once | remedy (1) by design: the scan's chunks are held for minimap2 and the output, never re-read — guarded by `test/sql/rype_filter.test` and `test/sql/rype_filter_minimap2.test` |
| `align_sortmerna`, `align_sortmerna_rrna` | query once, streamed; `subject_table` once, materialized in InitGlobal by `ReadSubjectTable` | guarded by `test/sql/align_sortmerna_single_read.test` |
| `per_sample_table_function` (`InitPerSampleGlobal`'s sample discovery + per-sample re-read) | once to find the samples, then once per sample, all at execution; `Bind` probes with `LIMIT 0`, and massql's `Bind` also runs its pipeline for a NULL sample, which matches no rows | **exposed** — shared by `woltka_ogu`, `sylph_profile`, `detect_chimera_uchime`, `align_abpoa`, `consensus_abpoa`, `align_mafft`, `uchime_denovo`, `deblur`, `massql` |
| `ena_upload_reads` | plan scan + per-sample scan | **exposed** |
| sc: `fit_*`, `cross_validate_*`, `predict`, `predict_proba`, `shap` | counts once, streamed; `fit_*` and `cross_validate_*` also read the metadata once, materialized (one row per sample). Each after a `LIMIT 0` probe at bind | fixed, remedy (1) for the counts; guarded by `test/sql/sc_model_relation_reads.test` |
| sc: model relation (`predict`, `predict_proba`, `shap`, `feature_importances`, `model_features`) | twice: once at bind for `feature_id_type`, plus `task` where it types the output (all but `feature_importances` and `model_features`); once at execution for the blob with those columns again | fixed by failing loud: execution compares the re-read columns with bind's and refuses a change, guarded by `test/sql/sc_model_relation_reads.test` |
| `sourcetracker` (feature table via `ReadFeatureTable`, metadata via `ReadWideMetadata`) | once each, at execution | fixed — guarded by the volatile-view cases in `test/sql/sourcetracker.test` |
| COPY FORMAT NEWICK `PLACEMENTS` and `tree_resolve_placement` (`ReadPlacementTable`) | once, at execution, materialized; `Bind` checks the schema only, and COPY NEWICK refuses multi-file output | fixed — the `EXPLAIN` and prepared-statement cases in `test/sql/copy_newick_placements.test` guard that no rows are read at planning; the prepared type-change cases there and in `test/sql/tree_resolve_placement.test` guard the read-time type check |
| COPY FORMAT SAM/BAM `REFERENCE_LENGTHS` and `read_alignments`' `reference_lengths` (`ReadReferenceTable`, `ReadReferenceTableSortedByName` for COPY) | once, at execution; COPY SAM/BAM shares the read among its output files. `Bind` checks only that the relation exists | fixed — the prepared type-change cases in `test/sql/copy_sam.test` and `test/sql/read_alignments.test` guard the read-time type check; the partitioned, prepared and `IMPORT DATABASE` cases in `test/sql/copy_sam_sequence_data.test` guard one read per COPY |
| COPY FORMAT SAM/BAM `SEQUENCE_DATA` (`ReadSequenceDataTable`) | once, at execution, shared among the COPY's output files; `Bind` checks only that the relation exists | fixed — the prepared type-change cases in `test/sql/copy_sam_sequence_data.test` guard the read-time type check, and its partitioned and prepared cases one read per COPY |
| `tree_nearest_tip` (tree via `ReadTreeArrays`; targets and queries) | once each, at execution: the tree streamed, keeping only the names the queries and targets use; targets and queries streamed, every row kept; `Bind` checks the schemas only | fixed — the volatile-view and `EXPLAIN` cases in `test/sql/tree_nearest_tip.test` guard one read per relation and none at planning; its prepared type-change cases guard the read-time type check |
| `tree_ancestors` (tree via `ReadTreeArrays`; `nodes_table`) | once each, at execution: `nodes_table` streamed first, every id kept, then the tree streamed, without its names; `Bind` checks the schemas only | fixed — the volatile-view and `EXPLAIN` cases in `test/sql/tree_ancestors.test` guard one read per relation and none at planning; its prepared type-change case guards the read-time type check of `nodes_table` |
| `tree_lca` (tree via `ReadTreeArrays`; pairs) | once each, at execution: the pairs streamed first, every pair kept, then the tree streamed, keeping only the names the pairs use; `Bind` checks the schemas only | fixed — the volatile-view and `EXPLAIN` cases in `test/sql/tree_lca.test` guard one read per relation and none at planning; its prepared type-change cases guard the read-time type check |
| `shear_tree`, `tree_resolve_multifurcations`, `tree_resolve_placement`, `tree_insert_name_holders` (tree via `BuildTree`; `shear_tree`'s tips read once as text; placements via `ReadPlacementTable`, above) | the tree once (twice when `shear_tree`'s tips relation is the tree itself), at execution, materialized, with `name` read in its bound type and the optional `label`; `Bind` checks the schemas only | the read-time type checks are guarded: `name` and `label` by the prepared type-change cases in `test/sql/shear_tree.test`, a typed tree's `fragment_id` by those in `test/sql/tree_resolve_placement.test`. Only `tree_insert_name_holders` has volatile-view and `EXPLAIN` cases guarding one read and none at planning (`test/sql/tree_insert_name_holders.test`) |
| `tree_node_depths` (tree via `ReadTreeArrays`) | once, at execution, streamed, without its names; `Bind` checks the schema only | fixed — the volatile-view and `EXPLAIN` cases in `test/sql/tree_node_depths.test` guard one read and none at planning |
| `taxonomy_violations` | once, at execution, streamed by `ReadRelation`, every row kept; `Bind` checks the schema only | fixed — the volatile-view and `EXPLAIN` cases in `test/sql/taxonomy_violations.test` guard one read and none at planning; its prepared type-change case guards the read-time type check |
| `tree_decorate`, `tree_decorate_diagnostics`, `tree_decorate_scores` (taxonomy and pins via `ReadTaxonomy`; tree via `ReadRelation`) and `tree_lineages` (tree via `ReadRelation`) | once each, at execution: the taxonomy streamed first, every row kept, then the pins, when given, likewise, then the tree streamed, every row kept, with `name` read in its bound type, the optional `label`, and `branch_length` and `edge_id` for `tree_decorate`, and for all three with `recover_polyphyletic := true`; `Bind` checks the schemas only, and refuses a relation passed in two roles (`RejectRelationAs`: the taxonomy or the pins naming the tree, the pins naming the taxonomy), which would be read twice | fixed — the volatile-view and `EXPLAIN` cases in `test/sql/tree_decorate.test` (one for each of the three functions, for the taxonomy and for the pins) and `test/sql/tree_lineages.test` guard one read per relation and none at planning; their prepared type-change cases guard the read-time type checks (`name` and `feature_id`, the pins' `feature_id` included; `name` and `label`) |
| `tree_promote_to_multifurcation` (tree via `ReadTree`, which reads through `ReadRelation`; fragments via `ReadIdTexts`, which reads through `ReadRelation`) | once each, at execution: the tree streamed first, every row kept, with `name` read in its bound type, the optional `label`, `branch_length` and `edge_id`; then the fragments streamed, keeping each distinct `fragment_id` as text; `Bind` checks the schemas only | fixed — the volatile-view and `EXPLAIN` cases in `test/sql/tree_promote_to_multifurcation.test` guard one read per relation and none at planning; its prepared type-change cases guard the read-time type checks (`name`; `fragment_id`) |
| `tree_reroot` (tree via `BuildTree`; tips via `ReadIdTexts`, which reads through `ReadRelation`) | once each, at execution: the tree materialized, with `name` read in its bound type and the optional `label`; then the tips streamed, keeping each distinct `name` as text; `Bind` checks the schemas only | fixed — the volatile-view and `EXPLAIN` cases in `test/sql/tree_reroot.test` guard one read per relation and none at planning; its prepared type-change cases guard the read-time type checks (the tree's `name`; the tips' `name`) |
| `search_sequences_hmmsearch` (sequences; models via `ReadRelation`) | the models once, at execution, streamed, every row kept, before the sequences are read, which are not read at all when there are no models. The sequences once, streamed (`BuildQueryReadsSelect`): Z is the number of rows delivered, known once the stream ends, as `hmmsearch` counts it. `Bind` checks the schemas only | fixed, one read of each. In `test/sql/search_sequences_hmmsearch.test`, the volatile sequences views guard one read, with and without `z`, and the oracle's rows; a volatile models view guards one read of the models; `EXPLAIN` over views that fail when read guards no read at planning; the no-models case guards no read of the sequences; and its prepared type-change case guards the models' read-time type check |
| `search_sequences_nhmmer` (sequences; models via `ReadRelation`) | as `search_sequences_hmmsearch`: the models once, at execution, streamed, every row kept, with `max_instance_length`, before the sequences are read, which are not read at all when there are no models. The sequences once, streamed (`BuildQueryReadsSelect`): N is their summed length, known once the stream ends, as `nhmmer` counts it. `Bind` checks the schemas only | fixed, one read of each. In `test/sql/search_sequences_nhmmer.test`, the volatile sequences views guard one read, with and without `z`; a volatile models view guards one read of the models; `EXPLAIN` over views that fail when read guards no read at planning; the no-models case guards no read of the sequences; and its prepared type-change case guards `max_instance_length`'s read-time type check |
| `ReadDistanceTable` (`pcoa`, `permanova`, `cluster_upgma`) | three scans of the distances after a `LIMIT 0` schema probe: pass 1 enumerates the ids with one query, a `UNION` of a scan of `sample_a` and one of `sample_b`; pass 2 streams the rows into the matrix, on the function's threads from 1,000 samples. All at execution except `permanova`'s, which reads at `Bind`; `pcoa` runs the `LIMIT 0` probe at `Bind` too | fixed by failing loud: only pass 2 reads `distance`, and an id it meets that pass 1 did not enumerate is an error naming it, while an id pass 1 saw that pass 2 lacks is an incomplete matrix, also an error; guarded by the volatile-view cases in `test/sql/pcoa.test`. `permanova`'s bind-time read is **exposed** |
| everything else taking a relation by name | unaudited | unknown |

The per-sample family is the highest-value remaining target precisely because the
N+1 read lives in *shared* infrastructure: `InitPerSampleGlobal` already scans the
relation to find the sample keys, so it is the natural place to emit a sample-keyed
snapshot in that same pass and hand consumers a stable name — one change covering
nine functions instead of nine bespoke fixes.

### Materializing does not make memory bounded

A TEMP table is **not** a general answer to a larger-than-memory relation. TEMP
blocks belong to the in-memory database and can only be offloaded to
`temp_directory` — never into a persistent database file. With that directory
disabled or `max_temp_directory_size` exhausted, a large `CREATE TEMP TABLE AS
SELECT` fails outright:

```
Out of Memory Error: could not allocate block of size 256.0 KiB (286.6 MiB/286.1 MiB used)
Database is launched in in-memory mode and no temporary directory is specified.
```

Verified: a persistent database at `memory_limit='300MB'` scans an 800 MB table
fine, but snapshotting it to a TEMP table dies. So remedy (2) trades a bounded
streaming profile for a disk dependency — acceptable where the consumer already
buffered comparable volume, wrong where it did not.

## Arrow relations resolve, but a self-backed one deadlocks (#230)

Registered Arrow relations **do** work by name. DuckDB's `register()` creates a
*temporary* view, so since #193 the inheriting helper connection resolves it —
pyarrow `Table`, a persistent view wrapping one, and an externally sourced
`RecordBatchReader` (e.g. Arrow Flight) all read correctly.

The exception is an Arrow relation whose stream is a streaming query result **on the
caller's own connection** — which is what `con.execute(...).arrow()` returns in
DuckDB 1.5.4 (a lazy `RecordBatchReader`, not a `Table`). Reading that from a
helper connection **deadlocks the process**, with every worker parked. The account
below was diagnosed on DuckDB 1.5.4, whose class names it uses; DuckDB 2.0 replaced
those classes (`StreamQueryResult`, `ResultArrowArrayStreamWrapper`) with
`QueryResult` + `ArrowFormat`, and the deadlock has not been re-verified there:

- `ArrowScanParallelStateNext` (`duckdb/src/function/table/arrow.cpp:118`) takes
  `parallel_state.main_mutex`, then calls `stream->GetNextChunk()` at line 125
  while still holding it
- for a DuckDB-backed stream that callback runs
  `ResultArrowArrayStreamWrapper::MyStreamGetNext` → `StreamQueryResult::IsOpen()`
  → `ClientContext::LockContext()`, which the outer query already holds

There is no mitigation available to us. The lock ordering is DuckDB's; detection
cannot distinguish a self-backed stream from an external one; `ClientContext::
Interrupt()` does not help (verified — it returns cleanly and the query stays
hung, because the threads are parked in a pthread mutex rather than polling the
interrupt flag); and DuckDB 1.5 has no statement-timeout setting. (2.0's
`max_execution_time` would not help either: it is enforced only by DuckDB's interrupt
checks and between statements, and threads waiting on a mutex reach neither.)
Stock DuckDB silently returns 0 rows for the same construct,
which is its own defect.

The user-facing remedy is to materialize first — `.read_all()`, or a TEMP table.

## CTEs: reject them in Bind

A CTE exists only in the binder of the query that defines it. It is not a catalog
object, and no helper connection can see it, so a relation name that means a CTE
can never be read by this recipe. Left alone, it fails in one of two ways: "does
not exist", or — when a table or view of the same name exists — the function
silently reads *that* instead of the CTE SQL scoping says the name refers to.

So every relation-name argument calls `RejectCTERelationName(input, name)`
(`src/include/catalog_utils.hpp`) in `Bind`, on the line after the name is
extracted and before anything resolves it. It checks the caller's binder
(`TableFunctionBindInput::binder`) the way `Binder::Bind(BaseTableRef)` does, so it
follows SQL scoping. A view body cannot see the caller's CTEs. Inside a CTE's own
body, or a recursive CTE's anchor, the name still means the catalog relation:
DuckDB marks that self-binding `CANNOT_BE_REFERENCED`. Neither case is rejected. COPY
options have no binder and no CTE in scope, so they need nothing.

When adding a relation-name argument, add a case for it to
`test/sql/cte_relation_name_guard.test` (or the `_<feature>` sibling if the
function is registered only with an optional dependency). Each case passes the CTE
in exactly one argument, so it fails if that argument's guard is missing.

Actually *reading* a CTE needs a `LogicalType::TABLE` in-out sibling per function
and cannot be applied mechanically — see #286.

## Schema Validation for Tables/Views

```cpp
// Use TABLE_ENTRY lookup which returns either tables or views
EntryLookupInfo lookup_info(CatalogType::TABLE_ENTRY, table_name, QueryErrorContext());
auto entry = Catalog::GetEntry(context, INVALID_CATALOG, INVALID_SCHEMA, lookup_info, OnEntryNotFound::RETURN_NULL);

if (!entry) {
    throw BinderException("'%s' does not exist", table_name);
}

// Check entry type and get columns
if (entry->type == CatalogType::TABLE_ENTRY) {
    auto &table = entry->Cast<TableCatalogEntry>();
    // Use table.GetColumns()
} else if (entry->type == CatalogType::VIEW_ENTRY) {
    auto &view = entry->Cast<ViewCatalogEntry>();
    // Use view.names and view.types
}
```

## Important Notes
- The separate connection runs in its own transaction, so uncommitted changes from the original context are **not** visible. A relation created inside an explicit `BEGIN` and not yet committed fails to resolve, and the failing statement then invalidates that transaction. This applies to ordinary tables as much as to TEMP ones — it is a property of the recipe, not of TEMP, and it is not fixed by inheriting the TEMP catalog.
- The caller's catalog **search path** (`SET search_path`) is not inherited either, so a bare name that resolves for the user through a non-default schema will not resolve on the helper connection.
- **Session variables (`SET VARIABLE`, `getvariable()`) are not visible in the separate connection.** Views that use `getvariable()` will see NULL values. This is a fundamental limitation — each connection has its own session state. Document this in user-facing docs when relevant.
- For most use cases (reading from persistent tables/views), this is fine
- Read the relation's rows when the query runs, in `InitGlobal`, and check only its schema in `Bind` ([no work in `Bind`](architecture.md#no-work-in-bind)). A COPY format's `copy_to_initialize_global` runs once per output file, so a format that reads there reads the relation once for each file it opens, unless it shares the first read: COPY SAM/BAM keeps what its first file read in a `ClientContextState`, cleared in `QueryEnd`, which DuckDB calls when the query ends (`src/copy_sam.cpp`, `SAMCopyRelationsCache`). Key such a cache by the COPY's bind data *and* the statement's query number (`context.transaction.GetActiveQuery()`): a query can run several statements (`IMPORT DATABASE` runs every COPY in its `load.sql`), freeing each one's bind data before the next is planned, so the address alone can repeat within a query. COPY NEWICK refuses multi-file output (`PER_THREAD_OUTPUT`, `PARTITION_BY`, `ORDER_BY`) in `initialize_operator`, which DuckDB calls just after that read, so the first file's read still runs, and if it fails, its error is the one reported. Check the column types again when the rows are read: they can change after `Bind` with no change to the catalog (a view over a file whose detected types change), and a prepared statement is then not bound again. Check the types the read returns (`QueryResult::GetTypes()`), not the catalog's: a view's catalog types are those of its last binding, which lag behind such a file, so a check against them refuses valid rows and passes rows of the wrong type.
- See `src/placement_table_reader.cpp` for a complete example
