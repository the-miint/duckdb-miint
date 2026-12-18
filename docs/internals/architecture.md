# Architecture (developer reference)

Cross-cutting design patterns and implementation notes for duckdb-miint. This file is for developers working on the extension itself.

**Not here:**
- Per-function API reference → the task-organized user docs under `docs/` (index: `docs/table_of_contents.md`)
- Authoritative list of what's registered → `src/miint_extension.cpp` (`LoadInternal()`)
- How external libraries are embedded → `docs/internals/embedded-tools.md`
- Reading from user-specified tables/views → `docs/internals/reading-tables-views.md`
- Consuming Arrow C Data Interface streams → `docs/internals/arrow-zero-copy.md`
- Adding `sample_id` support to a table function → `docs/internals/per-sample-pattern.md`
- Reading NCBI SRA archives (`read_sra`, `read_ncbi_sra_sequences`) → `docs/internals/sra-reader.md`

`docs/` is published at https://the-miint.github.io/duckdb-miint/. The site (`the-miint/the-miint.github.io`) copies `docs/` at build time, except `UPDATING.md`, and serves `table_of_contents.md` as the section's index page. Its navigation is a hand-maintained `nav` in its own `mkdocs.yml`, and `mkdocs build --strict` fails when a synced page is missing from that nav or an anchor link is broken, so a new, renamed or deleted page here needs a matching change there. Downstream projects read these pages as miint's contract.

## Extension Entry Point

`src/miint_extension.cpp` — `LoadInternal()` registers every table function, scalar function, aggregate, and COPY format. New functionality is registered here.

## Key Design Patterns

### File Reading Pattern
All table functions follow a similar structure:
1. **Data struct**: Stores configuration (paths, parameters, field definitions)
2. **GlobalState struct**: Manages file readers, thread coordination, file iteration
3. **Bind()**: Validates parameters, returns schema
4. **InitGlobal()**: Opens files, creates readers
5. **Execute()**: Reads records in chunks, populates DataChunk output

`MaxThreads()` controls parallelism per function (e.g. `read_fastx` uses 1 for stdin and one per file, or per pair of files, otherwise). It returns the most threads the scan can use, and DuckDB's `threads` setting bounds it. A file reader therefore returns its file count, that count capped (several readers stop at 8), or a fixed number (`read_biom` returns 4), and does not cap it at `std::thread::hardware_concurrency()`: that can return 0, and it would hold the scan below a `threads` setting larger than the core count.

<a name="output-order"></a>
**Output order.** Under the default `preserve_insertion_order`, a consumer that keeps order runs on one thread unless its source says how its rows are ordered; [duckdb-engine-notes.md](duckdb-engine-notes.md#output-order-costs-threads-and-memory) lists those consumers, DuckDB's rules for a batch index, and what a batch index costs in memory. A reader that can run on several threads (a `MaxThreads()` above 1) declares one of two things:
- **Rows in no fixed order** (an aligner's output, or rows from async jobs): `order_preservation_type = OrderPreservationType::NO_ORDER`.
- **Rows with an order** (a file's records, files in the order given): a batch index, set through `get_partition_data`. A reader that claims whole files in increasing order under its lock, and never puts two files in one chunk, uses `src/include/scan_batch_index.hpp`, with `read_fastx` and `read_sequences_sam` as examples (the line-scan helpers, [below](#shared-table-function-utilities), follow it for the readers built on them, and `src/include/mass_spec_scan.hpp` for `read_mzml`, `read_mzxml` and `read_mzml_chromatograms`):
  - the global state computes `ScanBatchIndex::Stride` once, from the file count;
  - the local state keeps a `BatchIndexCursor` named `batch_index_cursor`: the reader calls its `Claim` with each file the lock hands out, and its `FinishChunk`, with the stride, once a chunk is filled;
  - `get_partition_data` is `ScanBatchIndex::GetPartitionData<LocalState>`, which returns the index of the chunk just finished;
  - `Bind` calls `ScanBatchIndex::KeepForSeveralFiles`, which withholds the index from a one-file scan;
  - a chunk's bytes are capped as well as its rows: by a parameter, such as the examples' `max_batch_bytes`, or by a fixed cap, such as the line-scan readers' 16 MiB (`LINE_SCAN_MAX_CHUNK_BYTES`) or the mass-spec readers' 64 MiB of decoded arrays (`MASS_SPEC_MAX_CHUNK_BYTES`).

A reader that runs on one thread needs neither: its consumer runs on one thread anyway.

### Record Abstraction
Each file format has a record struct (SAMRecord, SequenceRecord, etc.) that:
- Wraps underlying C library objects (HTSlib `bam1_t`, kseq record)
- Provides type-safe field access via enums
- Handles memory management with RAII

### Reference Table Pattern
`read_alignments`' headerless SAM and COPY SAM/BAM take reference lengths as the name of a table or view (`reference_lengths`, `REFERENCE_LENGTHS`). `src/reference_table_reader.cpp` reads its first two columns, a name (an id type, as its text) and a length, on a separate connection ([reading-tables-views.md](reading-tables-views.md)), and refuses an empty table, a NULL and a negative length; a repeated name keeps its first row.
- `ReadReferenceTable` returns a name → length map, for `read_alignments`. `SAMReader` checks the names against the SAM spec (no leading `*` or `=`, no tabs or newlines, no position-like suffix).
- `ReadReferenceTableSortedByName` returns (name, length) pairs sorted by name, for COPY SAM/BAM: a reference's place in the `@SQ` lines is its TID, so the order must not depend on the scan.

### Shared Table Function Utilities
`src/include/table_function_common.hpp` / `.cpp` provides `ExpandGlobPattern` / `ExpandGlobPatternWithInfo` (a VARCHAR path or glob) and `ExpandPathList` (a VARCHAR[] of literal paths), which expand every path as DuckDB does (a `file:` URI to its local path, `~` to home), plus `IsStdinPath`, `SetResultVector*`, and similar helpers. Prefer these over re-implementing per-function: a reader that reads its path argument itself skips the expansion.

A reader of a line-oriented text file builds on `src/include/line_file_scan.hpp`. `MakeLineScanFunction` declares the table function with its shared global state, a file-size row estimate and a batch index ([Output order](#output-order)); `BindLineScan` resolves the path, glob or list argument and `include_filepath`, and withholds the batch index from a one-file scan; `ClaimNextFile` gives a thread the next unread file, read through DuckDB's file system (gzip, bgzip and remote paths alike); `FinishLineScanChunk` ends a chunk, setting its batch index, its `filepath` column and its size. When each row comes from one line, `ScanLines` does the rest: it caps a chunk at 16 MiB of lines and reports a parse error as `<function>: <file>: line N: <defect>`, and the reader supplies only a DuckDB-free line parser and the code that writes one row, kept apart so that only parse errors are labelled with a line. A reader whose row spans several lines writes its own loop over `ClaimNextFile` and `LineFile`, with the same chunk caps, and ends every chunk with `FinishLineScanChunk`: the function it registers has a batch index, and chunks ended without setting one leave an order-keeping consumer a wrong order, or DuckDB's internal error for two threads' chunks under one index.

### Dual-path Table Functions (standard + lateral)
Functions like `read_ena_sequences` set both `function` (`Execute`) and `in_out_function` (`ExecuteInOut`) on the same `TableFunction`. DuckDB routes scalar-constant calls to the standard path (parallel, byte-based progress) and correlated-column or subquery calls to the in-out path (one outer row at a time, `LIMIT`-driven short-circuit via `LocalState` destruction). Shared per-run open/read/close logic lives in `miint::PerRunReader` so both paths use the same state machine and retry policy, and shared column-fill logic lives in a `FillOutputFromBatch` helper so both paths emit identical chunk layouts. The `Bind` function detects the in-out path by an empty `input.inputs` (DuckDB's table-in-out dispatcher passes no scalar constants) and sets `Data::deferred_resolution`; the per-query LRU `ENAResolverCache` on `Data` then dedupes metadata lookups across outer rows.

### Filter pushdown via `pushdown_complex_filter`
A pushed-down path must return exactly the rows of the unpushed scan that pass the filter, value for value: none the scan does not produce, and none of its matching rows missing. Leaving `filters` in place, so that DuckDB re-applies them above the scan, removes rows that fail the filter; it cannot catch a matching row the scan would not produce, or a matching row the remote drops. For example, ENA's Portal API names sample attributes differently from the sample XML that `read_ena_attributes` reads (`country` where the XML says `geographic location (country and/or sea)`), so answering `WHERE tag = 'country'` from the Portal API returns a row the unfiltered scan does not contain. Test a pushed-down path by comparing it with the unpushed scan on data where the two could differ. No table function uses the callback.

To register one, set `tf.pushdown_complex_filter = YourCallback;` in `GetFunction()`. The two filter-pushdown flags are independent:
- `tf.pushdown_complex_filter` (callback) — arbitrary Expression trees, called once during optimization, scope decided by the callback.
- `tf.filter_pushdown = true` (bool) — tells the optimizer to extract simple `col=const` / `LIKE` / `IN` predicates into `get.table_filters`. The scan then receives those via `TableFunctionInitInput::filters` and is expected to consume them at read time (e.g. parquet zonemap pruning). Setting this without implementing consumption does not drop filters for correctness (the optimizer still wraps remaining expressions in a `LogicalFilter` above the scan), but the populated `TableFilterSet` is dead weight. Leave `filter_pushdown = false` unless you actually consume `TableFilter` objects.

### GPL/BSD License Boundary (gpl-boundary subsystem)

Some upstream tools we want to expose are GPL-licensed and cannot be statically linked into miint without changing the extension's BSD licensing. The pattern: link the GPL code into a separate process (`gpl-boundary`), launch it as a child, and communicate via JSON-line control + POSIX shared memory + Arrow IPC bytes.

`src/phylogeny_fasttree.cpp` (FastTree) is the first user. The wire format and process plumbing live in `src/gpl_boundary/` (`process`, `session`, `shm`, `arrow_ipc`); see [`docs/internals/embedded-tools.md`](embedded-tools.md) for the protocol invariants and lifetime rules. Two non-obvious constraints:

1. **SIGPIPE handling is per-thread**, not process-wide. The session blocks SIGPIPE via `pthread_sigmask` and drains pending signals with `sigtimedwait` — never `sigaction(SIGPIPE, SIG_IGN)`, which would mask SIGPIPE for every other thread in the host process.
2. **Output shm is unlinked by miint, not the daemon.** This is the gpl-boundary README's contract; if we ever both unlink, the second unlink races with a shm name reused by another query.

Adding a second tool to the same daemon (or a second daemon for a different GPL library) requires defining a new `output_schema` on the daemon side, then registering a new table function on the miint side that mirrors `phylogeny_fasttree.cpp`. The session/shm/IPC plumbing is generic.

## Testing Strategy

### SQL Tests (`test/sql/`)
Primary test mechanism using DuckDB's test framework.
- Each `.test` file: `statement ok`, `query <types>`, `----` separators
- Coverage: error handling, basic functionality, edge cases, data types, ordering

Typical test-file structure:
1. Error handling (missing files, invalid parameters)
2. Basic functionality (single/multi-file, different input types)
3. Feature-specific tests (include_filepath, compression, etc.)
4. Edge cases (empty files, large values, NULL handling)
5. Data type verification

### C++ Tests (`test/cpp/`)
Unit tests for core components using Catch2 — e.g. `test_SequenceReader.cpp`, `test_SAMReader.cpp`, `test_QualScore.cpp`, `test_IntervalCompressor.cpp`, `test_AlignmentFunctions.cpp`. Use `TEST_CASE()` and `SECTION()` for organization.

## Important Implementation Details

### Thread Safety
- **WASM**: miint starts no threads of its own in any WASM build ([embedded-tools.md, "Threads in WASM"](embedded-tools.md#threads-in-wasm))
- **SAMReader / SequenceReader**: NOT thread-safe for concurrent calls on the same instance
- **Multiple reader instances**: thread-safe (each has independent file handles)
- **GlobalState**: uses a mutex for file iteration coordination
- **compress_intervals**: thread-safe aggregate (each thread has independent state)

### Headerless SAM Support
Implementation in `src/SAMReader.cpp`:
- Constructor accepts `unordered_map<string, uint64_t>` for reference lengths
- Synthetic header created via `sam_hdr_add_line()`
- Reference names validated per SAM spec (no `*`, `=`, special chars, position patterns)
- File position preserved (no reopen) for stdin support
- References present in data but missing from the map → records appear as unmapped with reference `*`

### Quality Score Handling
`src/QualScore.cpp`:
- Offset detection (Phred33 vs Phred64)
- Conversion between offsets
- Validation (scores must fit in valid range)

### Compression Support
- FASTQ, FASTA, SAM and NEWICK detect gzip output from a `.gz` extension; `COMPRESSION` overrides it.
- BAM and UBAM are always BGZF-compressed.
- BIOM's `COMPRESSION` sets HDF5's internal gzip compression; there is no `.gz` detection.

### Stop Position Calculation
SAM alignments compute `stop_position` using HTSlib's `bam_endpos()`:
- Accounts for CIGAR operations (M, D, N, =, X)
- Half-open coordinate: `stop_position = position + reference_length_from_cigar` (exclusive end)
- Example: `10M` at position 2 → `stop_position = 12`, covering bases `[2, 12)`
- Coverage length = `stop_position - position` (no `+1`)
- Critical for interval operations and coverage analysis

### Coordinates for Readers
A reader converts every interval to miint's 1-based half-open convention when it reads, on a reference and on a read alike, and names the columns for the sequence they are on: `position` / `stop_position` on a reference, `query_start` / `query_stop` on a read. A column that leaves the file's convention in place means every caller has to know the source format to use it correctly — the off-by-one this rule exists to prevent. A column named for neither, such as a bare `start` / `stop`, does not say which sequence it is on. The rule, the per-format conversions and the functions listed as exceptions are in [Coordinate conventions](../reading.md#coordinate-conventions).

### Identifier-column Codec (`id_column_codec` / `id_column_utils`)
Functions that accept user-supplied identifier columns (`read_id`, `reference`, `mate_reference`) may opt in to BIGINT and UUID in addition to VARCHAR; `IsAllowedIdType` in `src/include/id_column_utils.hpp` defines the accepted set. The pattern is split across two layers:

- `src/include/id_column_codec.hpp` / `src/id_column_codec.cpp` — pure C++ (`miint::ParseIdAsInt64`, `miint::FormatIdFromInt64`). No DuckDB types, so the `tests` C++ binary can link it directly without pulling in DuckDB.
- `src/include/id_column_utils.hpp` — DuckDB-aware inline header (`duckdb::IsAllowedIdType`, `ExtractIdColumnAsStrings`, `EmitIdColumnFromStrings`). Wraps the codec and handles `Vector` / `DataChunk` / `LogicalType` plumbing.

In-memory carriers (e.g. `SequenceRecordBatch::read_ids`, `SAMRecordBatch::read_ids`/`references`/`mate_references`) always store `std::vector<std::string>` — BIGINT inputs are stringified at the ingress boundary and parsed back at the egress boundary. This keeps the alignment hot loop type-agnostic.

Dispatch is opt-in. Schema validators take an `allow_bigint` flag (default `false`), which admits UUID as well as BIGINT; a caller that doesn't pass `true` keeps the historical VARCHAR-only contract. The captured `LogicalType` is threaded through the bind data so the emit side knows which output type to materialise. Default-constructed `LogicalType` is `INVALID`, so any path that forgets to capture the type fails loud at the helper dispatch rather than silently producing garbage.

Sentinel rules (BIGINT egress): empty string and the SAM `*` sentinel both decode to NULL. The SAM `=` mate-reference sentinel has no BIGINT encoding and is the caller's responsibility to resolve to a real reference value before invoking the codec — `ParseIdAsInt64` throws on `=` to surface that contract. VARCHAR sentinels pass through unchanged.

Currently used by `align_minimap2` + `save_minimap2_index` (both sides), `copy_sam` (write side, decimal stringification only), `copy_biom` (`feature_id` and `sample_id`, written as their text through `ExtractIdColumnAsStrings`), `align_minimap2_sharded` (query side only — subject side stays VARCHAR because `.mmi` files store subject names as opaque bytes), `align_bowtie2` / `align_bowtie2_sharded` (the daemon wire schema is always strings — BIGINT support is C++/DuckDB-only at the ingress/egress boundaries), and `align_sortmerna` / `align_sortmerna_rrna` (both sides: `reference` / `mate_reference` / `ref_name` are VARCHAR with `ref_paths`, whose names are FASTA header ids, and mirror the `read_id` type of a `subject_table`; `SortMeRNAReferences::IdType` decides). The sharded paths extend to `ReadShardIds` and `ReadBatchByIds` (`sequence_table_reader.cpp`), which thread the captured `LogicalType` so the per-shard `_batch_ids` temp table is declared with the matching type, and to `ValidateReadToShardSchema` (`align_common.hpp`), which takes an optional `expected_read_id_type` parameter and enforces strict equality between `read_to_shard.read_id` and `query_table.read_id`. The bowtie2 daemon-IPC emit path lives in `bt2_daemon::EmitChunkRows` (`align_bowtie2_daemon_common.cpp`); it dispatches the three id columns through small file-local helpers (`emit_id_cell` / `read_arrow_string_owned`) rather than `id_column_utils.hpp` directly — this translation unit also references `duckdb::miint::gpl_boundary`, which previously collided with `id_column_utils.hpp`'s unqualified `miint::` references; PR B resolved the collision by switching the header to absolute `::miint::` qualifiers. The SortMeRNA emit path lives in two parallel-but-unmerged helpers in `src/include/sortmerna_result_utils.hpp` — `OutputSortMeRNASamBatch` (21-column SAM schema, mirrors `OutputSAMRecordBatch`) and `OutputSortMeRNARRNABatch` (13-column rRNA schema with identity / coverage / e-value). The two are deliberately not merged: their output schemas differ enough that a shared body would either need conditional dispatch on every column or accept dead-code branches in each direction. The remaining VARCHAR-only callers — mafft, fasttree, rype, deblur, ena_upload_reads — still pass `allow_bigint=false`. Future extensions that want BIGINT support should reuse these helpers rather than re-implementing dispatch.

## Code Style and Conventions

- **C++ Standard**: C++20 (required for kseq++)
- **Namespaces**: extension code in `duckdb`, readers in `miint`
- **Error Handling**: DuckDB exceptions (`InvalidInputException`, `IOException`, `RuntimeException`). A message built from a caught DuckDB exception uses `ErrorData(e).RawMessage()`, since its `what()` is JSON ([Exceptions](duckdb-engine-notes.md#exceptions)), and a worker thread's error crosses the join as a `std::exception_ptr`, rethrown unchanged.
- **Memory Management**: RAII with smart pointers (HTSlib uses custom deleters)
- **Formatting**: DuckDB style (`.clang-format`); pre-commit hook runs `make format-check`, auto-fix with `conda run -n duckdb-format make format-fix`

## Adding New Functionality

### Documenting a new public function

Every public function, macro and COPY format is documented by a fragment, `src/reference/<group>/<stem>.md`, or listed on `src/reference/_undocumented.txt` until it is. The build compiles the fragments into the descriptions that `.manual` and `duckdb_functions()` show, and `scripts/generate-reference.py docs` writes them into the topic pages under `docs/`, which are checked in so GitHub and the publisher can render them directly. A group is a page linked under one of the H2 headings of `docs/table_of_contents.md`; `src/reference/<group>/_page.md` holds its title and a one-line summary.

1. Write the fragment in the folder of the page it belongs on. Its first heading is the section's title, and the section's URL is the page plus that heading's anchor, so renaming the heading moves the URL. Put a runnable SQL example first. For readers with a registered suffix, show the direct-file query first and use an explicit function call to demonstrate options. Document supported input types, defaults, and output columns where applicable. Put longer behavior notes under descriptive headings. Write relative links from the destination page.
2. Mark the fragment up with HTML comments. `src/reference/reading/read_fastx.md` is a worked example, and `src/reference/writing/copy_fasta.md` a COPY format.

   | Marker | Where | Meaning |
   |---|---|---|
   | `<!-- manual:names a b -->` | before the first heading | The names documented. The default is the file stem. A COPY fragment must list its formats, such as `sam bam`. |
   | `<!-- manual:kind copy -->` | before the first heading | `copy` for a COPY format, `concept` for a section that documents no function or format. The default is `function`. |
   | `<!-- manual:also <group> -->` | before the first heading | Other groups the fragment belongs to; the file stays in its own folder. Every command refuses an empty value, an unknown group or the fragment's own; nothing the build or `docs` writes uses it. |
   | `<!-- manual:requires a b -->` | before the first heading | The libraries the names need, spelled as the `library` column of `miint_versions()` spells them (such as `vsearch`, `HDF5` or `gpl-boundary`), for names registered only under a `MIINT_HAS_*` guard. A build that lacks one of them does not register the names; a build that has them all must. Not on a concept. |
   | `<!-- manual:summary -->` | the line before the one-line summary | Exactly one, of at most 200 characters. `.manual` shows a function's summary, followed by the section's URL. |
   | `<!-- manual:example -->` | the line before a ```` ```sql ```` fence | An example; `.manual` shows a function's examples. A function or COPY format needs at least one. |
   | `<!-- manual:parameters -->`, or `columns`, `examples`, `notes`, `related` | the line before a heading | Starts a part of the section, which runs to the next such marker. Only `examples` and `notes` may repeat. |

3. On `docs/<group>.md`, add `<!-- BEGIN REFERENCE: <stem> -->` and `<!-- END REFERENCE: <stem> -->` on separate lines where the section belongs. When moving an existing section, keep its heading and anchor. Run `uv run --no-project python scripts/generate-reference.py docs` from the repository root (Python 3.11 or later, standard library only), and commit the fragment and the regenerated page. Make later edits in the fragment.
4. If the name is on `src/reference/_undocumented.txt`, remove it. The list holds the public names not yet documented: a new public name needs a fragment or a line there, or the `[reference]` test in `tests_duckdb` fails. That test also checks the reverse: every documented name is registered, unless a library its `manual:requires` names is absent from `miint_versions()`, and none is registered while such a library is absent.
5. For a native function, register it with `::miint::reference::Register(loader, function)` (`function_reference.hpp`) in place of `loader.RegisterFunction(function)`: it registers the function as the loader does, with `ALTER_ON_CONFLICT`, after giving it its reference entry. It takes a `ScalarFunction`, a `ScalarFunctionSet` or a `TableFunction`; add an overload, built the same way, for another kind. Macros registered through `register_macro` in `src/include/miint_macros.hpp` are described already. COPY formats get no description, because `.manual` and `duckdb_functions()` list none.
6. Run `uv run --no-project python scripts/generate-reference.py check`. CI runs it, with the generator's tests in `test/scripts/test_generate_reference.py`; it fails when anything under `src/reference/`, or a topic page, breaks the layout and marker rules, such as a broken fragment, a summary over 200 characters, a stale page, a name documented twice, a documented name still on the gap list, two headings with one anchor on a page, or an unsorted gap list. Rebuild (configure regenerates the compiled reference), load MIINT, try `.manual <name>` in the DuckDB CLI, and run the examples with fixtures. Check optional functions on a build that includes the feature.

DuckDB renders signatures from the catalog. The website reference should spell out details the shell signature leaves implicit, such as named-option defaults and table output columns. Use a short description and a small set of examples in the shell.

### Adding a new table function
1. Header in `src/include/` with TableFunction class
2. Implement `Bind()`, `InitGlobal()`, `Execute()` in `src/`
3. Register in `LoadInternal()` in `miint_extension.cpp`
4. Add to `MIINT_EXTENSION_SOURCES` in `CMakeLists.txt`, or in the feature's `cmake/deps` file if it needs an optional library ([build-system.md](build-system.md))
5. Create SQL test in `test/sql/`
6. If the function should run per-sample (partitioning an input relation by a column), follow `docs/internals/per-sample-pattern.md`
7. If an argument names a relation to read, follow `docs/internals/reading-tables-views.md`, including its [CTE guard](reading-tables-views.md#ctes-reject-them-in-bind) and the matching `cte_relation_name_guard` test case
8. If it reads a file format, add a row to `FORMAT_READERS` in `src/file_suffix_scan.cpp` with the format's suffixes and only the compressions the reader opens, so `FROM 'x.<suffix>'` reads with it; in `test/sql/file_suffix_scan.test`, read each suffix once and test the row once per compression (read where it claims it, refused where it does not), and add the row to the table in [reading.md](../reading.md#reading-a-file-by-its-name). A reader built only with an optional library goes under its `MIINT_HAS_*` guard, with its cases in a test file that has the matching `require-env`, as `.biom` does.
9. If it can run on several threads, declare its output order ([Output order](#output-order)): `NO_ORDER`, or a batch index through `get_partition_data` (for a reader that claims whole files, the cursor that section describes). Without either, its order-keeping consumers run on one thread. Test the order at 1 and at 8 threads, and check with `EXPLAIN` that the batch operators run (`test/sql/read_fastx_batch_index.test`).
10. Add its entry to `INVENTORY` in `test/cpp/test_FunctionInventory.cpp`, in its class: `batch index`, `no order`, `one thread` (its `MaxThreads()` is 1), or `exempt` with the reason it runs on several threads and declares neither. `tests_duckdb` fails on a table function with no entry, or with an overload whose callbacks contradict its entry. It cannot see `MaxThreads()`, so it cannot tell `one thread` from `exempt`: the function's `MaxThreads()` decides that, and review checks it.

<a name="no-work-in-bind"></a>
### Do the work in `InitGlobal` / `Execute` — never in `Bind`

**`Bind` resolves the schema. It does not compute the answer.** Reading an input
relation, running a compute, building an index: all of that belongs at execution
time. This is easy to get wrong because doing it in `Bind` *works* — the results are
correct, the tests pass, and the cost only shows up in five ways that no test looks
for unless you write one:

1. **A prepared statement returns nothing the second time.** `PREPARE` binds once and
   every `EXECUTE` re-runs that same plan. A `Bind`-computed result therefore has to
   be handed to the scan either by *moving* it out of the bind data — so the second
   `EXECUTE` finds an empty vector and returns **zero rows, silently** — or by
   copying it, paying for the whole result twice. Both `pcoa`/`unifrac_pcoa` and the
   progressive pair shipped with the first bug.
2. **`EXPLAIN` pays full price.** `EXPLAIN` binds without executing, so work in `Bind`
   runs for a query the user never ran. Measured on a 4,000-sample ordination:
   `EXPLAIN` took 0.644 s against 0.638 s to actually run the query. After moving it,
   0.000 s.
3. **The query cannot be cancelled.** Ctrl-C sets the context's interrupt flag,
   which only helps if something polls it. Nothing polls during `Bind`, so a
   multi-hour run is uninterruptible. Execution-time work can call
   `context.BlockingInterruptCheck()` between units, which also enforces
   `max_execution_time` (see `ProgressivePcoaExecute`); `IsInterrupted()` does not
   (`duckdb-engine-notes.md`, "Interrupts and `max_execution_time`").
4. **Nothing streams, and the result exists twice.** A `Bind` that computes everything
   must hand over a finished result, which the scan then re-materializes in its own
   row form. Driving the work from the scan instead lets rows go out as they are
   produced and keeps one copy.
5. **A prepared statement uses stale rows.** Rows a `Bind` reads from a relation are
   the rows as they were at `PREPARE`: an `INSERT`, `UPDATE` or `DELETE` before
   `EXECUTE` does not bind the statement again, so `EXECUTE` uses the old rows.

**What `Bind` legitimately does**: validate parameters, and resolve the output schema
— including rejecting a mis-shaped input. That last part does not require reading
data. `ProbeFeatureTableIdType` / `ProbeDistanceTableIdType`
(`unifrac_function_common`) are the pattern: a `LIMIT 0` probe proves the columns
exist and cast, and a catalog lookup gives the id type, with no rows read. So a
missing column or a mismatched id type still fails at bind, where a schema error
belongs, while errors about the *data* surface when the query runs.

Consequences to expect when you move work out of `Bind`: some errors change from
`BinderException` to `InvalidInputException` and are raised later (fine — assert on
the message, not the exception class), and per-execution work means an *unseeded*
function redraws on re-execution instead of replaying its first result (also fine,
and more correct).

`pcoa`, `unifrac_pcoa`, `progressive_pcoa_from_distances` and
`progressive_pcoa_from_unifrac` in `src/unifrac_pcoa_function.cpp` are the worked
examples; the progressive pair additionally shows the streaming form, where the scan
steps the computation one wave at a time.

### Adding a new COPY format
1. Create `copy_<format>.cpp` and header
2. Implement `CopyFunction` with `Bind()`, `InitGlobal()`, `Sink()`, `Finalize()`; a format whose records should be written on several threads uses the batch API instead (below)
3. Declare every option in a `copy_options` callback with `DeclareCopyOption` (`src/include/copy_option_parsing.hpp`), and read them in `Bind()` with that header's helpers, ending the if-chain with `ThrowUnreadCopyOption`. Without `copy_options`, DuckDB checks no option: an unknown one reaches `Bind()`, and a bare one arrives with no value.
4. Use `copy_format_common.cpp` utilities for buffering/compression
5. Register in `LoadInternal()`
6. Add to `MIINT_EXTENSION_SOURCES` ([build-system.md](build-system.md))
7. Create comprehensive SQL tests (basic, compression, edge cases)
8. Add its entry to `INVENTORY` in `test/cpp/test_FunctionInventory.cpp`: `batch writer` (it sets `execution_mode`, `prepare_batch` and `flush_batch`), `rebinds` with the registration its `plan` rebinds to, `rewrites to CSV`, or `exempt` with the reason it writes on one thread (it then sets none of those three). A format on the batch API (below) has an entry for each of its two registrations. `tests_duckdb` fails on a COPY format with no entry, or one whose callbacks contradict it; for `rebinds`, it checks that the named format is a registered `batch writer`, not that `plan` rebinds to it, which the format's own tests show.

#### Record writers on DuckDB's batch API

A COPY format that declares no `execution_mode` runs its whole pipeline on one thread ([duckdb-engine-notes.md](duckdb-engine-notes.md#copy-to)). The formats whose public registration plans through `SequenceCopyPlan` write through `prepare_batch`/`flush_batch` instead, so that with order off the query and the formatting run on every thread.

- **Two registrations.**
  - The public one (`fasta`), which `SequenceCopyFormatFunction` (`copy_format_common.hpp`) builds, has only `copy_options`, `extension` and a `plan` callback (`FastaCopyPlan`), which calls `SequenceCopyPlan`. Its `extension` names the files of `EXPORT DATABASE`, which reads it from the format the statement names, before any rebind. The callback adds `ROW_GROUP_SIZE 64` and `ROW_GROUP_SIZE_BYTES '8MB'`, each only when the statement has none of its own (why 8 MB: at `SEQUENCE_DEFAULT_BATCH_BYTES`). It then sets the format to the writer registration (`_miint_fasta`) and binds the statement again, which must be a different format ([duckdb-engine-notes.md](duckdb-engine-notes.md#copy-to)).
  - DuckDB checks the options against the public registration before calling `plan`, so an unknown option is reported against `FASTA`.
  - A path ending in `.fasta` reaches the callback too.
  - SAM, BAM and UBAM are the same: `sam`/`bam`/`ubam`, `_miint_sam`/`_miint_bam`/`_miint_ubam`.
- **The writer registration** has `copy_options` and `copy_to_bind`, plus:
  - `copy_to_initialize_global` and `copy_to_finalize`;
  - `prepare_batch` and `flush_batch`;
  - `execution_mode` and `extension`, which names partitioned and per-thread files.

  It has no `copy_to_initialize_local`, `copy_to_sink` or `copy_to_combine`: DuckDB calls them only for a format without `prepare_batch`, and in BATCH mode.
- **Mode** (`SequenceCopyExecutionMode`). REGULAR when insertion order is kept: one thread, the rows' order, and output byte-identical at any thread count when that order is both total and fixed: rows that tie on an `ORDER BY` come out of DuckDB's sort in either order, and under `PRESERVE_ORDER true` an aggregate hands on its groups in an order that can change from run to run, where a file's or a table's order does not. PARALLEL when it is not.
  - **Order is off by default**, unlike DuckDB's own formats: a sequence file's records are a set. `SequenceCopyPlan` binds the statement, and when the COPY gives no `PRESERVE_ORDER` and no `LOGICAL_ORDER_BY` sorts the rows its bound plan returns, sets the `LogicalCopyToFile`'s `preserve_order` to `DONT_PRESERVE_ORDER`. `SortsResult` walks down from the COPY through projections, filters and limits, and from a CTE's reference to its definition; a join, an aggregate or any other operator ends the walk, and a subquery in an expression binds as a join. The optimizer, which makes an `ORDER BY` with a `LIMIT` a top-N, has not run yet. It must decide there: `execution_mode` is told only "order kept: yes/no", which an `ORDER BY` and the default setting both make yes.
  - An `ORDER BY` that `SortsResult` finds reaches the COPY, and DuckDB keeps its order whatever `preserve_insertion_order` says ([duckdb-engine-notes.md](duckdb-engine-notes.md#copy-to)). One whose rows feed a join, an aggregate or an expression's subquery orders nothing the COPY writes, so order is off, as the user docs say.
  - Order is also off under `PRESERVE_ORDER false` (which drops an `ORDER BY`), for a source that declares `NO_ORDER`, and for `PARTITION_BY`/`PER_THREAD_OUTPUT`. `PRESERVE_ORDER true` keeps it.
  - The hidden writer registrations (`_miint_fasta` and so on) have no `plan` callback, so used directly they keep DuckDB's default.
  - Never BATCH: it holds each source batch whole before the writer sees it ([duckdb-engine-notes.md](duckdb-engine-notes.md#copy-to)), which for genome-length records is most of the input.
- **Invariants.**
  - `prepare_batch` runs concurrently and may be handed another file's global state, so it reads the bind data and only what is the same in every file and fixed once the file is initialized: for SAM/BAM, the header of headered output and the `REFERENCE_LENGTHS`/`SEQUENCE_DATA` the COPY read. UBAM reads the bind data alone.
  - `flush_batch` writes a batch's output in one call, under the global lock: FASTA/FASTQ's R1 and R2 text (the R2 file is created on its first write), SAM, BAM and UBAM's records in order. DuckDB calls it one batch at a time per file.
  - Cross-row checks travel with the batch: FASTA/FASTQ merge `saw_paired`/`saw_single` into the global state at flush, and `copy_to_finalize` checks them.
  - Data errors are raised in `prepare_batch` and name the record's `read_id`, or, for FASTA/FASTQ under `ID_AS_SEQUENCE_INDEX` with a NULL or no `read_id`, its `sequence_index`. FASTA/FASTQ raise the row checks in the first pass, and a quality score past `~` when the second pass formats the record; SAM/BAM raise every check while building the record, BAM's 32-bit limits included, and UBAM while reading the row, before it builds the record (BAM's 254-byte name and the `i` tag's 32-bit range included), so `flush_batch` writes every record it is given. Rows built only in `flush_batch` are checked (`Check`) before `prepare_batch` returns.
  - SAM, BAM and UBAM's write errors name the format and the file (`ThrowCopyWriteFailed`), and they check `sam_close` (`CloseSAMCopyFile`; why: [embedded-tools.md](embedded-tools.md#htslib-1221)).
- **Memory.** The prepared output sits outside DuckDB's buffer manager, so outside `memory_limit`, and each writer bounds it. FASTA/FASTQ: `prepare_batch` makes two passes over a batch. The first checks every row and sums each record's exact size (`Size`). The second formats into buffers of exactly that size, allocated by the batch (an owning `MemoryStream` needs a power-of-two capacity). Text longer than its size fails in `WriteData`, and text shorter is an internal error, so `Size` and `Write` cannot drift apart unnoticed. A batch whose text would exceed `SEQUENCE_DEFER_FORMAT_BYTES` (64 MiB) is not formatted there: `flush_batch` formats it, writing to the file each time `DEFAULT_COPY_FLUSH_SIZE` (1 MiB) has gathered. A record larger than that is held whole, so this bounds a batch of many records, not one record's text.
  - SAM/BAM: a record's size is known only once it is built, and DuckDB's byte cap does not see the reads `SEQUENCE_DATA` adds, so a batch's records have no bound from the cap. `prepare_batch` keeps each record as it is built, in a `RecordBuffer` (1 MiB blocks; each record 8-byte aligned, as BAM's integer fields need, and never moved), up to `SEQUENCE_DEFER_FORMAT_BYTES`. The record that passes it is dropped, the rows from it on are checked and kept, and `flush_batch` writes the kept records, then builds those rows again, writing each time 1 MiB has gathered. UBAM keeps its records the same way. Except for very short reads, whose batches the row cap keeps small, a record is smaller than the row the cap measures (about 1.5 bytes a base against 2), so a batch's records pass 64 MiB only under a larger cap, or for a single read of more than about 45 Mb.
- **Code.** `SequencePrepareBatch` and `SequenceFlushBatch` (`src/include/copy_fastx_common.hpp`) are templates over a writer's FORMAT:
  - `Visit` walks a chunk, checking rows and emitting records to the R1 or R2 stream;
  - `Size` returns a record's exact length as text;
  - `Write` appends a record's text;
  - `Check` raises the data error `Write` would, without writing, for a batch formatted only in `flush_batch`.

  `SequenceChunkReader` holds what FASTA and FASTQ read alike: the id and comment, `sequence1`/`sequence2` (as references into the vector, since a short string lives inside its `string_t`: [duckdb-engine-notes.md](duckdb-engine-notes.md#execution-format-vectors)), the R2 routing, and the NULL errors.

  `RecordPrepareBatch` and `RecordFlushBatch` (same header) are the one-stream writers' templates, over an ENCODER: `SetChunk`; `Encode(row, out)`, which checks the row and appends its record (`out.Reserve`); and `Check(row)`, which raises what `Encode` would. SAM and BAM share one, `SAMRecordEncoder` (`src/copy_sam.cpp`):
  - it builds the row into a `bam1_t`, then stores the `sam_format1` line, or the BAM core and data;
  - headered output's header is written at init, and every batch takes TIDs from one name → TID map, read with the relations once per COPY (`SAMCopyRelationsCache`);
  - headerless SAM gives each encoder a header of its own holding the references its batch meets (`BatchReferences`): RNAME and RNEXT print by name, so a batch's TIDs do not reach the bytes;
  - `flush_batch` writes record by record, so the BGZF blocks fall where writing each record with `sam_write1` puts them, whatever the batches (BAM through `WriteBAMRecord`, `sam_write1` on a `bam1_t` view of the stored record; gzip SAM with `bgzf_flush_try` then `bgzf_write`; plain SAM with `hwrite`). The htslib behavior behind these: [embedded-tools.md](embedded-tools.md#htslib-1221).

  UBAM has its own, `UBAMRecordEncoder` (`src/copy_ubam.cpp`): `Check` reads the row and raises its errors without building it; `Encode` then builds an unmapped `bam1_t` with its `RG:Z` and `TAGS`. Its header (`@HD` and the optional `@RG`) is written at init. BAM and UBAM store a record with `StoreBAMRecord` and write it with `WriteBAMRecord` (`copy_format_common`).
- **The cap's semantics.** A batch closes at whichever cap it reaches first; only `ROW_GROUP_SIZE_BYTES` cuts a chunk, and the batch keeps the row that crosses it: [duckdb-engine-notes.md](duckdb-engine-notes.md#copy-to).
- **Tests to copy.**
  - `test/sql/copy_fastx_bytes.test`: the md5 of each output, pinned at 1 and 8 threads.
  - `test/sql/copy_fastx_batches.test`: the cap, observed in DuckDB's `PhysicalOperator` log; batches over 64 MiB against small ones; paired and single-end rows in different batches; errors; short reads against text built in SQL; the registrations.
  - `test/sql/copy_fastx_parallel.test`: from a source that can be scanned in parallel, input order with `PRESERVE_ORDER true` (which tells REGULAR from PARALLEL), an `ORDER BY`'s order with no option, and record multisets, mates and partitions with order off.
  - `test/cpp/test_CopySequenceOrder.cpp` (`tests_duckdb`): the mode DuckDB plans for each COPY (`PhysicalCopyToFile::parallel`), with and without an `ORDER BY` and `PRESERVE_ORDER`, which no SQL test can see: a COPY that runs on all threads can still write in order. At 20,000 rows DuckDB's sort hands its rows on in order even to a COPY on all threads, so an SQL test that an `ORDER BY` is kept needs more rows (the FASTA case in `copy_fastx_parallel.test` and the BAM case in `copy_sam_parallel.test` sort 200,000).
  - `test/cpp/test_CopySequenceDeferral.cpp` (`tests_duckdb`): which batches are formatted in `flush_batch`, which no SQL test can see.
  - SAM/BAM's counterparts: `copy_sam_bytes.test`, `copy_sam_batches.test` (with batches over 64 MiB from `SEQUENCE_DATA`, and data errors raised before any batch is written), `copy_sam_parallel.test` and `test_CopyRecordDeferral.cpp`; and `test_CopySamWriteFailure.cpp`, a failed write or close under a lowered `RLIMIT_FSIZE`.
  - UBAM's: `copy_ubam_bytes.test`, `copy_ubam_batches.test` (with the `EXPORT DATABASE` file name, which the public registration's `extension` gives), `copy_ubam_parallel.test` (with `read_fastx` over several files) and `copy_ubam_tag_checks.test`; `test_CopySequenceOrder.cpp` and `test_CopySamWriteFailure.cpp` cover it too.

### Adding scalar/aggregate functions
1. Implement in appropriate source file
2. Create a static `Register()` method
3. Call `Register()` in `LoadInternal()`
4. Add SQL and/or C++ tests
