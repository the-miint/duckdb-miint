# Per-sample table functions

A family of miint table functions accept a `sample_id` named parameter that partitions an input relation by a column and runs the function's pipeline once per distinct sample value. The output gains a prepended sample column whose type matches the source column.

Every C++ table function with a `sample_id` named parameter uses the pattern (`AddNamedParameter(…, "sample_id", …)` finds them).

## The macro exception

`genome_coverage_per_sample` solves the same problem but **cannot** use this helper, because it is a SQL table macro rather than a C++ table function. A macro cannot vary its output schema by parameter, so the sample column cannot be conditionally prepended; it cannot delegate to a non-sample sibling, because that sibling's input has no sample column; and it cannot inject a constant column into a `query_table()` reference. It is therefore a deliberate second pattern — a *separate macro* (`genome_coverage_per_sample`, sibling to `genome_coverage`) that requires a column literally named `sample_id`, rather than a named parameter naming an arbitrary column.

What a reader should know about the divergence:

- The sample column name is fixed at `sample_id`. There is no equivalent of `sample_id := 'my_col'`.
- There is no bind-time validation, so a missing `sample_id` column surfaces as a generic DuckDB binder error rather than `sample_id column '<X>' not found`.
- NULL rejection **is** implemented, reusing this family's error substring (`NULL values in sample_id column 'sample_id'`), so what a caller sees matches the rest of the extension.

If you need per-sample behavior on a new *macro*, follow that sibling-macro shape. If you are writing a C++ table function, use the helper below — do not copy the macro approach.

## The helper

`src/include/per_sample_table_function.hpp` exposes a small, opinionated API. Callers use it to check the sample column at bind, to find the samples in `InitGlobal`, and to claim them atomically during execution; everything else — the non-sample branch, data loading, result buffering, chunk emission — stays in the caller.

```cpp
struct PerSampleBindInfo {
    string sample_id_col;
    LogicalType sample_id_type;
    string source_relation;
    string fn_label;
};

void BindSampleColumn(Connection &conn, const string &source, const string &sample_id_col,
                      const std::vector<std::string> &reserved_lowercase_output_names,
                      const string &fn_label, PerSampleBindInfo &out);

struct PerSampleGlobalState : GlobalTableFunctionState {
    vector<Value> sample_values;
    atomic<idx_t> next_sample_idx{0};
    idx_t max_threads = 1;
    idx_t MaxThreads() const override { return max_threads; }
};

void InitPerSampleGlobal(ClientContext &context, Connection &conn, const PerSampleBindInfo &info,
                         PerSampleGlobalState &gstate, idx_t max_threads_hint = 0);

bool ClaimNextSample(PerSampleGlobalState &gstate, idx_t &out_idx);
```

### Why the samples are found in `InitGlobal`

`BindSampleColumn` reads no rows: a `LIMIT 0` probe proves the column exists and gives its type, which is all the output schema needs. The `SELECT DISTINCT` that finds the samples runs in `InitPerSampleGlobal`, once per execution. Found at bind, the list would be fixed at `PREPARE`, and every `EXECUTE` of that statement would silently ignore a sample inserted since ([Do the work in `InitGlobal` / `Execute`](architecture.md#no-work-in-bind)). The cost is that the NULL and no-samples errors are raised when the query runs, not when it is bound. DuckDB does not know the relation a string argument names, so it does not bind the statement again when that relation changes; `InitPerSampleGlobal` also refuses a sample column whose type has changed since bind (`CheckBoundType`), rather than emit values of the new type under the old one.

### Error strings

All helper-thrown errors are prefixed with `<fn_label>: `. Tests assert on these substrings, all of which come from the helper (`sample_id column '<X>' not found`, `sample_id column name must not be empty`, `NULL values in sample_id column '<X>'`, `sample_id column '<X>' has no non-NULL values`, `collides with an output column`, `is <T> now but was <U> when the statement was bound`). When adding a new per-sample function, reuse the same substrings in tests — they will all come out of the helper.

### Thread-safety knob

`max_threads_hint` controls the concurrency cap:

- `0` (default): use the DuckDB scheduler's thread count, clamped to the number of samples found. Use when the per-sample backend is re-entrant.
- `1`: force serial execution. Use when the backend has a process-wide mutex (MAFFT), where more threads would only queue behind it, or when one backend instance serves every sample and must be called from one thread at a time (`detect_chimera_uchime`'s `VsearchChimeraWrapper::detect_batch`).
- `N > 1`: cap to `min(N, samples found, db_threads)`. Use if a backend has limited internal parallelism.

## Adding per-sample support to a new function

Three steps.

### 1. Named parameter + bind-time column check

```cpp
AddNamedParameter(tf, "sample_id", LogicalType::VARCHAR);  // miint_named_parameter.hpp
```

```cpp
auto sample_it = input.named_parameters.find("sample_id");
if (sample_it != input.named_parameters.end()) {
    data->has_sample_id = true;
    data->sample_info.sample_id_col = sample_it->second.GetValue<string>();
}

if (data->has_sample_id) {
    auto conn = MakeReadOnlyHelperConnection(context);
    BindSampleColumn(conn, data->input_table, data->sample_info.sample_id_col,
                     /*reserved=*/ {/* lowercase output column names */},
                     "<fn_name>", data->sample_info);

    names.emplace_back(data->sample_info.sample_id_col);
    return_types.push_back(data->sample_info.sample_id_type);
}
```

Store `PerSampleBindInfo sample_info` in the Data struct — not its fields individually: `InitPerSampleGlobal` takes the whole struct.

### 2. Global / local state

Inherit the GlobalState from `PerSampleGlobalState`; initialize it at `InitGlobal`, which finds the samples, on the same kind of connection Bind used:

```cpp
if (data.has_sample_id) {
    auto conn = MakeReadOnlyHelperConnection(context);
    InitPerSampleGlobal(context, conn, data.sample_info, *gstate,
                        /*max_threads_hint=*/0 /* or 1 for non-re-entrant backends */);
} else {
    gstate->max_threads = 1;
    // ... existing non-sample setup ...
}
```

Provide a `LocalState` with a `unique_ptr<Connection> conn` (for the per-thread data load) and whatever per-sample result buffer the function needs. The Connection is only allocated in the sample_id path.

### 3. Per-sample Execute loop

Template the callers follow:

```cpp
while (true) {
    if (lstate.current_row < lstate.results.size()) {
        EmitRows(/* ... */);  // emit a chunk from the per-sample buffer
        return;
    }
    idx_t sample_idx;
    if (!ClaimNextSample(gstate, sample_idx)) {
        output.SetChildCardinality(0);
        return;
    }
    lstate.sample_value = gstate.sample_values[sample_idx];
    // Load this sample's rows and run the algorithm. Use the per-thread lstate.conn.
    lstate.results = RunAlgorithmForSample(*lstate.conn, data, lstate.sample_value);
    lstate.current_row = 0;
}
```

When emitting, the sample column at output position 0 should be filled via a ConstantVector reference — constant across the chunk, zero-copy:

```cpp
output.data[0].Reference(lstate.sample_value);
```

Avoid the per-row `SetValue` anti-pattern; a 2048-row chunk would otherwise do 2048 string-interning operations for the sample column alone.

## Per-sample data loading

Two loader patterns are in use:

**SQL transpile** (`massql`, `woltka_ogu`). The function's per-sample SQL is wrapped by `CREATE OR REPLACE TEMP VIEW __<fn>_per_sample AS SELECT * FROM <src> WHERE <col> = <literal>` on the thread's Connection, then the existing SQL runs against the view. The TEMP VIEW is scoped to the connection, so parallel threads don't collide despite the shared name.

**In-memory load** (`deblur`, `align_mafft`, `uchime_denovo`, `uchime_ref`). The function pulls rows directly:
- `deblur` and `uchime_denovo` run custom `SELECT … WHERE <sample_predicate> ORDER BY <ordering>` queries.
- `align_mafft` uses `LoadSingleEndSequences(Connection&, table, fn, strict, where_sql)` — an overload that accepts a caller-owned Connection and an arbitrary WHERE clause. Existing callers that don't want a predicate keep the original `ClientContext&` overload.
- `uchime_ref` streams queries lazily via `QuerySequenceStream(Connection&, table, schema, batch_size)` — an overload that uses the caller's Connection so the TEMP VIEW and the stream share a session (the view isn't visible otherwise).

All per-sample predicates use `CAST(<col> AS VARCHAR) = CAST(<literal> AS VARCHAR)`. This is correct for VARCHAR, integer, and date sample IDs. **DECIMAL sample IDs are not supported**: DuckDB's VARCHAR cast preserves trailing zeros (`3.500`) while `Value::ToSQLString()` strips them (`3.5`), so equality silently misses rows. If DECIMAL sample IDs become a requirement, switch every call site to type-aware literal binding.

## Reserved output-column names

Each caller passes a list of lowercase output column names that the `sample_id` column must not collide with (case-insensitive). This prevents the output from having two columns with the same name.

Each caller's list is its own fixed output columns, at its `BindSampleColumn` call. `massql` passes `{}`: it has no fixed output schema, and Bind infers it by running the pipeline for a NULL sample, which matches no rows.

Input-column collisions (e.g. `sample_id := 'sequence1'`) are intentionally *not* rejected. The user picks their own foot, but there's no ambiguity in the output.

## Testing

Each new per-sample function gets a `test/sql/<fn>_sample_id.test` covering:
1. Missing column → `sample_id column '<name>' not found`
2. Empty string → `sample_id column name must not be empty`
3. NULL values → `NULL values in sample_id column '<name>'`
4. Empty relation filter → `has no non-NULL values`
5. Output-column collision (case-insensitive) → `collides with an output column`
6. Happy path with two samples — verify isolation and output schema
7. Integer-typed sample_id round-trips
8. Single-sample equivalence vs. the non-sample path
9. `PRAGMA threads=4` parallelism cycle — exercises the atomic claim
10. A prepared statement: a sample inserted after `PREPARE` appears at `EXECUTE`, and a second `EXECUTE` still returns every sample

The helper's refusal of a sample column retyped since `PREPARE` (`is <T> now but was <U> when the statement was bound`) is the same in every caller, and is tested once, in `deblur_sample_id.test`.

`massql_sample_id.test` and `deblur_sample_id.test` are canonical references for layout.
