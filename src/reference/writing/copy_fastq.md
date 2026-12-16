<!-- manual:kind copy -->
<!-- manual:names fastq -->
### FASTQ

<!-- manual:summary -->
Write query results to FASTQ format files. Requires `read_id`, `sequence1`, and `qual1` columns from `read_fastx` output.

<!-- manual:example -->
```sql
COPY (SELECT * FROM 'input.fastq')
TO 'output.fastq' (FORMAT FASTQ);
```

The writer treats the NULL mate columns from a single-end read as single-end input. Set `INCLUDE_COMMENT true` to preserve FASTQ header comments on a round trip.

**Required columns:**

- `read_id` (VARCHAR, BIGINT, or UUID): Sequence identifier. `BIGINT` is stringified to decimal and `UUID` to its canonical 36-char lowercase form; the record name on disk is always text. Round-trip via `read_fastx` returns `read_id` as `VARCHAR` (the `BIGINT`/`UUID` type is not preserved on disk — recover it with e.g. `read_id::BIGINT`). A NULL `read_id` is an error, except with `ID_AS_SEQUENCE_INDEX`, which does not write it: the column may then be NULL or left out.
- `sequence1` (VARCHAR): DNA/RNA sequence
- `qual1` (`UTINYINT[]`): Decoded Phred scores for R1

**Optional columns:**

- `comment` (VARCHAR): Comment line (only included if `INCLUDE_COMMENT=true`). Note this defaults to **false**, so a `read_fastx` → `COPY` round trip drops the comment unless you pass `INCLUDE_COMMENT true`. For Illumina data the comment carries the read number, filter flag and index (`1:N:0:ATCACG`), so pass it when a faithful round trip matters.
- `sequence_index` (BIGINT): Used as identifier if `ID_AS_SEQUENCE_INDEX=true`; the `read_id` is then not written, and may be NULL or left out
- `sequence2` (VARCHAR): Second read for paired-end data
- `qual2` (`UTINYINT[]`): Decoded Phred scores for R2

**COPY options**

| Option | Default | Purpose |
| --- | --- | --- |
| `QUAL_OFFSET` | `33` | Encode quality scores with offset `33` or `64`. |
| `INCLUDE_COMMENT` | `false` | Include the comment from the input. |
| `ID_AS_SEQUENCE_INDEX` | `false` | Use `sequence_index` as the identifier. |
| `INTERLEAVE` | `false` | Write paired reads into one file. Incompatible with `{ORIENTATION}`. |
| `COMPRESSION` | Auto | Infer gzip from the `.gz` extension or set explicitly. |
| `COMPRESSION_LEVEL` | `1` | Set the local gzip compression level from `0` to `9`. |
| `ROW_GROUP_SIZE` | `64` | Rows in each batch DuckDB hands the writer. See "Threads, order and memory" below. |
| `ROW_GROUP_SIZE_BYTES` | `'8MB'` | Bytes in each batch, as DuckDB measures the rows. See "Threads, order and memory" below. |

**Compression**

Local gzip output uses BGZF (block gzip via HTSlib), which standard gzip tools can read. It uses DuckDB's thread count, does not change the record order (see "Threads, order and memory" below), supports block indexing, and runs about 10× faster than single-threaded gzip on multi-core hosts. Lower compression levels are faster and produce larger files. Remote targets, and every target in WASM, use single-threaded gzip. `COMPRESSION_LEVEL` is available only for local gzip output, so not in WASM.

**Single-end vs paired-end output:**

You do not need to project away `sequence2`/`qual2` or pre-declare whether the data is paired. `read_fastx` always emits `sequence2`/`qual2` (NULL for single-end), and the writer decides per record from whether those values are NULL:

- **`{ORIENTATION}` in the path** selects **split** output: R1 → the `R1` file, R2 → the `R2` file. Every `{ORIENTATION}` in the path is replaced. If the data turns out to be entirely single-end, only the R1 file is written (no empty R2 file is created).
- **No `{ORIENTATION}`** selects a **single file**. Single-end data is written as-is. Paired-end data is interleaved only if `INTERLEAVE=true`.
- A record is **paired** when both `sequence2` and `qual2` are non-NULL, and **single-end** when both are NULL. A single COPY must be all one or all the other.

The writer fails loud (rather than guessing or silently dropping data) when:

- paired data is sent to a single-file path without `INTERLEAVE=true` (add `{ORIENTATION}` to split, or `INTERLEAVE=true` to interleave),
- `{ORIENTATION}` is combined with `INTERLEAVE=true` (contradictory),
- `sequence2` and `qual2` disagree on NULL-ness within a record, or
- the input mixes single-end and paired-end records.

An error about a record's data names its `read_id` (`read_id 'r1'`) or, with `ID_AS_SEQUENCE_INDEX` and a NULL or no `read_id`, its `sequence_index` (`sequence_index 7`, or `read_id NULL` when that is NULL too): a NULL `sequence1`, `qual1` or (with `ID_AS_SEQUENCE_INDEX`) `sequence_index`; a NULL quality score; a score that would encode past `~` (126); a quality length that does not match the sequence; `sequence2` and `qual2` disagreeing on NULL; a paired record with nowhere to put R2.

**Threads, order and memory:**

- **No record order, by default.** Unless the query has an `ORDER BY`, the query and the writer use all of DuckDB's threads, and the records come out in an order that can change from run to run (DuckDB's own formats keep the order rows come in). Mates stay together: an interleaved file has each R2 right after its R1, and split R1/R2 files stay in step.
- **Write a pair's files in one COPY**, with `{ORIENTATION}` or `INTERLEAVE`. Two COPYs, one for R1 and one for R2, write each file in its own order, and the files stay in step only if both have the same `ORDER BY`, or both say `PRESERVE_ORDER true`.
- **An `ORDER BY` keeps its order when it sorts the rows written**: one at the end of the query, or at the end of a subquery or CTE that the query selects from, with nothing after it but `WHERE`, `LIMIT` and the select list (none of them holding a subquery). The writer runs on one thread; the sort still uses all threads. An `ORDER BY` whose rows feed a join, an aggregate, or an `IN`, `EXISTS` or scalar subquery sorts nothing the COPY writes, and the COPY runs on all threads.
- **The file is the same whatever `threads` is set to only when no two rows tie on the `ORDER BY`.** Rows that tie come out of DuckDB's sort in either order, so add a column that tells them apart, such as `read_id`.
- **`PRESERVE_ORDER true` keeps the order the rows come in**, without sorting: the input file's own order, for instance, or a table's. Records are written in the query's order, on one thread. The file is the same whatever `threads` is set to only when that order is fixed, as a file's or a table's is: an aggregate hands on its groups in an order that can change with `threads` and from run to run. The work that feeds the COPY directly runs on that thread too; work behind a sort, an aggregate or a join's build side still uses all threads.
- **`PRESERVE_ORDER false` drops an `ORDER BY`**, and the records come out unsorted. `SET preserve_insertion_order` makes no difference to these writers: an `ORDER BY` that sorts the rows written reaches the COPY, and DuckDB keeps its order whatever the setting.
- `PARTITION_BY` and `PER_THREAD_OUTPUT` always use all threads, and name their files `data_0.fastq` and so on (`data_0.fastq.gz` with gzip).
- **Batches.** DuckDB hands the writer its rows in batches. Unless the COPY sets them, `ROW_GROUP_SIZE 64` and `ROW_GROUP_SIZE_BYTES '8MB'` are added; a value given replaces its default, and the other default stays. A batch ends at whichever it reaches first: `ROW_GROUP_SIZE` rows (a pair is one row), or `ROW_GROUP_SIZE_BYTES`, measured as DuckDB's in-memory size of the rows rather than the text written. A batch can pass either: DuckDB adds rows a chunk at a time and cuts a chunk only at the byte cap, and keeps the row that crosses it. `FORMAT _miint_fastq`, the writer behind `FORMAT FASTQ`, adds no defaults. How a batch is written: [architecture notes](internals/architecture.md#record-writers-on-duckdbs-batch-api).
- **Memory.** The writer's text buffers sit outside DuckDB's `memory_limit`; the rows themselves are held by DuckDB and counted against it.

**More examples**

```sql
-- Paired-end interleaved output (single file)
COPY (SELECT * FROM read_fastx('R1.fastq', sequence2 = 'R2.fastq'))
TO 'output.fastq' (FORMAT FASTQ, INTERLEAVE true);

-- Paired-end split files (the {ORIENTATION} placeholder selects split output)
COPY (SELECT * FROM read_fastx('R1.fastq', sequence2 = 'R2.fastq'))
TO 'output_{ORIENTATION}.fastq' (FORMAT FASTQ);

-- Single-end data with {ORIENTATION} simply writes the R1 file (output_R1.fastq.gz)
COPY (SELECT * FROM read_fastx('input.fastq'))
TO 'output_{ORIENTATION}.fastq.gz' (FORMAT FASTQ, COMPRESSION gzip);

-- Compressed output with custom quality offset
COPY (SELECT * FROM read_fastx('input.fastq'))
TO 'output.fastq.gz' (FORMAT FASTQ, QUAL_OFFSET 33, COMPRESSION gzip);

-- Use sequence index as identifier
COPY (SELECT * FROM read_fastx('input.fastq'))
TO 'output.fastq' (FORMAT FASTQ, ID_AS_SEQUENCE_INDEX true);

-- Filter on all threads; the records come out in no fixed order, each R2 file in step with its R1
COPY (SELECT * FROM read_fastx('R1.fastq.gz', sequence2 = 'R2.fastq.gz') WHERE length(sequence1) >= 100)
TO 'filtered_{ORIENTATION}.fastq.gz' (FORMAT FASTQ);

-- Records sorted by name
COPY (SELECT * FROM read_fastx('input.fastq') ORDER BY read_id)
TO 'sorted.fastq' (FORMAT FASTQ);

-- Records in the input files' own order, without sorting
COPY (SELECT * FROM read_fastx('run_*.fastq.gz'))
TO 'all_runs.fastq.gz' (FORMAT FASTQ, PRESERVE_ORDER true);
```
