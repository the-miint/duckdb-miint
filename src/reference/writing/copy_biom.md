<!-- manual:kind copy -->
<!-- manual:names biom -->
<!-- manual:requires HDF5 -->
### BIOM

<!-- manual:summary -->
Write query results to BIOM (Biological Observation Matrix) format files. BIOM is an HDF5-based format commonly used for representing OGU/OTU/ASV tables in microbiome analyses.

**Required columns:**

| Column | Type | Description |
| --- | --- | --- |
| `feature_id` | VARCHAR, BIGINT or UUID | Feature/OGU/OTU/ASV identifier |
| `sample_id` | VARCHAR, BIGINT or UUID | Sample identifier |
| `value` | DOUBLE | Abundance/count value |

An id is written as its text, as `read_id` is elsewhere: BIGINT in decimal, UUID in the lowercase hyphenated form. `read_biom` returns ids as VARCHAR. A column of another type is refused when the COPY is planned, with an error naming the column. An untyped decimal literal such as `45.0` is DECIMAL, so cast a literal `value` to DOUBLE.

BIOM is written to local files only; a remote target is refused. `PARTITION_BY` and `PER_THREAD_OUTPUT` write `.biom` files, each a complete table of its own rows: one per thread, and one or more per partition (DuckDB starts another file for a partition when more partitions are open than `partitioned_write_max_open_files`), so a (feature, sample) pair can be split across files. DuckDB leaves the partition columns out of the rows it writes unless `WRITE_PARTITION_COLUMNS true`, so partitioning by `sample_id` or `feature_id` needs it.

A target file that already exists is refused, and so is one made between `PREPARE` and `EXECUTE`; the file is left as it was. The error is `Cannot overwrite existing file`, or one ending `File exists` when DuckDB does not bind the COPY again at `EXECUTE`. `USE_TMP_FILE true`, which has DuckDB rename a temporary file over the target, is refused when the COPY runs. With `PARTITION_BY` or `PER_THREAD_OUTPUT` and `OVERWRITE_OR_IGNORE`, a file of the same name already in the directory is replaced, as that option asks. A write that fails partway, on a full disk for example, fails the COPY with an IO Error naming the file, the HDF5 call that failed and the system's reason, such as `No space left on device`, and DuckDB removes the file the failed COPY created.

**Parameters:**

- `COMPRESSION` (default: 'gzip'): HDF5's compression of the datasets inside the file, `'gzip'` or `'gz'` (deflate level 4, h5py's default), or `'none'` or `'uncompressed'`, in any case. Any other value, zstd included, is refused. The `.biom` file itself is always HDF5, never gzip, whatever its name.
- `ID` (default: 'No Table ID'): Custom table identifier for BIOM metadata
- `GENERATED_BY` (default: 'miint'): Tool/version string for provenance tracking

`ID` may be empty (`ID ''`), which writes an empty attribute. An empty `GENERATED_BY` is refused, because biom-format rejects a file whose generated-by is empty.

**Behavior:**

- **Automatic deduplication**: Duplicate (feature_id, sample_id) pairs are automatically summed
- **Zeros**: A cell whose value, after duplicates are summed, is exactly zero (`0.0` or `-0.0`) is left out, as the sparse format leaves it implicit. Every other value is written, as biom-format writes it: negative, tiny (such as `1e-12`), NaN and infinite values alike. Duplicates are summed in no fixed order with no tolerance, so the last bits of a sum can differ between runs, and duplicates that cancel only in exact arithmetic, such as `0.1`, `0.2` and `-0.3`, leave a rounding residue (here of order `1e-17`) that is written
- **Ordering**: Feature and sample IDs appear in order of first occurrence in the input data
- **NULL handling**: NULL values in any required column cause an error
- **Table type**: The file's `type` is always "OTU table", one of the types the BIOM spec lists, so `biom validate-table` accepts the file. It does not describe what the table holds

**Examples:**
<!-- manual:example -->
```sql
-- Basic BIOM output from Woltka results
COPY (
    SELECT * FROM woltka_ogu('my_alignments', 'read_id', sample_id := 'sample_id')
) TO 'ogu_table.biom' (FORMAT BIOM);

-- With HDF5 gzip compression (recommended)
COPY (
    SELECT * FROM woltka_ogu('my_alignments', 'read_id', sample_id := 'sample_id')
) TO 'ogu_table.biom' (FORMAT BIOM, COMPRESSION 'gzip');

-- With custom metadata
COPY (
    SELECT * FROM woltka_ogu('my_alignments', 'read_id', sample_id := 'sample_id')
) TO 'ogu_table.biom' (FORMAT BIOM,
                       COMPRESSION 'gzip',
                       ID 'MyStudy_16S',
                       GENERATED_BY 'DuckDB-MIINT v1.0 + Woltka algorithm');

-- Export filtered high-quality alignments
CREATE VIEW high_qual AS
    SELECT *, 'sample1' AS sample_id
    FROM read_alignments('sample1.bam')
    WHERE mapq >= 30 AND alignment_is_primary(flags);

COPY (
    SELECT * FROM woltka_ogu('high_qual', 'read_id', sample_id := 'sample_id')
) TO 'high_qual.biom' (FORMAT BIOM, COMPRESSION 'gzip');

-- Convert any compatible table to BIOM format
CREATE TABLE feature_counts AS
SELECT * FROM (VALUES
    ('OGU_001', 'Sample_A', 45.0::DOUBLE),
    ('OGU_001', 'Sample_B', 32.0::DOUBLE),
    ('OGU_002', 'Sample_A', 18.0::DOUBLE),
    ('OGU_002', 'Sample_B', 27.0::DOUBLE)
) AS t(feature_id, sample_id, value);

COPY (SELECT * FROM feature_counts)
TO 'counts.biom' (FORMAT BIOM, COMPRESSION 'gzip');

-- Process multiple BAM files and export
CREATE VIEW all_samples AS
    SELECT *, 'sample1' AS sample_id FROM read_alignments('sample1.bam')
    UNION ALL BY NAME
    SELECT *, 'sample2' AS sample_id FROM read_alignments('sample2.bam')
    UNION ALL BY NAME
    SELECT *, 'sample3' AS sample_id FROM read_alignments('sample3.bam');

COPY (
    SELECT * FROM woltka_ogu('all_samples', 'read_id', sample_id := 'sample_id')
) TO 'all_samples.biom' (FORMAT BIOM, COMPRESSION 'gzip');

-- Export single-sample results (add sample_id column)
COPY (
    SELECT feature_id, 'MySample' AS sample_id, value
    FROM woltka_ogu('my_alignments', 'read_id')
) TO 'single_sample.biom' (FORMAT BIOM);
```

**Deduplication behavior:**
```sql
-- Duplicates are automatically summed
CREATE TABLE with_dups AS
SELECT * FROM (VALUES
    ('F1', 'S1', 10.0::DOUBLE),
    ('F1', 'S1', 5.0::DOUBLE),   -- Same feature + sample
    ('F2', 'S1', 8.0::DOUBLE)
) AS t(feature_id, sample_id, value);

COPY (SELECT * FROM with_dups)
TO 'merged.biom' (FORMAT BIOM);

-- Result: F1,S1,15.0 and F2,S1,8.0 (duplicates merged)

-- Zeros are removed
CREATE TABLE with_zeros AS
SELECT * FROM (VALUES
    ('F1', 'S1', 10.0::DOUBLE),
    ('F1', 'S2', 0.0::DOUBLE),   -- Zero value
    ('F2', 'S1', 8.0::DOUBLE)
) AS t(feature_id, sample_id, value);

COPY (SELECT * FROM with_zeros)
TO 'sparse.biom' (FORMAT BIOM);

-- Result: Only F1,S1,10.0 and F2,S1,8.0 (zero removed)
```

**Compatibility:**

- Output files are compatible with:
    - QIIME2 (qiime tools import --type FeatureTable[Frequency])
    - phyloseq (import_biom)
    - biom-format Python package
    - The `read_biom()` function in this extension

**Notes:**

- BIOM format uses HDF5, which provides efficient storage for sparse matrices
- The format automatically handles very large feature/sample counts
- Feature and sample metadata columns are not currently supported (data only)
- The output follows BIOM format specification v2.1
