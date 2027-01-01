<!-- manual:requires HDF5 -->
### BIOM

<!-- manual:summary -->
Read BIOM (Biological Observation Matrix) files.

Reading them needs a build that includes [HDF5 support](installation.md#optional-feature-flags).

**Basic example:**

<!-- manual:example -->
```sql
SELECT * FROM 'observations.biom';
```

<!-- manual:parameters -->
#### BIOM parameters

- `filename` (VARCHAR or VARCHAR[]): Path to BIOM file(s) or glob pattern (e.g., `'data/*.biom'`)
    - **Glob patterns**: When a single VARCHAR contains glob characters (`*`, `?`, `[`), files are expanded and sorted alphabetically
    - **Arrays**: VARCHAR[] elements are treated as literal paths (no glob expansion)
- `include_filepath` (BOOLEAN, optional, default false): Add filepath column to output
- `include_index` (BOOLEAN, optional, default false): Add `sample_index` and `feature_index`, each cell's 0-based positions in its file's sample and feature id lists (as [`read_biom_ids`](#read_biom_idspath) gives them). Only the columns a query reads are built, so selecting the indices in place of the ids skips the id text. NULL is an error

<!-- manual:columns -->
#### BIOM output columns

| Column | Type | Description |
| --- | --- | --- |
| `sample_id` | VARCHAR | Sample identifier |
| `feature_id` | VARCHAR | Feature/OGU/OTU/ASV identifier |
| `value` | DOUBLE | Abundance/count value |
| `sample_index`, `feature_index` | INTEGER, optional | Positions in the file's id lists when include_index=true |
| `filepath` | VARCHAR, optional | File path when include_filepath=true |

<!-- manual:notes -->
#### How BIOM files are read

- Reads BIOM format v2.1 files (HDF5-based)
- Returns data in sparse COO (coordinate) format: one row per (sample, feature, value) entry the file stores, as it stores it. A table biom-format writes stores only nonzero counts; an explicit zero or a cell stored twice, as another writer may store them, is returned as stored, not dropped or summed
- Reads up to 4 files at a time, one thread per file
- Supports reading multiple files which are concatenated in the output
- A missing file and a file that is not BIOM are refused (`File not found: <file>`, `File is not a BIOM file: <file>`), and so is stdin (`read_biom: stdin is not supported`): HDF5 reads a file at random offsets. A file HDF5 cannot open or read, being unreadable or damaged, is refused with the file and HDF5's reason (`read_biom: cannot read '<file>': H5Fopen failed: truncated file ...`)

<!-- manual:examples -->
#### Query BIOM tables

<!-- manual:example -->
```sql
-- Read single BIOM file
SELECT * FROM read_biom('ogu_table.biom');

-- Read multiple BIOM files
SELECT * FROM read_biom(['sample1.biom', 'sample2.biom', 'sample3.biom']);

-- Read all BIOM files matching a glob pattern (sorted alphabetically)
SELECT * FROM read_biom('results/*.biom', include_filepath=true);

-- Glob pattern for batch processing
SELECT sample_id, SUM(value) as total_count
FROM read_biom('batches/batch_*.biom')
GROUP BY sample_id;

-- Include source filepath for each record
SELECT * FROM read_biom('ogu_table.biom', include_filepath=true);

-- Aggregate counts per sample
SELECT sample_id, SUM(value) as total_count
FROM read_biom('ogu_table.biom')
GROUP BY sample_id
ORDER BY total_count DESC;

-- Aggregate counts per feature
SELECT feature_id, SUM(value) as total_abundance
FROM read_biom('ogu_table.biom')
GROUP BY feature_id
ORDER BY total_abundance DESC
LIMIT 10;

-- Filter for specific samples
SELECT feature_id, value
FROM read_biom('ogu_table.biom')
WHERE sample_id IN ('Sample1', 'Sample2', 'Sample3')
ORDER BY value DESC;

-- Count unique features per sample
SELECT sample_id, COUNT(DISTINCT feature_id) as n_features
FROM read_biom('ogu_table.biom')
GROUP BY sample_id;

-- Join with metadata table
CREATE TABLE sample_metadata AS
SELECT 'Sample1' as sample_id, 'Control' as group
UNION ALL SELECT 'Sample2', 'Treatment'
UNION ALL SELECT 'Sample3', 'Treatment';

SELECT sm.group, b.feature_id, SUM(b.value) as group_total
FROM read_biom('ogu_table.biom') b
JOIN sample_metadata sm ON b.sample_id = sm.sample_id
GROUP BY sm.group, b.feature_id
ORDER BY sm.group, group_total DESC;

-- Round-trip: read BIOM, filter, write back to BIOM
COPY (
    SELECT sample_id, feature_id, value
    FROM read_biom('input.biom')
    WHERE value >= 10.0  -- Filter low abundance features
) TO 'filtered.biom' (FORMAT BIOM, COMPRESSION 'gzip');

-- Convert BIOM to CSV
COPY (
    SELECT * FROM read_biom('ogu_table.biom')
    ORDER BY sample_id, feature_id
) TO 'ogu_table.csv' (HEADER, DELIMITER ',');

-- Read multiple files and track source
SELECT filepath, sample_id, COUNT(*) as n_features, SUM(value) as total_count
FROM read_biom(['batch1.biom', 'batch2.biom', 'batch3.biom'], include_filepath=true)
GROUP BY filepath, sample_id
ORDER BY filepath, sample_id;
```

<!-- manual:notes -->
#### BIOM compatibility and performance

**Compatibility:**

- Reads BIOM files created by:
    - QIIME2 (FeatureTable exports)
    - biom-format Python package
    - Woltka
    - This extension's `COPY ... FORMAT BIOM`
- Follows BIOM format specification v2.1
- Only supports HDF5-based BIOM files (not JSON format)

**Performance:**

- Efficiently handles large sparse matrices
- Parallel processing enabled by default
- Only the stored entries are read, not the dense matrix
