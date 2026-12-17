<!-- manual:names read_mzml read_mzxml read_mzml_chromatograms -->
### mzML and mzXML

<!-- manual:summary -->
Read mzML and mzXML mass spectrometry spectra, one row per spectrum with its metadata and peak arrays, and mzML chromatograms with `read_mzml_chromatograms`.

**Basic example:**

<!-- manual:example -->
```sql
SELECT * FROM 'spectra.mzML';
SELECT * FROM 'spectra.mzXML';

-- To read chromatograms, call the reader explicitly.
SELECT * FROM read_mzml_chromatograms('spectra.mzML');
```

<!-- manual:parameters -->
#### mzML and mzXML parameters

Note the parameters for `read_mzml` and `read_mzxml` are the same.

- `filename` (VARCHAR or VARCHAR[]): Path to mzML file(s) or glob pattern
- `include_filepath` (BOOLEAN, default false): Add a `filepath` column

<!-- manual:columns -->
#### mzML and mzXML output columns

**Output columns (27):**

Note the output schema for `read_mzml` and `read_mzxml` are the same.

| Column | Type | Description |
|--------|------|-------------|
| `spectrum_index` | INTEGER | 0-based spectrum position |
| `spectrum_id` | VARCHAR | Spectrum identifier from file |
| `scan_number` | INTEGER | Scan number (extracted from spectrum_id, nullable) |
| `ms_level` | INTEGER | MS level (1, 2, ...) |
| `retention_time` | DOUBLE | Retention time in minutes (nullable) |
| `spectrum_type` | VARCHAR | "centroid" or "profile" (nullable) |
| `polarity` | VARCHAR | "positive" or "negative" (nullable) |
| `base_peak_mz` | DOUBLE | m/z of base peak (nullable) |
| `base_peak_intensity` | DOUBLE | Intensity of base peak (nullable) |
| `total_ion_current` | DOUBLE | Total ion current (nullable) |
| `lowest_mz` | DOUBLE | Lowest observed m/z (nullable) |
| `highest_mz` | DOUBLE | Highest observed m/z (nullable) |
| `default_array_length` | INTEGER | Number of peaks |
| `precursor_mz` | DOUBLE | Precursor m/z for MS2+ (nullable) |
| `precursor_charge` | INTEGER | Precursor charge state (nullable) |
| `precursor_intensity` | DOUBLE | Precursor intensity (nullable) |
| `isolation_window_target` | DOUBLE | Isolation window center (nullable) |
| `isolation_window_lower` | DOUBLE | Isolation window lower offset (nullable) |
| `isolation_window_upper` | DOUBLE | Isolation window upper offset (nullable) |
| `activation_method` | VARCHAR | "CID", "HCD", "ETD" (nullable) |
| `collision_energy` | DOUBLE | Collision energy (nullable) |
| `mz_array` | DOUBLE[] | Array of m/z values |
| `intensity_array` | DOUBLE[] | Array of intensity values |
| `filter_string` | VARCHAR | Instrument filter string (nullable) |
| `scan_window_lower` | DOUBLE | Scan window lower bound (nullable) |
| `scan_window_upper` | DOUBLE | Scan window upper bound (nullable) |
| `ms1_scan_index` | INTEGER | spectrum_index of parent MS1 scan (nullable) |

Chromatogram output schema:

**Output columns (7):**

| Column | Type | Description |
|--------|------|-------------|
| `chromatogram_index` | INTEGER | 0-based chromatogram position |
| `chromatogram_id` | VARCHAR | Chromatogram identifier |
| `chromatogram_type` | VARCHAR | "TIC", "BPC", "SRM", "SIC" (nullable) |
| `precursor_mz` | DOUBLE | Precursor m/z (nullable) |
| `product_mz` | DOUBLE | Product m/z (nullable) |
| `time_array` | DOUBLE[] | Array of time values |
| `intensity_array` | DOUBLE[] | Array of intensity values |

<!-- manual:examples -->
#### Query mzML and mzXML spectra

The examples below are interchangeable with `read_mzxml`. 

<!-- manual:example -->
```sql
-- Count spectra by MS level
SELECT ms_level, COUNT(*) FROM read_mzml('sample.mzML') GROUP BY ms_level;

-- Get MS2 spectra with precursor info
SELECT scan_number, precursor_mz, precursor_charge, activation_method
FROM read_mzml('sample.mzML')
WHERE ms_level = 2;

-- Unnest peak arrays for peak-level analysis
SELECT s.spectrum_index, s.ms_level, unnest(s.mz_array) AS mz, unnest(s.intensity_array) AS intensity
FROM read_mzml('sample.mzML') s;

-- Read multiple files
SELECT * FROM read_mzml('data/mzml/*.mzML', include_filepath=true);
```

<!-- manual:notes -->
#### How mzML and mzXML files are read

**Parallel reads and memory:**

`read_mzml`, `read_mzxml` and `read_mzml_chromatograms` read files in parallel, one thread per file, up to DuckDB's `threads` setting. A glob's matches are sorted alphabetically. Rows come out in groups of up to 2,048 records (spectra or chromatograms). A group also closes early at 64 MiB of decoded arrays, counting 16 bytes for each peak (an m/z and an intensity as `DOUBLE`) or chromatogram point (a time and an intensity): a record whose arrays would take the group past 64 MiB waits for the next group, so only a group of one record passes the cap. This keeps profile-mode spectra, with many peaks each, from being held 2,048 at a time. Under the default `preserve_insertion_order`, rows come out file by file, in the order the files are given, and each file's records in `spectrum_index` (or `chromatogram_index`) order. The memory it costs to keep that order while reading several files is as for `read_fastx` ([Memory and parallel reads](#memory-and-parallel-reads)), with this fixed cap in place of `max_batch_bytes`.

**mzML Notes:**

- Stdin is not supported (mzML requires file seeking)
- Supports zlib-compressed and uncompressed binary arrays, 32-bit and 64-bit precision
- Also reads chromatograms via `read_mzml_chromatograms`
- See [Mass Spectrometry & MassQL](massql.md) for higher-level analysis macros

**mzXML Notes:**

- Handles big-endian interleaved binary data (mzXML spec)
- Supports nested `<scan>` elements (child scans emitted before parents). A nested scan's `ms1_scan_index` is the `spectrum_index` of the MS1 scan it is nested in. That index is known only once the MS1 scan closes, so the reader holds an MS1 scan's nested scans in memory until then, beyond the 64 MiB cap if need be. Usually that is one acquisition cycle; a file that nests every scan under one MS1 scan is held whole.
- `scan_number` always populated from the `<scan num>` attribute
- Supports zlib compression, 32-bit and 64-bit precision
