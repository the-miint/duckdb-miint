### GFF

<!-- manual:summary -->
Read GFF3 (General Feature Format) annotation files. GFF is a standard format for genomic feature annotations including genes, transcripts, exons, and other biological features.

<!-- manual:example -->
```sql
SELECT * FROM 'annotations.gff3';
```

<!-- manual:parameters -->
#### GFF parameters

- `path` (VARCHAR): Path to GFF/GFF3 file. gzip (`.gz`) and zstd (`.zst`) files are read as `read_csv` reads them; zstd is read through DuckDB's parquet extension, so parquet must be loaded or loadable.

<!-- manual:columns -->
#### GFF output columns

| Column | Type | Description |
| --- | --- | --- |
| `seqid` | VARCHAR | Sequence/chromosome identifier |
| `source` | VARCHAR | Annotation source (e.g., 'NCBI', 'Ensembl') |
| `type` | VARCHAR | Feature type (e.g., 'gene', 'mRNA', 'exon', 'CDS') |
| `position` | INTEGER | 1-based start position |
| `stop_position` | INTEGER | 1-based **half-open** end position — i.e. GFF3's `end` **+ 1**. See [Coordinate conventions](#coordinate-conventions) below. |
| `score` | DOUBLE, nullable | Feature score (NULL if '.') |
| `strand` | VARCHAR, nullable | Strand ('+', '-', or NULL if '.') |
| `phase` | INTEGER, nullable | CDS phase (0, 1, 2, or NULL if '.') |
| `attributes` | MAP(VARCHAR, VARCHAR) | Parsed key-value attributes |

<!-- manual:notes -->
#### How GFF files are read

- Reads tab-delimited GFF3 format files
- Skips comment and directive lines (those starting with '#'); a '#' later in a line is kept as data
- Every line, comment lines included, must be UTF-8 and have at most nine tab-separated fields; a line that breaks either fails the scan. GFF3 has no quoting, so '"' is an ordinary character
- A carriage return is read as a line ending, so CRLF files read; one inside a line fails the scan ([#396](https://github.com/the-miint/duckdb-miint/issues/396)). The Prodigal CLI writes one into each `# Sequence Data` comment when its FASTA has CRLF line endings; strip them first (`tr -d '\r'`)
- Converts '.' to NULL for score, strand, and phase fields
- Parses the attributes column (semicolon-separated key=value pairs) into a SQL MAP
- Percent-decodes (`%XX`) attribute keys and values per the GFF3 spec (e.g. `%3D` → `=`, `%2C` → `,`, `%3B` → `;`, `%26` → `&`); the value is everything after the first `=`, so a raw `=` inside a value is preserved rather than truncated
- Supports standard GFF3 specification

<!-- manual:examples -->
#### Query GFF annotations

<!-- manual:example -->
```sql
-- Read a GFF file
SELECT * FROM read_gff('annotations.gff');

-- Extract genes only
SELECT seqid, position, stop_position, attributes['ID'] AS gene_id, attributes['Name'] AS gene_name
FROM read_gff('annotations.gff')
WHERE type = 'gene';

-- Find protein-coding genes
SELECT seqid, position, stop_position, attributes
FROM read_gff('annotations.gff')
WHERE type = 'gene' AND attributes['biotype'] = 'protein_coding';

-- Get feature counts by type
SELECT type, COUNT(*) AS count
FROM read_gff('annotations.gff')
GROUP BY type
ORDER BY count DESC;

-- Find genes on the plus strand
SELECT attributes['ID'] AS gene_id, attributes['Name'] AS gene_name
FROM read_gff('annotations.gff')
WHERE type = 'gene' AND strand = '+';

-- Calculate feature lengths (half-open: no + 1)
SELECT type,
       AVG(stop_position - position) AS avg_length,
       MIN(stop_position - position) AS min_length,
       MAX(stop_position - position) AS max_length
FROM read_gff('annotations.gff')
GROUP BY type;

-- Extract CDS features with phase information
SELECT seqid, position, stop_position, phase, attributes['Parent'] AS parent_transcript
FROM read_gff('annotations.gff')
WHERE type = 'CDS' AND phase IS NOT NULL;

-- Find features overlapping the window [1000, 5000].
-- stop_position is half-open, so the end test is strict (>): an interval whose
-- stop_position equals 1000 ends just before the window and does not overlap it.
SELECT type, position, stop_position, attributes['ID'] AS feature_id
FROM read_gff('annotations.gff')
WHERE seqid = 'chr1'
  AND position <= 5000
  AND stop_position > 1000
ORDER BY position;

-- Access nested attributes
SELECT seqid,
       type,
       attributes['ID'] AS id,
       attributes['Parent'] AS parent,
       attributes['Name'] AS name
FROM read_gff('annotations.gff')
WHERE type = 'exon';

-- Join genes with their transcripts
SELECT g.attributes['ID'] AS gene_id,
       g.attributes['Name'] AS gene_name,
       t.attributes['ID'] AS transcript_id
FROM read_gff('annotations.gff') g
JOIN read_gff('annotations.gff') t
  ON t.attributes['Parent'] = g.attributes['ID']
WHERE g.type = 'gene' AND t.type = 'mRNA';
```

<!-- manual:notes -->
#### GFF3 attributes, format and compatibility

**Attribute Parsing:**
The `attributes` column is automatically parsed from GFF format (semicolon-separated key=value pairs) into a DuckDB MAP:

- Input: `ID=gene1;Name=TEST1;biotype=protein_coding`
- Output: `{'ID': 'gene1', 'Name': 'TEST1', 'biotype': 'protein_coding'}`

**GFF3 Format Notes:**

- Coordinates **in the file** are 1-based and inclusive (both start and end). miint normalizes them on read — see [Coordinate conventions](#coordinate-conventions).
- Strand: '+' (forward), '-' (reverse), '.' (unknown/not applicable)
- Phase: Indicates position within codon (0, 1, or 2) for CDS features
- A line starting with '#' is a comment or a directive (such as '##gff-version'). GFF3 has no end-of-line comments, and a seqid must escape '#', so a '#' later in a line, such as in an attribute value, is data.
- The 9th column (attributes) may be empty; a feature line must carry the 8 mandatory fields
- **The GFF3 sequence section is honoured**: content after a `##FASTA` directive is not returned as feature rows. prokka and bakta always append the genome, so this is the common case. A feature line carrying only *some* of the 8 mandatory fields is a malformed GFF line and raises an error rather than being silently dropped, as does a feature line with an empty seqid, a start or end that is not an integer, or a score or phase that is neither a number nor `.`, whichever columns the query selects or filters on. (A query that stops early, such as one with `LIMIT`, may finish before reaching it.)

**Use Cases:**

- **Gene annotation analysis**: Extract genes, transcripts, exons from genome annotations
- **Feature filtering**: Select specific feature types or genomic regions
- **Structural analysis**: Calculate feature lengths, count features, analyze distributions
- **Hierarchical queries**: Join parent-child relationships (gene -> transcript -> exon)
- **Integration**: Combine annotations with alignment data or other genomic datasets

**Compatibility:**

- Supports GFF3 format specification
- Compatible with annotations from:
    - NCBI RefSeq
    - Ensembl
    - GENCODE
    - Other standard GFF3 producers

**Implementation note:** Implemented as a DuckDB macro using `read_csv` with GFF-specific parsing.
