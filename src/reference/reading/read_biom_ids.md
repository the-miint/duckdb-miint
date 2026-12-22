<!-- manual:requires HDF5 -->
#### `read_biom_ids(path)`

<!-- manual:summary -->
List one BIOM table's sample and observation ids in its file's order, those with no counts included.

<!-- manual:example -->
```sql
SELECT id FROM read_biom_ids('table.biom') WHERE axis = 'sample' ORDER BY position;
```

<!-- manual:parameters -->
##### `read_biom_ids` parameters

| Parameter | Type | Default | Purpose |
| --- | --- | --- | --- |
| `path` | `VARCHAR` | Required | One BIOM table, a BIOM v2.1 HDF5 file as [`read_biom`](#biom) reads. The path is expanded as `read_biom` expands one (a `file:` URI, a leading `~`, a glob), and must name one file: a glob matching several is an error. NULL and stdin are errors. |

<!-- manual:columns -->
##### `read_biom_ids` output columns

| Column | Type | Meaning |
| --- | --- | --- |
| `axis` | `VARCHAR` | `'sample'` or `'observation'`. |
| `position` | `INTEGER` | 0-based position in that axis's id list. |
| `id` | `VARCHAR` | The id. |

<!-- manual:notes -->
##### What `read_biom_ids` lists

Every sample comes first, then every observation, each in the file's order. A sample or observation with no stored entry is listed too, which a long-form `read_biom` read cannot show. Joined on the positions to `read_biom(path, include_index := true)`, it rebuilds the table's matrix and its id lists: the ids in the file's order, those with no counts included. The matrix is the one `read_biom` returns, one row for each entry the file stores, as it stores it: an explicit zero or a cell stored twice is not dropped or summed.

Only the id lists are read, not the matrix. A table with more ids on an axis than an `INTEGER` position can number is refused.
