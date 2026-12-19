#### `read_myloasm_run(dir)`

<!-- manual:summary -->
One row per myloasm invocation, from its `myloasm*.log`; a resumed run has several.

<!-- manual:parameters -->
##### `read_myloasm_run` parameters

- `dir` (VARCHAR): The myloasm output directory, its `-o`. It cannot be NULL or contain `*`, `?` or `[`.

<!-- manual:columns -->
##### `read_myloasm_run` output columns

- `log_file` (VARCHAR): The log's path
- `started_at` (TIMESTAMP): When the invocation began, in the log's local time
- `myloasm_version` (VARCHAR), `command` (VARCHAR): myloasm's version and command line
- `kmer_size` (INTEGER), `compression` (INTEGER): The run's k-mer size k, and its compression ratio c: myloasm keeps 1 in c k-mers as minimizers. myloasm logs its command line, not these, so they are derived by its own rules, checked against real runs. Without `--nano-r9`, k is `-k`/`--kmer-size` (default 21) and c is the hidden `--c` (default 11). `--nano-r9` sets k = 17 and c = 7, overriding `-k` and `--c`. `-c`/`--compression` then sets c in every case. The log's "Setting -c to N" line prints c before `-c` is applied. Arguments containing spaces cannot be told apart in the logged command line.
- `hifi` (BOOLEAN): Whether `--hifi` was given

<!-- manual:examples -->
##### `read_myloasm_run` example

<!-- manual:example -->
```sql
-- The settings of the latest invocation
SELECT myloasm_version, kmer_size, compression, hifi
FROM read_myloasm_run('myloasm_out')
ORDER BY started_at DESC
LIMIT 1;
```
