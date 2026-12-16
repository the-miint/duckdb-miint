#### `read_myloasm_splits(dir)`

<!-- manual:summary -->
Every breakpoint myloasm split a read at, from both cleaning rounds' logs.

Only reads with a breakpoint are listed.

- `read_id` (VARCHAR): The read
- `parent_split_suffix` (VARCHAR, nullable): The piece that was split, when round 2 split a round-1 piece; NULL when the read itself was split
- `cleaning_round` (INTEGER): 1 or 2
- `breakpoint_order` (BIGINT): 1-based order along the piece. Piece `+split<i>` starts at breakpoint `i`'s `query_stop` and ends at breakpoint `i + 1`'s `query_start`, or at the end of the parent. `+split0` starts with its parent. myloasm drops pieces of 1000 bases or fewer but still counts them, so the numbering can skip.
- `query_start`, `query_stop` (BIGINT): The bases myloasm discarded around the breakpoint, on the original read
- `split_condition` (INTEGER): myloasm's code for why it split there, e.g. `1` for a low-depth stretch between well-covered ones, and negative codes for a read end (`-1`/`-4` unmapped, `-2`/`-3` low depth)

**Example:**
<!-- manual:example -->
```sql
-- Reads myloasm split as chimeric, with their breakpoints in each cleaning round
SELECT read_id, cleaning_round, count(*) AS breakpoints
FROM read_myloasm_splits('myloasm_out')
GROUP BY ALL
ORDER BY breakpoints DESC;
```
