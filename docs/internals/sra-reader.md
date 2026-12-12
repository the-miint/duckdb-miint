# The SRA reader

`read_sra` and `read_ncbi_sra_sequences` (`src/read_sra.cpp`) share one decoder for NCBI's SRA
archives, written with NCBI's public-domain sources read as its reference. Most of it is written
from the format; the parts that are ports of NCBI code or follow it closely are marked in the code
and listed in `THIRD_PARTY_LICENSES.md`. Nothing of NCBI's is linked or vendored.
Its contract is `fasterq-dump`'s output, byte for byte, and the tests hold it to committed oracles
that are never edited (`data/sra/README.md`).

## Layers

Each layer is free of DuckDB and has a Catch2 test file of its own (`test/cpp/test_Sra*.cpp`), so
the format can be tested against fixtures without a database.

| File | What it does |
|---|---|
| `sra_source` | `SraByteSource`: positional reads from a file, memory, or (in `read_sra.cpp`) a DuckDB `FileHandle`. `SraFetchPool` fetches remote files in fixed blocks with a pool of threads, read-ahead and one cache (blocks already read are dropped first, then the least recently used; read-ahead may fill at most three quarters of it), shared by every file of a scan; each file is read through an `SraPrefetchingSource` view. |
| `sra_archive` | The KAR container (header and table of contents), a KDB database or bare table inside it, the `md/cur` metadata tree, and static columns, whose single value is kept in metadata. |
| `sra_column` | A physical column: its index (`idx`, the `idx0` journal, `idx1`/`idx2` block types), blob location, CRC32 blob checksums (always verified; MD5 blob checksums, which no public run in the survey used, are refused), and the VDB blob framing: headers and page maps that give each row's length. |
| `sra_codecs` | Column encodings: `zip` (deflate) and `izip`/`irzip` (integer planes with delta and two-series modes). |
| `sra_name` | Spot names: the `skey` text index (a persisted trie with a projection from rows to keys) and `format_spot_name`. |
| `sra_run` | Classification (which runs are read, and the message for each kind refused), `SpotReader` (the logical columns as the run's schema defines them, spot by spot, with `fasterq-dump`'s checks; this is where 2na bases are unpacked and ORed with 4na `ALTREAD`), and routing (`RouteSpot`, `RowsForSpot`: which reads `fasterq-dump` writes and where; `RowsOfSpot`: how many rows, from the layout alone). |

`src/read_sra.cpp` is the DuckDB layer: binding, the work-unit queue (`GlobalState::Claim`), the
run-failure policy shared with `read_ena_sequences`, and filling the output vectors.

## Things that are easy to get wrong

- **Classification goes by the tables and columns present, never by platform.** PacBio and Nanopore
  runs loaded from FASTQ are ordinary sequence tables and are read; their consensus databases are
  refused. Anything outside the table types and encodings the survey of public runs found is
  refused with `SraUnsupportedError` rather than guessed at. Refusals are `InvalidInputException`;
  damage (`SraFormatError`) is an `IOException`.
- **A logical column is chosen as the schema chooses it**: the first alternative whose inputs exist
  (`ORIGINAL_QUALITY` before `QUALITY`, `READ` as 2na bases ORed with `ALTREAD`, a column from its
  directory or else from a static value). Spot names follow the same rule; the comment on
  `SpotReader::Impl::ResolveNaming` lists the alternatives.
- **Order.** Output is in run and spot order with parallel decoding: each work unit (a range of
  spots, `miint_sra_spots_per_unit`, default 131072) gets a batch index when claimed, and
  `get_partition_data` hands it to DuckDB. Claims happen in order, so batch indexes do too.
- **Row numbers.** `sequence_index` counts a run's rows from 1 with no gaps, but how many rows a
  spot makes is only known once it is routed, and units decode in parallel. So `Claim` counts each
  unit's rows as it hands it out, from `READ_LEN` and `READ_TYPE` alone (`SpotReader::ReadLayout`,
  `RowsOfSpot`, which share `RouteSpot`'s routing), and the unit's rows start where the last unit's
  ended. The count runs under the lock and reads only those two columns, which are small and often
  static; its cost on a remote run has not been measured. A one-read spot is routed on its `READ`
  length but counted on `READ_LEN`; `Execute` checks each unit makes the rows it was counted for
  and raises an `IOException` if not, so a one-read spot with `READ_LEN` 0 and bases is refused.
- **Remote reads.** Throughput comes from concurrent range requests, not from bytes per request:
  one stream from the bucket gave about 4 MB/s and 16-32 concurrent ranges 35-47 MB/s. A scan
  has one `SraFetchPool`, shared by all its remote runs, each read through an
  `SraPrefetchingSource`: 2 MiB blocks, 16 blocks of read-ahead per reader, one cache. Its
  fetch threads are DuckDB's `threads`, at most 32 (`MAX_FETCH_THREADS`; 32 matched a 32-way plain
  download, more was not measured), so neither threads nor memory grow with the number of runs; a
  lower `threads` means fewer requests in flight, and slower reads. A claimed unit's
  blobs, and the next unit's, are hinted to the pool as soon as it is claimed. Closing a run drops
  its blocks; destroying the pool drops its queue and waits only for requests in flight, which is
  what stops a `LIMIT`. A WASM build without threads reads ranges directly instead.
  `read_sra` on a URL goes through the same pool. `miint_sra_fetch_block_size` lowers the block
  size for tests (the committed fixtures each fit in one 2 MiB block).
- **Finding a run.** `read_ncbi_sra_sequences` builds the object's URL from the accession
  (`miint_sra_run_url`, default `https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}`) rather
  than asking NCBI's SRA Data Locator (`locate.ncbi.nlm.nih.gov/sdl/2/retrieve`). For a public run
  the locator returns exactly this URL (checked for DRR274142 on 2026-11-30), so a call would add a
  request per run and a second service that can fail, for no other location. A run absent from
  the bucket answers 404 and is skipped or fails as any run that cannot be opened. What the
  locator would add is the object's md5, which the reader does not use.
- **Interrupts.** A reader waiting for a block checks DuckDB's interrupt every 100 ms
  (`INTERRUPT_POLL_INTERVAL`), so Ctrl-C and `max_execution_time` end its wait. A request already
  in flight inside httpfs cannot be cancelled: the query returns once httpfs gives up on it, after
  `http_timeout` and `http_retries` (about 2 minutes on a stalled transfer at the defaults; 6 s
  with `http_timeout = 5` and no retries).
- **The name index is shared.** Each decoding thread has its own `SpotReader`, but a run's `skey`
  index (tens of bytes per spot when a loader stores whole names) is read once and shared through
  `share_from`; `SkeyIndex` is immutable after construction for that reason.

## Measurements

On a campus network, SRR7761321 (1.35 GB `.sra`, 20.25 million spots), with
`CREATE TABLE ... AS SELECT * FROM read_ncbi_sra_sequences('SRR7761321')`:

- 2026-11-09, one fetch pool sized by `threads`, interleaved with a bare 32-way parallel download
  of the object (26-28 s): 30-32 s at `threads = 32`, 42-44 s at 16; 86 s at 8 in an earlier run.
- 2026-11-04/05, before the pool followed `threads` (32 fetch threads per run): 28-37 s at 8
  threads; about 161 s for the download plus `fasterq-dump`, and about 27 minutes for ENA's FASTQ
  that day. `read_sra` on the local file took 6-8 s. `LIMIT 10` returned in about 6 s, having
  received about 110 MB.

On 2026-11-30, from a host where one range request to the bucket took about 0.4 s on a new
connection, `read_ncbi_sra_sequences` read DRR274142 (15 MB) in 2.6-3.1 s and SRR32306058 (49 MB)
in 5.1-5.5 s at 8 to 32 threads (6.2 s at 4, 4.6 s and 14.3 s at 1), where `curl` downloaded the
objects in 1.9-2.6 s and 6.1-8.4 s. Before the pool, `read_sra` on their URLs took 48 s (436
sequential range requests) and 23 s. Both runs' rows equal `read_sra`'s on the downloaded
files.

On 2026-12-01, from a host where a bare 32-way download of SRR7761321 ran at about 17 MB/s (about
79 s for the object), the CTAS above took 80-84 s at `threads = 32`, 92-94 s at 16 and 115-118 s
at 8, with 679-681 range requests for the object's 644 blocks. Against the same build with
least-recently-used eviction only, before blocks already read were dropped first (two runs each,
alternated), it took 79-86 s, 93 s and 122-123 s, with 683-684 requests at 32 and 16 and 702-704 at
8. Three more alternated runs per build at 8 threads, of `count(*)` over the scan, gave 679-681
requests against 700-703 and overlapping times (115-124 s against 118-126 s): the change saves
about 22 refetched blocks at 8 threads and next to none at 16 or 32, which on this network does not
show in the wall time. Both builds gave the same 20,250,661 rows, with the same hash over every
column. Peak RSS was 9.0-9.5 GiB with the table held in memory; for `count(*)` over the scan,
which holds no table, it was 1.3 GiB at 32 threads (where the cache reaches its 1 GiB bound) and
0.74 GiB at 8.

On 2026-12-10/11 a scan at `threads = 2` (as Qiita reads each run) fetched the same blocks again and
again. From an HPC compute node, with `preserve_insertion_order = false` and a COPY to Parquet,
DRR658782 (2.13 GB, 20,706,680 spots) pulled 34.3 GB in 1392 s and had reached only 1017 MB into the
object, with no HTTP errors and the process at about 6% CPU; in a 180 s run one 2 MiB block was
fetched 331 times. At `threads = 1` it made 828 requests for 57 distinct blocks in 120 s. At 4 and 8
threads it made 1067 requests and finished in 73 s and 51 s; a plain `curl` of the object ran at 16
MB/s. Cause: the cache was sized at 2 x readers x (read-ahead + 2) blocks, 36 at one thread and 72
at two, but a scan has a working set that does not shrink with its threads. DRR658782's small
columns `READ_LEN` and `READ_START` (2.3 and 2.0 MB for the run's 158 units) hold the blobs of over
100 units in each block, read again for every unit, while the three large columns
(`ORIGINAL_QUALITY`, `RAW_NAME`, `READ`) each keep 16 blocks of read-ahead and every claim hints two
units. Blocks fetched ahead are dropped last, so with the cache full of them the small columns'
blocks were dropped and fetched again for each unit.

Reproduced with the decoder over the downloaded object through `SraPrefetchingSource` (a harness
outside the repository that claims units and reads spots as `read_sra` does, with each request
taking 150 ms): at 2 threads, 1522 requests for 220 distinct blocks in 120 s, the most-fetched
blocks at 2.1, 4.2, 37.7 and 297.8 MB as on the compute node, and 1260 of the 1302 repeated requests
for blocks dropped after being read; at 1 thread, 792 requests for 57 blocks. Varying the cache
found the edge at between 64 and 72 blocks at 1 thread, 72 and 76 at 2 and 88 and 104 at 4. The
cache is now never smaller than four readers' worth (144 blocks, 288 MB at 2 MiB). With it, the
harness read the whole run with 1060 requests for its 1016 blocks at 1, 2 and 4 threads (160, 80 and
40 s, bound by the requests in flight) and 1064 at 8 (unchanged, 288 blocks), every block fetched at
most twice; its peak RSS was 352 MB at 2 threads and 395 MB at 4.

A larger cache only moves the edge: a run with more or larger streamed columns needs more read-ahead
and would cross it again, as silently. So blocks fetched ahead and not yet read may now fill at most
three quarters of the cache, and the rest is left to blocks readers have read. Through the cache
sized as before the floor (36 blocks at 1 thread, 72 at 2), the harness then fetched each block at
most twice: in 60 s, 335 requests for 318 blocks at 1 thread (6.3 million spots; 396 requests for 55
blocks and 17,635 spots without the reserve) and 794 for 777 at 2 (15.2 million spots; 789 for 218
and 3.3 million without). With the floor as well, the whole run took 1060 requests at 1, 2 and 4
threads and 1064 at 8 in the same 160, 80, 40 and 20 s as without the reserve. And a scan warns, once,
in `miint_warnings()` when its pool has fetched at least 64 blocks it had fetched before, and more of
them than distinct blocks (`MIN_REFETCHES_TO_WARN`, `SraFetchPool::Fetches`): a recurrence shows as
a warning rather than as a scan many times slower.

Read-ahead also runs past the end of every region a decoder reads (a skipped column, a trailer), and
those blocks are never read. Counted against the reserve, they would fill it after a few such regions
and stop read-ahead for good, leaving each reader to wait for every block in turn. So a block not yet
read that nothing has asked for while readers read a cache's worth of other blocks gives way to new
read-ahead: a reader still on its way to a block asks for it again with each read short of it. In a
model of one reader taking 10 blocks of every 20 through a cache of 16 (20 ms per fetch), 200 blocks
took 3.65 s with the reserve alone, about the 4 s of fetching one block at a time, and 1.2 s with this
(1.0 s before the reserve). Whether a real run reaches that state (one with large columns no decoder
reads, or a FASTA scan skipping QUALITY) has not been measured.

On 2026-12-11 the same harness read the objects from the bucket instead (one libcurl connection per
fetch thread, from a workstation, not the compute node), with the floor and the reserve. At
`threads = 2`, DRR658782 took 1060 requests for its 1016 blocks in 417 s (peak RSS 327 MB), and
SRR8387662 (3.66 GB, 51,493,345 spots, HiSeq 1500, a run of PRJNA494824, the study whose import
stalled) 1790 requests for its 1746 blocks in 712 s (361 MB), every block fetched at most twice; at
`threads = 8`, DRR658782 took 1058 requests in 177 s (684 MB). Through the cache sized before the
floor (72 blocks) and without the reserve, SRR8387662 re-fetched nothing for its first 120 s, then
did: stopped at 1400 s, it had read 35.1 million of its spots with 3271 requests for 1231 blocks
(6.9 GB on the wire for 2.9 GB of the object), one block fetched 281 times.

Not yet measured: a build of the extension (httpfs's requests, DuckDB's own scan) against the bucket
from an HPC compute node, in the production shape (`threads = 2`, `preserve_insertion_order =
false`, a COPY to Parquet).

## Tests

- C++ (`[sra]`): each layer against the fixtures, with expected values read independently, and
  every fixture's spots, routing and names against the `fasterq-dump` oracles. The fixtures fit in
  one 2 MiB block, so the scan's cache size is held to a model of DRR658782's access pattern
  (`ScanLargeRunShape` in `test_SraPrefetch.cpp`) at 1 to 8 threads, and the read-ahead reserve to
  the same model through the cache sized before the floor; blocks fetched ahead and never read must
  not stop read-ahead (regions read and skipped in turn, slow backend, a time bound).
- `read_sra.test`: `read_fastx` over the oracles equals `read_sra`, in both modes.
- `read_sra_fastq_render.test`: the rows rendered as FASTQ match the md5 of every oracle file.
- `read_sra_real_data.test` (`SRA_REAL_DATA`): two whole real runs against `fasterq-dump`'s md5s.
- `read_ncbi_sra_sequences_mock.test`: the remote path against the test server, equal to `read_sra`,
  and each refusal with `read_sra`'s message.
- `read_ncbi_sra_sequences_concurrency.test`: through the test server's `/track/` paths, which
  hold each range request and count those in flight, a remote read keeps several requests in
  flight (one on one thread) and its rows, read across 16 KiB blocks, equal `read_sra`'s.
- `read_ncbi_sra_sequences_live.test` (`SRA_AWS_AVAILABLE`, nightly): NCBI's bucket itself.
