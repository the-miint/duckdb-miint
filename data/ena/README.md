# ENA run fixtures

Files that `test/scripts/ena_webin_mock.py` serves in place of ENA's file servers, so that
`read_ena_sequences` can be tested, and the onboarding tutorials run, without EBI.

| File | Source | md5 | Bytes | Reads |
|---|---|---|---|---|
| `ERR1074767.fastq.gz` | `https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR107/007/ERR1074767/ERR1074767.fastq.gz`, downloaded 2026-10-22 | `2b0eb247ca19c4bc29fa4f2399786a6f` | 1376946 | 20939 |

ERR1074767 is a single-end American Gut Project run (study PRJEB11419, sample SAMEA3610311,
experiment ERX1154891). The md5, size and read count match the `fastq_md5`, `fastq_bytes` and
`read_count` ENA's Portal API reported for it on 2026-10-22; the file has 83756 lines, four per
read. The mock computes the md5 and size from the file, and takes the run's other metadata
from its `_READ_RUNS` table, which holds ENA's values for each file here. The mock also serves `ERR9999999`, an invented run: ERR1074767's file and metadata under a wrong md5.

`empty.fastq.gz` (md5 `fa9ac5a217b5547bc7dd4e6e894fe135`, 20 bytes) is an empty gzip stream, written by Python's `gzip.compress(b'', mtime=0)`. The mock serves it as the second file of `ERR9999997`, an invented PAIRED run whose first file is ERR1074767's.
