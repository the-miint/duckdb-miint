### INSDC Accession Kind

<!-- manual:url /insdc_ena/#insdc-accession-kind -->
<!-- manual:description -->
Classify an accession as a study, sample, run or experiment, as the ENA read functions do, without a request.

The read functions classify each accession this way to choose how they query ENA's Portal; an accession passed as an argument has surrounding whitespace trimmed first. Call it first to check input before sending anything to ENA.

<!-- manual:example -->
```sql
SELECT insdc_accession_kind('PRJEB11419');
-- study
```

**Parameters:**

- `accession` (VARCHAR): The accession to classify.

**Returns:** `VARCHAR`: `study`, `sample`, `run` or `experiment`, or NULL when the string is not an accession of one of these kinds.

| Kind | Accepted form | Examples |
| --- | --- | --- |
| `study` | `PRJEB`, `PRJNA`, `PRJDB`, `ERP`, `SRP` or `DRP`, then digits | `PRJEB11419`, `PRJDB40364`, `SRP228341` |
| `sample` | `SAME`, `SAMN` or `SAMD`, an optional upper-case letter, then digits | `SAMEA3610311`, `SAMN12329471`, `SAMD01818724` |
| `run` | `ERR`, `SRR` or `DRR`, then digits | `ERR1074767`, `DRR274142` |
| `experiment` | `ERX`, `SRX` or `DRX`, then digits | `ERX1154891`, `DRX000001` |

The prefixes are ENA's (`E`), NCBI's (`S`, `N`) and DDBJ's (`D`), following ENA's [accession guide](https://ena-docs.readthedocs.io/en/latest/submit/general-guide/accessions.html). The whole string has to match, with the prefix in upper case: a bare prefix (`PRJEB`), a body that is not all digits (`PRJEBxyz`), two accessions in one string (`PRJEB11419,PRJNA1`) and an accession with surrounding whitespace each return NULL.

NULL means the string is none of these four kinds, not that ENA has no record of it: other accession forms, such as a secondary sample accession (`ERS`, `SRS`, `DRS`), also return NULL, and `read_ena` still searches for them as accessions of any kind.
