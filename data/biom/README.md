# BIOM fixtures

How the fixtures listed here, which `read_biom` and `read_biom_ids` are tested on, were made.

## BIOM 2.1 HDF5, written by biom-format

Written by biom-format 2.1.17's `Table.to_hdf5(h5py.File(path, "w"), "miint test fixture")`, with h5py 3.16.

| File | Table |
|---|---|
| `empties.biom` | samples `S9 S1 Sempty S5` and features `zeta alpha mid`, in that order; `Sempty` and `alpha` hold no counts |
| `many_ids.biom` | over 2,048 rows on every output, with the taxonomy and sample metadata a real table carries, which `read_biom` does not read; the script below |

`many_ids.biom`:

```python
import h5py
import numpy as np
from biom import Table

n = 2100
obs = [f"OTU{i:04d}" for i in range(n)]
samples = ["S0", "S1", "S2"]
data = np.array([[(i * 7 + j * 13) % 5 for j in range(3)] for i in range(n)], dtype=float)
ranks = ["k__", "p__", "c__"]
obs_md = [{"taxonomy": [r + str(i % (k + 2)) for k, r in enumerate(ranks)], "confidence": (i % 100) / 100}
          for i in range(n)]
sample_md = [{"depth": int(data[:, j].sum())} for j in range(3)]
t = Table(data, obs, samples, obs_md, sample_md)
with h5py.File("many_ids.biom", "w") as f:
    t.to_hdf5(f, "miint test fixture")
```

## Explicit zeros and repeated cells

`stored_entries.biom` stores an explicit zero and one cell twice, as a file from another writer may (miint's own
`COPY ... (FORMAT biom)` sums repeated cells and drops zeros, so it could not write this file): a 2 x 2
table written by biom-format 2.1.17 (h5py 3.16), whose matrices were then replaced, in both the observation (CSR)
and sample (CSC) groups, by four entries (observation, sample, value): `(o1, s1, 0.0)`, `(o1, s2, 3.0)`,
`(o2, s1, 2.0)` and `(o2, s1, 5.0)`.

```python
import h5py
import numpy as np
from biom import Table

t = Table(np.array([[1.0, 3.0], [2.0, 0.0]]), ["o1", "o2"], ["s1", "s2"])
with h5py.File("stored_entries.biom", "w") as f:
    t.to_hdf5(f, "miint test fixture")

    def put(group, data, indices, indptr):
        for name, arr, dt in (("data", data, "float64"), ("indices", indices, "int32"), ("indptr", indptr, "int32")):
            del f[group + "/matrix/" + name]
            f.create_dataset(group + "/matrix/" + name, data=np.array(arr, dtype=dt))

    put("observation", [0.0, 3.0, 2.0, 5.0], [0, 1, 0, 0], [0, 2, 4])
    put("sample", [0.0, 2.0, 5.0, 3.0], [0, 1, 1, 0], [0, 3, 4])
    f.attrs["nnz"] = 4
```
