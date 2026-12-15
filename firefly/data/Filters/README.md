# Filter files

TransitFit reads these with `pandas.read_csv(path, sep=None, dtype=float)`: the first line is the header and
any comma, semicolon or extra text in it changes the columns it finds, so provenance is kept here, not in the file.

| File | Source | Note |
|---|---|---|
| `TESS_filter.csv` | the TESS transmission curve | |
| `Kepler_filter.csv` | the `Kepler` column of the response table shipped with pycheops 1.1.27 (GPL-3.0; the package does not state where the table comes from) | above 5% of its maximum from 415 to 890 nm on a 5 nm grid; Koch et al., arXiv:1001.0268, give 423 to 897 nm. Used for K2 as well (the same detector; assumed, not read) |
| `CHEOPS_filter.csv` | the `CHEOPS` column of the same table | above 5% of its maximum from 365 to 1015 nm; not compared with a published number |

Added with ADR 0028.
