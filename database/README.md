# Database tools

| File | Purpose |
|---|---|
| `npz_fullscan.py` | Scans the NPZ repertoire shards for sequence similarity across the ~12M-sequence camelid set |

Used to build and query the statistical foundation the designer relies on.
IMGT annotation of shards lives in `../analysis/annotate_shards.py`; CDR and
framework extraction lives in `../utilities/pull_cdrs.py`.

The NPZ shards themselves are large binary data and are not tracked in this
repository (see `.gitignore`).
