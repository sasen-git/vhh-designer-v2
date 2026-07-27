# VHH Designer — design engine

`designer.py` is the core engine (~7,700 lines, `VERSION = "9.1"`): it generates
the candidate space, scores it through three independent lenses, and assembles a
screening panel under track and hallmark quotas.

## What it does

- **Hallmark-based track system** — controls (T0) through production candidates (T4), plus patch-repair tracks R and R\*, so a panel carries its own controls rather than only optimised guesses.
- **Three scoring lenses** — ESM2 masked pseudo-likelihood (framework-only by default), ESMFold pLDDT resolved by region, and an exposed-hydrophobic-patch term computed from the same fold.
- **Panel selection** — per-track and per-bucket quotas with cross-track deduplication and hallmark-diversity caps.

Scoring convention: **lower `combined_score` is better.**

## Running it

Prefer `../run_designer_heimdall_esmfold.py`, which is a thin wrapper that
substitutes the ESMFold backend for an internal GPU service and caches folds on
disk. It takes the same arguments as `designer.py` and leaves this file
untouched. Running `designer.py` directly folds locally, which needs a GPU to be
practical at panel scale.

Useful flags added after v9.1:

| Flag | Effect |
|---|---|
| `--use-patch-score`, `--patch-weight` | Enable / weight the exposed-hydrophobic-patch term (needs ESMFold + Biopython) |
| `--no-patch-repair` | Disable Track R, which is otherwise on by default |
| `--repair-from-structure`, `--repair-max` | Enable Track R\*, which repairs only positions the predicted structure reported exposed and apolar |
| `--esm-full-seq` | Score ESM2 over the whole sequence instead of framework-only |

See `../docs/VERSION_HISTORY.md` for the full post-v9.1 changelog, including the
ESM2 information-leakage fix and the IMGT numbering correction.

Earlier versions (v2 → v9.0) are kept in `../archive/designer/`.
