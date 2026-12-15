# Independent structure validation

The current result is [the offline visual report](results/report.html). Read [the interpretation](results/report.md) and [experimental plan](results/EXPERIMENTAL_PLAN.md) before using any model-derived class.

`report_template.html` forwards to the complete report for compatibility with existing links. The editable build source is `report_template.html.in`; the builder embeds the data into `results/report.html`.

## Frozen scope

157 sequences: 114 repertoire cases and 43 selected experimental references; four native NanoBodyBuilder2 and four native IgFold members each. Synthetic-library 9G13 is excluded. No expanded prediction or designer scoring is authorized by a successful run of these scripts.

IgFold inference is finished. Public training-overlap auditing and common-atom geometry are complete. New wet-lab validation is **not** complete: Tamarind is authenticated but reports `wetLabAccess=false`. No sequences have been sent to a lab and no order/quote has been placed. Core12 and expanded20 are reviewable drafts; read/clone QC, manufacture details and lab acceptance remain pending.

## Reproduction order

Use the project `.venv` except for `run_igfold.py`, which uses `.venv-igfold`. All paths resolve from this folder's `common.py`.

1. `prepare.py` freezes and hashes the active subset of the historical inputs.
2. `download_training.py` retrieves the author-provided public archives; `fetch_missing_nbb2.py` retrieves public structures for training PDBs absent from the local SAbDab summary. These require network access and preserve a 170 GiB free-space reserve for the large archive download.
3. `training_sequences.py` recovers numbered heavy domains and preserves raw failed IgFold annotations.
4. `run_igfold.py` runs the four native IgFold models on the already-frozen panel, resumes existing verified outputs and records weights/versions/ranking. This step is already complete; do not expand inputs without a new decision.
5. `overlap.py` builds the small C++ nearest-search helper and audits exact/nearest domain and CDR3 overlap. Distances are exhaustive global unit-cost Levenshtein distances normalized by longer length.
6. `geometry.py` extracts matching atom subsets and computes framework-aligned shape/contact comparisons without new prediction.
7. `reference_dates.py` retrieves public RCSB dates; `summarize.py` creates matched-subset summaries and descriptive framework-bootstrap intervals.
8. `panel.py` freezes a local experimental sequence package. It never submits an assay.
9. `figures.py`, `build_report.py`, `verify.py` create and check the visual report and scientific invariants. JavaScript and local links were also checked statically; browser rendering was not performed.

Raw training archives, model coordinates and recovered training sequences live under `data_library/derived/independent-structure-validation-v1/`. The report package excludes the large archives and model files; hashes and source manifests are retained. Historical NBB2 outputs stay under `data_library/derived/identical-framework-cdr3-v1/`. The previous report links to this audited result.

## Limits

Public training/validation pools are not perfectly recoverable and cannot separate train from validation. AntiBERTy pretraining overlap is unresolved. Current PDB chain recovery is a conservative NBB2 candidate pool, not a certified original chain-level dump. Nine references pass the chosen dual-model similarity screen, but are not proven unseen or prospectively sampled. The native predictors differ in processing; the common atom mask avoids a side-chain-availability confound, not all pipeline differences. Observed structures can be bound or engineered. Neither categorical agreement nor a stable predicted shape establishes folding stability.
