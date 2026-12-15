# CDR3–CDR1/2 coupling drivers

Date: 2026-11-28. Entry points: [visual report](results/report.html), [written report](REPORT.md), [analysis protocol](PROTOCOL.md).

This follow-up uses the existing fixed-length neighbourhood panel. It does not claim exhaustive analysis of the complete raw database or a causal mutation experiment. It does not modify the designer.

## Inputs

* `data_library/derived/cdr3-neighbourhoods-v1/`: distinct full-domain panel, IMGT base arrays, source/ancestry annotations, H1 dependence components, nearest-neighbour comparisons and single-substitution pairs.
* `data_library/derived/cdr3-support-v1/controlled/`: experimentally determined structure annotations and heavy-atom contacts.
* `data_library/derived/cdr3-support-v1/experimental_structures.jsonl`: actual Cα coordinates, nonlocal contacts and geometric cysteine bonds.

Read the upstream analysis README for sample construction. Source programmes are merged upstream when known to overlap. V/J labels retain ties; framework-based protein assignment is not a validated germline genotype. H1 components are not verified clones.

## Reproduce

Run from repository root with the existing environment. Each command is independent unless noted; run in the following order for complete reproduction.

```sh
.venv/bin/python analysis/cdr3_coupling_drivers/prepare.py
.venv/bin/python analysis/cdr3_coupling_drivers/framework_controls.py
.venv/bin/python analysis/cdr3_coupling_drivers/length_balance.py
.venv/bin/python analysis/cdr3_coupling_drivers/drivers.py
.venv/bin/python analysis/cdr3_coupling_drivers/site_drivers.py
.venv/bin/python analysis/cdr3_coupling_drivers/sites.py
.venv/bin/python analysis/cdr3_coupling_drivers/prediction.py
.venv/bin/python analysis/cdr3_coupling_drivers/structures.py
.venv/bin/python analysis/cdr3_coupling_drivers/cysteine_states.py
.venv/bin/python analysis/cdr3_coupling_drivers/structure_examples.py
.venv/bin/python analysis/cdr3_coupling_drivers/followups.py
.venv/bin/python analysis/cdr3_coupling_drivers/exact_bucket_sites.py
.venv/bin/python analysis/cdr3_coupling_drivers/verify.py
.venv/bin/python analysis/cdr3_coupling_drivers/figures.py
.venv/bin/python analysis/cdr3_coupling_drivers/build_report.py
.venv/bin/python analysis/cdr3_coupling_drivers/package_report.py
```

Dependencies: numpy, pandas, scipy, Biopython, scikit-learn, pyarrow and matplotlib. No new dependencies were installed. The report uses local SVG assets and embedded JSON/JavaScript; it does not call a remote viewer or require a server. Coordinate rendering is a Cα trace, not a molecular ribbon renderer.

## Weighting and hypothesis families

Sequence analyses balance H1 components and source programmes. Regression includes exact categorical study/species/tied-V/J/exact-CDR3-length strata; primary mutation terms also adjust framework mismatch burden. Across-programme inference uses t intervals and max(t-test p, sign-flip p), with ≥5 programmes. BH families are stated in the report. Unestimable terms in the 380-exchange and 374-site-driver families are padded with p=1. Overlapping exploratory families are not presented as a preregistered confirmatory analysis.

The held-out benchmark excludes the test programme and all H1 components represented in it from training. Model parameters are fixed and reported. The outcome is observed CDR1/2 sequence dissimilarity, not folding or a prospective mutation response.

Structural frequencies use resolved-publication representatives only, balancing publication and near-CDR3 component. The exact-length structural explorer is publication-balanced only. Partner-AA count tables are descriptive counts, not enrichment tests; different rows can involve the same structure/publication. A closest-atom category does not establish hydrogen bonding.

## Outputs

`results/` contains all CSV summaries/source-level statistics, six SVG/PNG figure pairs, the HTML report, coordinate JSON, audit and verification records, and provenance manifest. Detailed derived comparisons and held-out predictions are stored under `data_library/derived/cdr3-coupling-drivers-v1/`.

The scientific checks independently recompute matched covariates/burdens, control distances, programme means, held-out metrics and purging, BH correction, fixed-effect algebra, length-category/heatmap normalization, contact denominators and coordinate superposition. Packaging checks local asset links, embedded data and JavaScript syntax. Figures were visually inspected. Live browser interaction testing was unavailable; no claim is made that it was performed.
