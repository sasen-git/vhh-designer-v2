# Identical frameworks and CDR3 consistency

Completed exploratory batch: 28 November 2026. Start with `results/report.html` or `results/report.md`.

The exhaustive framework/context catalogue, source-controlled sequence tests, experimental structure comparisons and bounded NanoBodyBuilder2 pilot are separate evidence layers. Predictions do not validate sequence associations. No designer rules were changed.

## Reproduction

Run from the project root using the existing local environments. Input locations are defined in `common.py`. The full inventory and annotated shards must be present. The catalogue preserves a 170 GiB free-disk reserve.

1. `.venv/bin/python analysis/identical_framework_cdr3/catalogue.py`
2. `.venv/bin/python analysis/identical_framework_cdr3/catalogue_links.py --prepare --study-links`
3. Compile `context_neighbours.cpp` with a C++17 compiler. Pass, in order, `contexts.tsv`, `blosum62.txt`, `context_edges_cdr2.bin`, `context_edges_cdr1.bin`, all under `data_library/derived/identical-framework-cdr3-v1/`.
4. `.venv/bin/python analysis/identical_framework_cdr3/catalogue_links.py --export-edges`
5. Run `panel.py`, `statistics.py`, `categorical_followup.py`, `biochemistry.py`, `full_biochemistry.py`, and `experimental.py` with `.venv/bin/python`.
6. Run `select_prediction_panel.py`, then run `predict.py` using **`.venv-igfold/bin/python`**. It requires the already installed local ImmuneBuilder weights. `prediction_run.json` records versions and weight/input hashes. The frozen panel contains 158 sequences; this is not an unbounded modelling request.
7. With `.venv/bin/python`, run `predicted_geometry.py`, `summarize_shapes.py`, `assembly_audit.py`, `build_explorer.py`, `figures.py`, `build_report.py`, `verify.py` and `package.py`, in that order.

The scripts are analysis entry points rather than an installed library; some execute at import. Do not import them to inspect function definitions.

## Query any context

`inspect_context.py --context 1 --fixed cdr2 --limit 10` uses the exhaustive graph, holds CDR2 exactly fixed, and returns CDR1 neighbours ranked by edit distance and biochemical alignment score. Reverse with `--fixed cdr1`. Use `--output /absolute/path/result.json` to save. Run with `.venv/bin/python` from the project root.

Context IDs are reproducible from sorting exact framework hash, CDR1 and CDR2. Find a sequence's context by joining `shared_domains.parquet` and `contexts.parquet` on `framework_id,cdr1,cdr2`. All domain-level data retain the original sequence ID and source mask. `full_study_links.parquet` carries original study memberships; the cross-database master tables remain the authority for assay and other provenance.

## Verification and limitations

`verify.py` independently re-numbers 500 domains, checks four-segment reconstruction, checks exhaustive edge counts and 1,000 sampled graph alignments, reproduces experimental framework/CDR3 RMSDs using BioPython's independent superposition implementation, checks every predicted shape bucket, validates all 632 ensemble members' summaries, and reproduces the moment regression algebra and multiple-testing adjustment.

The report's JavaScript syntax, JSON data, element references and local file links are checked statically. Figures are inspected as images. Browser-based interaction testing was unavailable because browser policy rejected local file navigation and prohibited alternate access routes; no bypass was attempted.

The structure outlier review identified PDB 9G13 as a published VHH-swapped dimer. Single-chain midpoint labels are inadequate for that assembly. It remains in raw outputs with an explicit flag and an excluding-9G13 calibration sensitivity. This is not a complete audit of every assembly.

The pairwise zero-edit baseline is affected by full-domain deduplication. Close-CDR3 components are not verified clones. Species metadata are available for the detailed panel but not independently recovered for the entire catalogue. The exact-framework experimental subset is small and includes related constructs. NanoBodyBuilder2 training overlap is unaudited, and four-model agreement is not a calibrated probability.
