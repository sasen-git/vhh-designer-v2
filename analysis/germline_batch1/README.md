# Germline-controlled CDR3 association batch, 27 November 2026

Start with [the visual report](results/report.html) or [the detailed report](results/REPORT.md). The analysis is complete; the designer is not changed.

Run from the repository root using the existing environment, in this order:

```sh
.venv/bin/python analysis/germline_batch1/recover_metadata.py
.venv/bin/python analysis/germline_batch1/prepare.py
.venv/bin/python analysis/germline_batch1/run.py
.venv/bin/python analysis/germline_batch1/sensitivity.py
.venv/bin/python analysis/germline_batch1/audit_details.py
.venv/bin/python analysis/germline_batch1/report.py
.venv/bin/python analysis/germline_batch1/verify.py
```

No network access or new model weights are needed. Original source metadata recovery scans the existing OAS and cross-database maps read-only and caches its projection. Analysis inputs and provider observations are stored under `data_library/derived/germline-batch1-v1`, not in the Git-sized results directory. The source pool and cached germline references remain unchanged. Delete a derived cache deliberately if changing its input or aggregation semantics; do not silently mix versions.

The primary comparison family contains eight amino-acid contrasts and three endpoints. See [PROTOCOL.md](PROTOCOL.md) for the initial design and later explicitly labelled audit-driven sensitivities. This is a follow-up in previously explored data, not an independent replication or a preregistration.

`common.py` implements full-tie-set masked ancestry and within-stratum FWL regression, with study-clustered intervals, score sign-flip checks and multiplicity correction. The independent verifier checks the coefficient and covariance against explicit dummy-variable regression, perfect confounding, score-test resolution, masking invariance, cohort alignment, redundancy and BH/BY calculations.

`results/all_results_with_sensitivity_q.csv` is the consolidated machine-readable output. `results/experimental_structure_overlap.csv` lists specific PDB/chain identifiers available within exact controlled comparison cells. Five figures are exported as PNG and SVG. The HTML report embeds its figures and data, so viewing it needs no internet connection; linked downloads need the accompanying directory.

Actual germline genotypes and reliable clone identifiers are unavailable. Near-CDR3 groups reduce redundancy but are not verified clones. Architecture endpoints measure midpoint framework contact and reach, not canonical CDR3 base kink labels. Provider calls remain inferred and use the candidate residues. None of the results establishes causality, folding success or literature novelty.
