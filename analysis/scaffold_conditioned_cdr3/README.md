# Scaffold-conditioned CDR3 reconstruction

Open `results/report.html` for the completed visual report; the `.html.in` file is a build source, not a browser entry point.

## Reproducibility

Use the workspace analysis environment for preparation and analysis, and the existing IgFold environment for model inference and OpenMM refinement. The supplied local input/output paths are rooted in `common.py`. Large structural data and model weights remain in the existing workspace data library.

Order of operations:

1. `prepare.py`: freeze the same 43 targets, choose donors by outside-loop information, mask every IMGT CDR3 coordinate, preserve hashes and separate evaluation references.
2. `run_templates.py` in `.venv-igfold`: four members for own/cross IgFold conditions, plus a sequence-only reproduction control. Existing successful outputs are retained.
3. `refine_loops.py` in `.venv-igfold`: bounded physical refinement on nine screened targets, 88 prespecified combinations. Existing successful setup-v3 outputs are retained. Older setup smoke failures remain in a separate audit folder.
4. `analyze.py`, `summarize.py`, `figures.py`, `write_report.py`, `build_report.py` in `.venv`.
5. `verify.py` and `node verify_interactions.cjs` for numerical/input/coordinate checks and simulated-DOM interaction checks. The latter does not render a browser.

Do not select models, templates, disulfide assumptions or force-field settings by reference RMSD. The report distinguishes native ranked predictions, favorable own-context reconstruction, matched donor contexts and mechanical local refinement. Keep chemical/optimization failures in their denominators. No new wet-lab measurements are included.

The report exports selected PDBs to `results/structures/`. Native IgFold files have backbone/Cβ atoms; refined files have rebuilt side chains. Use `results/residue_mapping.csv` to translate PDB chain/residue/insertion labels into IMGT positions. A numerical label in an exported PDB must not automatically be assumed to be an IMGT label.

PDB exports are rigidly aligned to the measured framework for visualization. The experimental export contains only the observed VHH heavy atoms, with partners and waters omitted. This post-evaluation alignment and reference excerpt are never read by the prediction or refinement runners. Raw native and refinement coordinates remain unchanged in the data library.
