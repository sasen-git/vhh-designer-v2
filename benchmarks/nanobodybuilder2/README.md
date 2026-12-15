# Local NanoBodyBuilder2 pilot

This is a two-structure runtime and integration benchmark on an Apple M5 MacBook Air with 32 GB memory. It tests monomer coordinate prediction and full-atom refinement. It does not estimate the probability that a designed VHH folds, expresses solubly, or retains binding.

## Measured results — November 20, 2026

| Reference | Four-model inference | Refinement | Framework Cα RMSD | CDR3 Cα RMSD | Refinement checks |
|---|---:|---:|---:|---:|---|
| 7R20 | 0.56 s | 1.01 s | 1.31 Å | 7.66 Å | Passed |
| 7R63 | 0.61 s | 0.97 s | 0.50 Å | 4.11 Å | Passed |

RMSDs use framework superposition. All **118/118** and **124/124** domain Cα coordinates were available in the references, including all CDR3 residues. Both refined structures have complete expected heavy atoms and pass the recorded geometry checks. Canonical cysteine sulfur distances are 2.02 and 2.03 Å.

The ensemble loaded in 0.29 s; prediction times exclude Python/package startup and downloads. Peak process memory reached **1,426 MiB (1.39 GiB)**. These are single-run timings on two short sequences, not throughput estimates for a larger campaign.

The independent check used Biopython's MMCIF parser and Superimposer, sequence-index correspondence, and AntPack region labels. It reproduced the framework and CDR3 RMSDs to within 0.000001 Å. Full metrics, versions, model/input hashes, and verification are in [results_summary.json](results_summary.json). Detailed structures, ensemble arrays and logs remain in the ignored `runs/2026-11-20-cpu/` directory.

**Interpretation:** the local installation is fast and functional, but these examples include substantial CDR3 coordinate errors despite successful refinement. Mean CDR3 ensemble dispersions were only 1.63 and 1.33 Å, respectively; model agreement therefore did not capture the full error on these cases. Use NanoBodyBuilder2 as one structural feature source and expand the benchmark before using it to rank designs. Refinement geometry passing does not establish biological correctness.

## Public references

| PDB | Chain chosen before prediction | Domain residues | CDR3 residues | Context |
|---|---|---:|---:|---|
| [7R20](https://www.rcsb.org/structure/7R20) | author B / label A | 118 | 12 | Anti-Arc E5; alpaca; 1.42 Å |
| [7R63](https://www.rcsb.org/structure/7R63) | author A / label A | 124 | 17 | Nb82 against mammalian sodium channels; llama; 2.00 Å |

Both are labeled `test` in the [authors' dataset manifest](https://github.com/oxpig/ImmuneBuilder/blob/main/data/nanobody_data.csv). That establishes the authors' split membership; it does not independently exclude all close homologs from training. 7R63 has four crystal copies of the same sequence; only chain A is used, so the sample size remains two independent sequences. Terminal tags are excluded from model input using the numbered VHH domain. Deposited sequences and exact domain strings are recorded in [cases.json](cases.json).

## What is measured

- One four-model ensemble per reference. The top model is selected using upstream ensemble dispersion, without looking at experimental RMSD.
- Framework Cα RMSD and CDR1/2/3 RMSD **after framework superposition**, plus whole-domain RMSD with both framework and whole-domain fits.
- Observed/expected residue counts and missing experimental residues for each region. Missing coordinates are excluded from comparisons, not from the model input.
- Ensemble coordinate dispersion in Å, where lower means less model disagreement. This is **not pLDDT** or a folding probability.
- Inference and refinement time, process peak resident memory, complete heavy-atom coverage, finite coordinates, canonical cysteine sulfur distance, and refinement geometry checks.

The benchmark saves all four unrefined models and refines the top one. It checks the return value from refinement and independently rechecks peptide geometry, stereochemistry, clashes, sidechain strain, and heavy-atom coverage. A saved PDB alone is not accepted as evidence of success.

## Running it in this checkout

```sh
.venv-nbb/bin/python benchmarks/nanobodybuilder2/fetch.py
.venv-nbb/bin/python benchmarks/nanobodybuilder2/run.py \
  --output benchmarks/nanobodybuilder2/runs/new-run --threads 4
```

Use a new output directory for each run. All model weights and coordinates remain local after downloading. `fetch.py` records SHA-256 checksums and refuses changes to an existing [input manifest](input_manifest.json). Reference and model sources are public. No sequence is submitted to a hosted prediction service.

The installed environment is separate from the designer's `.venv`. To recreate the tested Apple Silicon environment with micromamba:

```sh
micromamba create -y -p ./.venv-nbb-recreated \
  -f benchmarks/nanobodybuilder2/conda-osx-arm64.lock.txt
.venv-nbb-recreated/bin/python -m pip install \
  -r benchmarks/nanobodybuilder2/pip-requirements.lock.txt
```

[environment.yml](environment.yml) provides the readable direct requirements; [python.lock.txt](python.lock.txt) is an inventory of installed Python distributions. The conda lock includes native ANARCI/HMMER and refinement dependencies; pip-only installation of ImmuneBuilder omits some of these requirements. The benchmark automatically adds its environment's executables to PATH for HMMER.

## CPU configuration and upstream behavior

ImmuneBuilder 1.2 chooses CUDA or CPU and does not select Apple's MPS backend. This pilot explicitly uses CPU for inference and OpenMM refinement. It loads the ensemble once and runs the two references sequentially.

The runner explicitly supplies OpenMM's CPU platform and thread count through a narrow in-process `app.Simulation` wrapper. It leaves upstream refinement's `n_threads=-1`, avoiding a set-versus-dictionary typo in one positive-thread-count repair branch. Bond/strain checks stay enabled and installed package files are unchanged. Refinement temporary files are confined to each run's directory. The observed OpenMM platform is recorded in the result manifest.

Peak RSS is the cumulative process high-water mark, not a separately measured allocation for each protein. Inference times exclude model loading and initial downloads. The local weight cache is approximately 671 MiB.

The [ImmuneBuilder paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10227038/) and [official implementation](https://github.com/oxpig/ImmuneBuilder) describe the model. ImmuneBuilder code is BSD-3-Clause. This pilot is deliberately separate from the designer's pLDDT scorer so coordinate-error B-factors cannot accidentally enter a confidence score with the opposite direction.
