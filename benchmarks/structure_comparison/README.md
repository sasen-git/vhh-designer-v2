# NanoBodyBuilder2 versus IgFold: 33 public single-domain cases

NanoBodyBuilder2 gave lower CDR3 coordinate error on **24 of 33 cases**. Its median CDR3 Cα RMSD was **2.59 Å**, versus **3.51 Å** for IgFold. These are framework-aligned errors against experimental structures, before common OpenMM refinement. This favors NanoBodyBuilder2 for the next local evaluation stage; it does not establish folding probabilities or justify adding an uncalibrated score to the designer.

| Measurement | NanoBodyBuilder2 | IgFold |
|---|---:|---:|
| CDR3 median RMSD, framework fit | 2.59 Å | 3.51 Å |
| CDR3 mean RMSD, framework fit | 3.09 Å | 3.87 Å |
| CDR3 RMSD ≤2 Å | 14/33 | 5/33 |
| CDR3 RMSD ≤4 Å | 24/33 | 21/33 |
| Framework median RMSD | 0.60 Å | 0.58 Å |
| CDR3 median RMSD, separate loop fit | 1.70 Å | 2.00 Å |
| Median prediction time | 0.55 s | 1.93 s |
| Median common refinement time | 1.04 s | 3.66 s |
| Peak process memory | 1.53 GiB | 1.01 GiB |
| Common refinement passing reported checks | 32/33 | 33/33 |

![Paired CDR3 comparison](cdr3_comparison.png)

## Design and interpretation

All 33 PDB IDs labelled `test` in the pinned NanoBodyBuilder2 author manifest were screened. We selected the lexicographically first eligible author chain before prediction, with one chain per PDB. AntPack IMGT numbering selected the variable domain. Deposited fusions 7OMT and 7RG7 required domain extraction from longer chains; they were added as a documented second batch after initial length-based exclusion. `initial_31_cases.json` records the first selection; `cases.json` records the complete selection. Multiple eligible sequences in 7OLZ were not treated as extra independent cases.

The collection includes engineered and human single-domain constructs as well as camelid VHHs; it is an author-test comparison, not a random sample of the user's designs. There are **32 unique sequences**, with one exact duplicate pair. Every CDR3 residue has experimental Cα coordinates in all 33 cases. Missing coordinates elsewhere are recorded per region. Experimental structures include bound conformations: error can reflect conformational state as well as model limitations.

Both models ran on the same Apple M5 Mac, CPU, four threads, seed 42, with all four pretrained members. No experimental coordinates or templates were supplied to predictors. Each model used its native predicted-error selection criterion; the best reference-fitting ensemble member was never selected. IgFold's internal gradient refinement is part of inference. Primary metrics use the native selected outputs before external refinement. Both subsequently received the same ImmuneBuilder/OpenMM refinement, with all strain checks enabled and an explicit CPU platform. This is a controlled common refinement protocol, not IgFold's optional native Rosetta protocol.

The refined CDR3 medians were 2.51 Å and 3.49 Å. NanoBodyBuilder2's 7ZXU model failed peptide-bond and clash checks after refinement; the case is retained and flagged rather than silently dropped. Its experimental-coordinate metric remains measurable. Runtime excludes environment setup, imports, weight downloads and model loading; first-case warming effects are not removed.

The mean paired difference, NBB2 minus IgFold, was **−0.78 Å**. Clustering globally aligned domains at 90% identity gives 32 single-linkage groups. Equal weighting of cluster mean differences gives **−0.80 Å**, with a seeded 10,000-resample percentile interval of **−1.37 to −0.27 Å**. At 80% identity, 27 groups give **−0.88 Å [−1.54, −0.29]**. These intervals describe this selected sample and clustering rule; they do not account for model-training overlap or all evolutionary dependence.

CDR3 error estimates correlated descriptively with observed errors (Spearman 0.75 for NBB2; 0.30 for IgFold). The estimates have different definitions—ensemble coordinate dispersion versus predicted RMSD—and are not directly interchangeable. This small benchmark has not calibrated either as a probability of successful folding, expression or binding.

## Verification and reproducibility

`analyze.py` independently reconstructs experimental mappings with Biopython's MMCIFParser and repeats framework alignment using Superimposer. All 66 primary CDR3 measurements and their refined counterparts agree with the original metric implementation within **0.000001 Å**. It also computes loop-only fits, homology clusters, paired intervals and the standalone plot. Checks require full predicted sequence agreement and experimental residue agreement. References and input manifests have SHA-256 hashes.

- `paired_metrics.csv`: one row per case and predictor, raw/refined errors, timings and flags.
- `per_case_results.json`: coverage, missing residues, geometry checks and per-region errors.
- `results_summary.json`: aggregate and paired statistics, cluster memberships, provenance hashes.
- `pip-requirements.lock.txt`: comparison Python environment. The conda base is the same native-arm64 lock as `../nanobodybuilder2/conda-osx-arm64.lock.txt`.
- Downloaded structures, environments, weights and detailed run folders are excluded from Git.

From the repository root, after restoring the pinned environment and weights:

```sh
.venv/bin/python benchmarks/structure_comparison/prepare.py
.venv-igfold/bin/python benchmarks/structure_comparison/run.py --model nbb2 --output benchmarks/structure_comparison/runs/new-nbb2
.venv-igfold/bin/python benchmarks/structure_comparison/run.py --model igfold --output benchmarks/structure_comparison/runs/new-igfold
```

The saved `analyze.py` explicitly targets the dated run and fusion folders documented above. Adapt those paths for a new run; never merge different environments or selection policies without recording them.

## What to do next

Keep prediction scores outside the designer. Next use a larger, prospectively frozen set with audited training-date/homology separation for both predictors; stratify long CDR3s, extra cysteines and atypical frameworks. Evaluate model-error calibration on that held-out set. Then test whether adding structure features improves prediction of actual expression, stability or retained binding over simple sequence baselines. A structure benchmark alone cannot answer that question.

Sources: [ImmuneBuilder official repository](https://github.com/oxpig/ImmuneBuilder), [IgFold official repository](https://github.com/Graylab/IgFold). IgFold 1.0.1 and its weights use the [JHU non-commercial license](https://github.com/Graylab/IgFold/blob/main/LICENSE.md); commercial use requires a separate license. The NanoBodyBuilder2 author-test designation is established; independence from IgFold training data has **not** been established here.
