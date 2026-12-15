# Framework–CDR compatibility: proposed benchmark

Prepared 22 November 2026. This is a research protocol and a feasibility inventory,
not a completed model evaluation. Prediction scores remain outside the designer.

The question is whether a score detects **framework–CDR compatibility beyond
generic natural-sequence similarity**, and whether it adds information about
measured stability or expression. Native-versus-artificial discrimination is a
diagnostic task, not the biological endpoint. A graft can fold and function well.

## What the current local benchmark makes possible

The existing 33-case structure benchmark contains 32 unique single-domain
sequences. Matching complete IMGT CDR3 length and loop cysteine count gives
27 reciprocal parent pairs, allowing 54 distinct CDR3 swaps. None of those
swapped sequences is identical to an existing parent. Thus, 32 parents plus
54 swaps provide an initial 86-sequence development panel, before exclusions.
`feasibility.json` preserves the input hash, pair identities and sequence hashes.
This is not 86 independent experimental samples: parents recur in multiple pairs.

The old benchmark includes engineered/human single-domain constructs. Audit
species, framework ancestry, full cysteine topology, homology and experimental
context before defining VHH-specific strata. Equal cysteine counts do not establish
equal disulfide connectivity. The existing test designation applies to the original
NanoBodyBuilder2 comparison, not to every new scorer's training set.

No new structures have been predicted for these swaps. No swap is labelled as
misfolded. The 86-case count is feasibility, not a power calculation.

## Metrics worth comparing

| Feature family | Measurements | Interpretation and limits |
|---|---|---|
| Sequence context | AbNatiV2 VHH score and regional profiles; masked residue likelihood differences relative to parent | Can detect unusual combinations without coordinates. Nativeness is not stability; ancestry, training overlap and rarity can drive the score. Regional scores from different model definitions are not interchangeable. |
| Sequence–backbone compatibility | ESM-IF1 / ProteinMPNN likelihood, evaluated on the changed positions and framework–CDR contact region as well as globally | Scores whether the sequence fits a specified backbone under a model. It does not predict a folding probability or measure free energy. Evaluate antibody-specialized models as comparators, not assumed winners. |
| Framework–CDR3 arrangement | Contact map, loop-base geometry, buried surface area and kinked/extended conformation | Compare with matched native distributions or donor geometry when preservation is the goal. Neither more contacts nor one conformation is universally better. Normalize relevant counts for loop length. |
| Local physical plausibility | Clash burden, side-chain strain, buried unsatisfied polar groups, exposed hydrophobic patches | Candidate risk indicators. Surface hydrophobicity can also be part of a functional paratope. Record raw and identically refined values; repair can hide initial model defects. |
| Disulfides | Candidate connectivity, sulfur distances, relevant torsions and unpaired buried cysteines | Extra cysteines do not automatically form a particular bond. A bond enforced by the modelling procedure is not independent confirmation of that bond. |
| Model uncertainty | Framework-aligned CDR3 ensemble dispersion, per-region error estimates and cross-predictor disagreement | Useful flags for model uncertainty. Agreement does not establish correctness or biological foldability. Keep each predictor's native uncertainty definition and units. |
| Local response to a graft | Displacement, contact loss and protocol-specific strain before/after local repacking and restrained minimization | Measures how the chosen model responds. Relaxation energy changes are not experimental folding free energies. Use identical restraints, protonation, missing-atom handling and minimization budgets. |

AbNatiV2 reports improved recognition of nativeness changes under CDR grafting.
Its separate paired model concerns conventional VH–VL pairs; that is not a
ready-made framework–CDR pairing model. Use the VHH model here.
[AbNatiV2 paper](https://doi.org/10.1080/19420862.2026.2646361).

ESM-IF1 explicitly supports scoring sequences on an existing backbone and using
partially masked coordinates. This is partial **structural conditioning**, not a
claim that the missing region has been folded. Same-length comparisons avoid
silently assigning residues to the wrong backbone positions.
[Official ESM-IF1 documentation](https://github.com/facebookresearch/esm/blob/main/examples/inverse_folding/README.md).

ProteinMPNN supplies sequence-scoring modes on supplied backbones.
[Official implementation](https://github.com/dauparas/ProteinMPNN).
AntiFold is a useful comparator, but an independent antibody/VHH benchmark
reported weaker generalization for VHH sequence design. That result motivates
testing performance here; it does not settle this different graft-scoring task.
[Benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC12136355/).

## Partial modelling and where it can save work

1. **No coordinates:** score sequence context; calculate simple length, charge,
   cysteine and composition baselines. Evaluate NbFrame's sequence-only CDR3
   conformation prior as an auxiliary feature, with its training overlap audited.
2. **Reuse a scaffold:** score sequences on the same parent backbone, then repack
   changed side chains and nearby residues. For genuine loop substitutions,
   sample or rebuild the loop while restraining the remote framework. Keep the
   surrounding framework in the calculation; an isolated peptide removes the
   context whose compatibility we want to assess.
3. **Cheap full-domain prediction:** run NanoBodyBuilder2 and score the regions
   of interest. This is an important baseline even when testing partial methods.
4. **Selective escalation:** compare IgFold or a newer nanobody predictor, use
   local loop ensembles, and perform more expensive refinement only where it
   adds measurable ranking value. Antigen docking is a separate binding task.

The local benchmark measured median NanoBodyBuilder2 inference at 0.55 seconds
and common refinement at 1.04 seconds per domain, excluding startup/loading.
Consequently, local loop rebuilding is not automatically cheaper than full
neural prediction. Measure wall time, peak memory and ranking accuracy rather
than assuming that fewer movable residues means a faster pipeline.
[Local benchmark](../structure_comparison/README.md).

The 2026 NbFrame/NbForge preprint specifically motivates assessing CDR3
conformation class and disulfide connectivity in addition to RMSD. NbFrame uses
framework sequence features, so its score is not independent evidence that our
framework associations are causal. Its AHo positions must be mapped explicitly
to our IMGT labels. Treat reported performance as preprint evidence and validate
it locally. [Preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC13119344/),
[NbFrame code](https://github.com/Mateusz-Jaskolowski/NbFrame).

## A matrix that tests compatibility rather than overall sequence quality

Create one matrix per metric: frameworks are rows, CDR3s are columns. Include the
original combinations and reciprocal swaps. Let `s(F,C)` increase with the
proposed compatibility signal. For two parent combinations, calculate:

```text
Pairing contrast = s(F1,C1) + s(F2,C2) − s(F1,C2) − s(F2,C1)
```

Pure framework-only or CDR-only additive effects cancel in this contrast. A
positive value means that the metric prefers the original pairings to the
crossed pairings. It does not establish that the crossed combinations fail to
fold, or that the metric has discovered a physical interaction. Gene ancestry,
study selection and memorization can also favor original combinations.

For larger balanced blocks, inspect the two-way residual
`s_ij − row_mean_i − column_mean_j + grand_mean`. In incomplete blocks, fit the
corresponding additive model on development data instead of using misleading
means from differently sampled rows/columns. These are standard interaction
contrasts, not a newly invented mathematical method.

Apply the same contrasts to multiple independent kinds of scores. A stronger
candidate would show a sequence-context penalty, a local structural issue and
an experimentally measured loss, with a targeted compensating framework change
improving the outcome. Candidate rescue mutations are hypotheses, not labels or
guaranteed rescues. Use held-out experiments to test them.

## Controls and evaluation

- **Experimental parents and successful grafts:** positive evidence for the
  particular measured endpoint. PDB inclusion alone does not establish high
  soluble expression under the intended production conditions.
- **Matched reciprocal grafts:** primary unlabeled perturbations. Match nuisance
  properties within the hypothesis being tested; do not match away the feature
  whose interaction is the question.
- **Composition-preserving shuffles or severe disruptions:** easy diagnostic
  controls only. Excellent discrimination of these does not show that a scorer
  can rank realistic grafts.
- **Conservative mutations and revertants:** distinguish generic mutation
  penalties from context-dependent effects. Include known successful engineered
  sequences so unusual but functional molecules are not systematically rejected.
- **Measured adverse variants:** use actual low-yield, aggregation or stability
  outcomes when available, keeping endpoints separate. Low melting temperature
  is not synonymous with failure to fold; failed expression has several causes.

Keep the 32-parent panel for development. Before final validation, freeze metric
definitions, score directions, exclusions and model versions. Split experiments
by parent/clone family and study; include both framework ancestry and donor-loop
relatedness in leakage checks. Shared parents make pair contrasts dependent:
use parent/family-aware or two-way clustered uncertainty, not one independent
observation per artificial variant. Do not claim statistical power from the
number of generated permutations.

The primary utility test is incremental prediction of measured outcomes over
simple sequence/composition/ancestry baselines. Compare a sequence-only model,
that model plus full-domain structural features, and that model plus partial
structural features. Evaluate paired ranking and held-out error for quantitative
assays; report precision–recall and enrichment only for a real labelled binary
endpoint. Preserve assay conditions and distinguish study-held-out tests from
model-training independence. NanoMelt and NbThermo overlap and cannot be treated
as independent cohorts simply because the database names differ.

Use a short, regularized model or a transparent multi-metric ranking initially.
Select thresholds in development data and keep failure cases. A useful success
criterion is that the cheaper route preserves ranking of measured outcomes on
held-out families with little loss relative to the full route. No percentage
probability of folding should be displayed without suitable experimental labels
and separate probability calibration.
