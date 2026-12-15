# CDR3 length prediction across all VHH candidates

**Best single position: IMGT 52. Best tested residue feature set: all framework residues plus CDR1/CDR2.** The latter has mean absolute error **3.02 amino acids**, versus **3.85** for a training-only median baseline (21.5% lower error). The result supports broad length preferences, not exact-length or folding rules.

## What was evaluated

The scope is all VHH candidates, with no hallmark-specific restriction. The inventory contains 38,509,428 exact full-domain identities. Up to 50,000 identities per indexed study were sampled by minimum SHA256, giving 673,346 distinct domains across 19 studies. After annotation checks and exact-CDR3 redundancy controls, 353,493 representatives remain. The main benchmark uses 353,200 representatives from 15 studies / 13 conservatively grouped research programmes and includes 4,925 observed tetrads. Four small studies (293 representatives) form a separate challenge set. This is a study-balanced sample; the models were not fitted to all 38.5 million rows.

Five outer folds hold out complete programmes. Wang/Zhang are grouped together, as are Hanke 2020/2022. No programme enters both training and evaluation in a fold. Exact full-sequence study sharing is audited against the full linkage table; exact/near-CDR3 sharing is controlled within the sampled cohort. Equal programme weighting prevents large projects dominating the headline. Per-study and per-programme results are supplied separately.

## Main comparison

| Predictors | Mean absolute error (AA) | 95% programme-bootstrap interval | Mean programme R² |
|---|---:|---:|---:|
| No sequence information | 3.848 | 3.590–4.099 | -0.285 |
| Selected 1 position | 3.319 | 3.154–3.498 | -0.004 |
| Tetrad · 4 positions | 3.217 | 3.041–3.412 | 0.025 |
| Vernier · 17 positions | 3.282 | 3.111–3.469 | 0.014 |
| Tetrad + vernier · 20 positions | 3.210 | 3.028–3.406 | 0.034 |
| Selected 8 positions | 3.200 | 3.036–3.362 | 0.041 |
| All frameworks · 93 positions | 3.066 | 2.924–3.216 | 0.119 |
| Frameworks + CDR1/2 + loop properties | 3.022 | 2.874–3.180 | 0.135 |

The best sequence-only model has RMSE 3.87 AA and puts 50.6% of predictions within ±2 AA after rounding predicted lengths to integers. Mean within-programme R² is 0.135; it ranges from −1.30 to 0.47 across programmes. This is not a percentage of VHH biology that is understood. Error bars above describe uncertainty in average performance, not a prediction interval for an individual sequence.

## What the additional features actually add

| Comparison | Error reduction (AA) | 95% paired programme-bootstrap interval | Programmes improved |
|---|---:|---:|---:|
| No sequence information → Frameworks + CDR1/2 + loop properties | 0.826 | 0.552 to 1.096 | 12/13 |
| Tetrad · 4 positions → Tetrad + vernier · 20 positions | 0.006 | -0.051 to 0.052 | 9/13 |
| Tetrad + vernier · 20 positions → All frameworks · 93 positions | 0.145 | 0.078 to 0.231 | 12/13 |
| All frameworks · 93 positions → Frameworks + CDR1/2 + loop properties | 0.044 | 0.016 to 0.074 | 10/13 |
| Frameworks + CDR1/2 residues → Frameworks + CDR1/2 + loop properties | 0.005 | -0.003 to 0.014 | 9/13 |
| All sequence predictors without FR4 → Frameworks + CDR1/2 + loop properties | 0.079 | 0.025 to 0.150 | 11/13 |
| V/J ancestry proxies → All predictors + ancestry proxies | 0.284 | 0.170 to 0.422 | 13/13 |
| all_features__linear → Frameworks + CDR1/2 + loop properties | 0.091 | 0.029 to 0.150 | 11/13 |
| pair_additive → pair_joint | 0.019 | -0.025 to 0.056 | 10/13 |
| Selected 8 positions → Frameworks + CDR1/2 + loop properties | 0.178 | 0.123 to 0.234 | 13/13 |

Adding vernier positions to the tetrad gives no clear transferable improvement. Adding the remaining framework positions is the larger gain. CDR1/2 residues give a smaller, repeatable gain; their additional length/composition summaries add little. CDR1/CDR2 lengths alone are weak predictors (MAE 3.82 AA). Framework4 contributes some predictive information, but its link to J ancestry is not evidence that changing it will accommodate a chosen loop.

Adding ancestry-reference proxies to the full residue/loop model lowers MAE from 3.022 to 3.007 AA. The paired gain is 0.015 AA (95% programme-bootstrap interval −0.006 to 0.041; improvement in 8/13 programmes), so it is the numerical best configuration but has no clear advantage over the full residue/loop model. All bootstrap intervals condition on the fitted predictions and do not include the uncertainty of repeating the entire model-fitting/search process.

## Signal-guided subset and interaction search

All 115 non-CDR3 base positions were screened. Position 52 ranked first in each of five training-only searches and also had the lowest held-out error among single-position models. It captures approximately 64% of the full model’s reduction in MAE relative to the baseline. This ratio is about predictive error reduction, not information content or biological coverage.

Inside each outer training fold, three programme-separated inner folds ranked individual residues. Forward selection examined the top 32 positions and retained subsets of 1, 2, 4 and 8 positions. Separately, all 120 pairs among the top 16 positions were screened in each training fold (600 pair evaluations across outer folds). All choices were then evaluated on the excluded programmes. Boosted models over the full sequence also allowed higher-order interactions.

| Outer fold | Selected 8-position path (IMGT) | Best screened pair |
|---|---|---|
| 1 | 52, 42, 124, 11, 120, 72, 127, 50 | 52, 42 |
| 2 | 52, 42, 55, 124, 66, 120, 126, 36 | 52, 55 |
| 3 | 52, 42, 124, 50, 40, 55, 38, 126 | 52, 42 |
| 4 | 52, 42, 80, 11, 124, 55, 38, 12 | 52, 29 |
| 5 | 52, 12, 29, 11, 39, 42, 72, 15 | 52, 29 |

Position 42 was the second greedy choice in four of five folds; other selected positions were less stable. The chosen eight-position models did not match the full framework/CDR1/CDR2 model. The selected pair interaction model improved MAE by only 0.019 AA over its additive counterpart, with a paired interval crossing zero. There is no strong evidence here for one exceptional nonlinear pair rule. This search is signal-guided, not an exhaustive proof of the globally best subset.

## Which associations remain after stricter controls?

The following exploratory comparisons use near-CDR3 collapse; within-programme, target-masked V-reference and J-reference matching; mismatch bins; and matching the other positions among 42, 52 and 55. Each effect compares one amino acid with all other amino acids at its position. Eligible strata require at least 10 observations in each arm; a programme requires at least 500 covered representatives and 5% coverage. Results apply to the covered subsets, which differ between contrasts.

| Residue | Adjusted length difference (AA) | 95% programme-bootstrap interval | Direction consistency |
|---|---:|---:|---:|
| F42 | +0.544 | +0.267 to +0.868 | 8/9 longer |
| Y42 | -0.650 | -1.066 to -0.229 | 7/9 shorter |
| G52 | +0.568 | +0.195 to +0.936 | 8/9 longer |
| L52 | -0.169 | -0.510 to +0.239 | 3/5 shorter |
| W52 | -0.705 | -1.161 to -0.224 | 4/5 shorter |
| A55 | +0.622 | +0.363 to +0.910 | 11/11 longer |
| C55 | -0.197 | -0.593 to +0.176 | 5/8 shorter |
| V124 | +0.222 | -0.443 to +0.854 | 3/4 longer |

**A55 is the clearest follow-up candidate from these stricter contrasts:** +0.62 AA, positive in 11/11 eligible programmes. Its interval is descriptive and not corrected for the full adaptive search. Novelty is unestablished, and the analysis does not show a causal mutation benefit. L52, C55 and V124 lose a clear independent length effect under these combined controls; this does not refute their structural roles or show that their original associations were false.

F42 and G52 length preferences are already described in [Zhang et al., 2025](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1647230/full), which also discusses germline contributions. That programme is represented in our inventory, so literature agreement is not a wholly independent replication. The added value here is cross-programme predictive testing and stricter conditional analysis, rather than claiming these familiar residues as novel discoveries.

Related work on [TNP](https://www.nature.com/articles/s42003-026-09594-y) links tetrad/CDR3 interactions to loop compactness. The [NbFrame/NbForge preprint](https://doi.org/10.64898/2026.02.13.705647) predicts kinked/extended conformation from framework features. Those endpoints differ from exact CDR3 length; their structural results cannot validate our length predictor directly.

## Robustness and failure cases

- Stricter one-substitution CDR3-component collapse retains 269,480 representatives in total. After refitting, the all-feature model has programme-mean MAE 2.97 AA, versus 3.13 for tetrad + vernier. This changes the population and is a sensitivity comparison, not a matched estimate of the benefit of deduplication.
- A random sequence split gives all-feature MAE 2.58 AA and mean programme R² 0.376, much more optimistic than programme holdout (3.02, 0.135).
- PRJNA756264 is a [synthetic CeVICA library](https://www.ncbi.nlm.nih.gov/bioproject/756264). It is the poorest transfer case (R² −1.30). An exploratory refit excluding it from both training and evaluation yields MAE 2.96 AA and mean programme R² 0.258 across the other 12 programmes. The all-VHH result above remains primary; this sensitivity is not a fully natural-only cohort.
- The four small-study challenge sets have only 10–189 representatives each; their ensemble all-feature MAE averages 3.52 AA. Their performance should not be presented as precise validation.
- V/J assignments are nearest alpaca amino-acid reference proxies, not nucleotide-based germline calls, and are imperfect for other species. Donor identity, true clonal genealogy, assay selection and library design are not fully controlled.
- The main sample retains 940 target lengths outside 5–35 AA, with a full range 1–57; these were not removed after inspecting model performance. Such extremes require additional annotation/sequence inspection before design use.
- Exact-CDR3 and near-CDR3 proxies are imperfect and target-related. This study-balanced analysis describes generalization among the indexed sequence populations, not all possible functional VHHs or a validated folding probability.

## Practical recommendation

Use position 52 plus the broader framework as an interpretable length-preference baseline. If adding a learned predictor later, retain CDR1/CDR2 for their modest extra gain and report a length distribution or uncertainty, not a single “allowed” length. Keep synthetic libraries identifiable and validate separately. A55 deserves a preselected, independently replicated follow-up before it becomes a rule. No designer rules or prediction scores were changed.

## Reproducibility

The frozen protocol is `../PROTOCOL.md`; `data_audit.json` records its SHA256 and AntPack version. The original protocol anticipated greedy regularized combination tables; the implemented forward search uses one-hot ridge sufficient statistics, with regularized joint tables in the separate pair search. The primary aggregate uses equal programme weighting rather than separately weighting related studies; both levels are exported. These implementation details are recorded explicitly rather than rewriting the frozen protocol.

Categorical histogram gradient boosting: 220 trees, maximum 15 leaves, learning rate 0.065, minimum 80 samples/leaf, L2=25, squared-error loss, no early stopping on test data. Additive one-hot ridge: alpha=100. Single-position shrinkage=50; pair interaction shrinkage=100. The models predict continuous mean length; ±2-AA accuracy is additionally reported after rounding. Categorical support and correlated-feature caveats follow the [scikit-learn documentation](https://scikit-learn.org/stable/modules/generated/sklearn.ensemble.HistGradientBoostingRegressor.html) and [permutation-importance guidance](https://scikit-learn.org/stable/modules/permutation_importance.html).

The full benchmark includes 33 model configurations (five outer fits each), 30 stricter-redundancy fits, two random-split comparisons, five CeVICA-excluded fits, five inner subset searches, and five 120-pair screens. Source matrices and prediction arrays are under `data_library/derived/cdr3-prediction-v1`. Designer source and bundles are untouched by this analysis.

Eight independent verification checks passed: feature leakage exclusions, target reconstruction, grouped splits, near-component separation, a synthetic interaction recovery test, prediction coverage/metric recalculation, search completeness and protocol checksum.

Files: `model_comparison.csv`, `performance_by_study.csv`, `performance_by_programme.csv`, `single_position_scan.json`, `sparse_search.json`, `pair_search.json`, `ancestry_signals.json`, `ancestry_signals_core_near.json`, `paired_comparisons.json`, `near_benchmark.json`, `small_study_challenge.json`, `without_cevica.json`, `checks.json`, and the two PDF/PNG/SVG figure sets.
