# Tetrad-stratified amino-acid analysis

Completed 24 November 2026. Exact tetrad = IMGT 42 / 49 / 50 / 52. Outcomes = amino-acid identities at IMGT 55, 57 and 66. This is an exploratory follow-up; no designer rules were changed.

## Main answer

The tetrad predicts preferences at all three sites, but does not specify their identities reliably. In the broad held-out benchmark, tetrad-only accuracy is 41.6% (55), 43.7% (57) and 42.4% (66), compared with 27.0%, 32.4% and 33.5% for a frequency-only baseline. These are 20-class identity predictions, not folding predictions.

## Observed preferences in the broad atlas

| Tetrad | Site 55 | Site 57 | Site 66 |
|---|---|---|---|
| FERG | C: 64.4% pooled; 69.0% equal-study | S: 47.6% pooled; 50.7% equal-study | Y: 41.8% pooled; 43.3% equal-study |
| FERF | A: 44.2% pooled; 46.6% equal-study | S: 37.6% pooled; 34.7% equal-study | Y: 43.2% pooled; 40.6% equal-study |
| YQRL | T: 23.7% pooled; 21.7% equal-study | T: 67.0% pooled; 53.7% equal-study | N: 66.7% pooled; 52.0% equal-study |
| VGLW | A: 20.4% pooled; 18.1% equal-study | N: 43.4% pooled; 43.6% equal-study | Y: 49.6% pooled; 45.0% equal-study |

Pooled and equal-study percentages answer different questions. For example, the YQRL T57/N66 preference is about 67% pooled but 54%/52% with equal study weight. Study composition materially affects the headline percentage. The most common 55 identity can also change with weighting.

## What remains after ancestry adjustment?

Adding tetrad to target-masked ancestry + CDR3 length lowers held-out log loss by 2.8% at 55 and 3.1% at 57 in the broad cohort. At 66 the improvement is only 0.5% and is not statistically supported. The previous 120-comparison q values are 0.0175, 0.0084 and 0.1507, respectively; the new, narrower 18-comparison global summary is also exported, without replacing the earlier correction. Ancestry is a nearest-alpaca amino-acid proxy, not a verified germline assignment.

## Does length still matter within a tetrad?

A clear descriptive example: pooled C55 frequency rises from 4.1% in the 9–11 bin to 49.8% in the 24–26 bin across all tetrads. Within FERG, the corresponding values are 54.2% and 52.2%, with a mid-range peak. Equal-study weighting gives 6.1% to 45.0% overall versus 74.1% to 62.1% within FERG. The strong overall trend does not describe the within-FERG relationship. This illustrates changing scaffold mixtures, not a causal decomposition.

Separate models were fitted for 15 supported broad tetrads and three supported structural tetrads. After holding tetrad fixed and adjusting ancestry, no broad-cohort length gain survives the 270-comparison correction. FERG / site 66 improves in the structural cohort (5.4% lower log loss, q=0.033), but the gain does not transfer to the broad cohort. This is a structural-cohort lead, not a general rule.

Within FERG, CDR3 composition + endpoint identities improve site-55 prediction over the tetrad-specific prior in both cohorts (12.1% structural; 6.9% broad; q=0.0127 and 0.0319). That comparison does not control finer ancestry; the extra gain after ancestry + length is not established. This is compatible with a CDR3-cysteine association, not proof of a formed disulfide.

Of 642 explicit AA-specific conditional tests (study fixed effects, ancestry proxies, within tetrad), none survives joint BH correction. The leading broad FERG C55/CDR3-cysteine association is +22.6 percentage points conditional on length and ancestry (nominal p=0.0036), but q=0.410 across the tested family. Do not promote it to a newly confirmed rule.

## Joint motifs are much less fixed

The common FERG triplet C55–S57–Y66 occurs in only 20.5% of the pooled broad sample (22.5% equal-study), despite each separate preference. The three marginal preferences cannot be multiplied or assembled into a guaranteed sequence.

## Coverage and limits

- Frequency atlas: 330,836 broad sequence representatives, of which 330,789 have a complete tetrad; 4,644 exact tetrad strings. Structures: 674 total, 673 valid tetrads, 97 exact strings. These exact strings are not the earlier 128 curated hallmark-family groups, and rare strings are not validated new biological families.
- Prediction/conditional tests use the same frozen 25,978 near-CDR3 representative sample and 674 structures as before. Near-CDR3 groups are proxies, not verified clones. Training and test studies are separated.
- The broad sample spans 13 programmes. Structures have many publication/PDB groups but only three tetrads meet the separate-model threshold. Study-bootstrap intervals condition on fitted models and do not include full training uncertainty.
- CeVICA is synthetic and retained. Exported sensitivity scores exclude it from evaluation only; models were not retrained as a natural-only benchmark.
- Sparse AA tables omit zero-count AA rows. A missing bin has no observations; it is not a measured zero. Length bins are 9–11, 12–14, 15–17, 18–20, 21–23 and 24–26.
- The analysis addresses identity distributions, not contact probability, a required interaction, folding success, causality or novelty.

## Files

- `tetrad-site-analysis.html`: self-contained interactive atlas, per-tetrad length bins and prediction summaries.
- `tetrad_length_amino_acids.csv.gz`: all valid exact tetrads, all three target sites and length bins; counts, pooled/equal-study frequencies, intervals and study support.
- `tetrad_amino_acids_by_study.csv.gz`: all-length per-study counts for all tetrads; per-bin counts for supported cells.
- `tetrad_55_57_66_triplets.csv.gz`: exact joint motifs, not products of marginal probabilities.
- `within_tetrad_prediction_comparisons.csv`: new independent-within-tetrad fits and full correction family.
- `within_tetrad_conditional_associations.csv`: all explicit conditional tests, including nonsignificant ones.
- `global_prediction_stratified_scores.csv`: previous global-model predictions scored by tetrad, with exact-AA accuracy and uncertainty.
- `verification.json`: data, fold, target-leakage and numerical checks.
