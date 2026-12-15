# Tetrad-stratified site identity analysis — 24 November 2026

Question: within exact IMGT 42/49/50/52 tetrads, how do amino-acid identities at 55, 57 and 66 change with CDR3 length/composition, and how predictable are these sites from the tetrad?

This is an exploratory follow-up to the existing site-identity analysis, not a preregistered independent replication. The existing cohorts, three-residue bins (9–11 through 24–26), source exclusions and grouped folds are frozen. No designer rules are changed.

## Cohorts and descriptive atlas

- Experimental: 674 deduplicated domains with measured structures. Valid target identity must also be observed in the structure.
- Broad atlas: 330,836 exact-CDR3 representatives across 13 programmes, including the synthetic CeVICA programme PRJNA756264. These are a sample of the database, not all database records.
- Broad prediction/conditional-association cohort: 25,978 near-CDR3 representatives, capped at 2,000 per programme. Near-CDR3 clustering is not verified clonal identification.
- All valid exact tetrads enter the frequency tables. Missing/unknown tetrad positions are excluded from stratified analyses and explicitly counted. Rare exact tetrads are not automatically biological families; they can reflect mutations, engineered sequences or errors.
- Positions 42 and 52 are constant within a full tetrad. They are displayed as defining context rather than being re-predicted from themselves. Targets 55/57/66 do not overlap the tetrad.
- Both pooled and equal-study frequencies are reported. A study with a small count receives equal weight in the latter, so denominators and study counts remain visible. Empty cells mean no observations, not zero frequency. Sparse CSV tables omit unobserved amino-acid rows; these are zero only when the bin/site denominator exists.
- Study-bootstrap 95% intervals (1,500 draws) are supplied only for bins with at least 20 observations and three studies. They are conditional on the sampled studies and omit selection/annotation uncertainty.
- The atlas also reports exact 55/57/66 triplets and C55 versus CDR3-cysteine presence. Co-occurring cysteines do not establish a formed disulfide bond.

## Prediction

1. Reuse frozen global out-of-fold predictions: frequency-only prior, tetrad alone, target-masked ancestry, ancestry+tetrad, ancestry+length, ancestry+length+tetrad. Report exact-AA accuracy and log loss overall and by supported tetrad.
2. Separately fit within each supported exact tetrad. Outcome-independent support thresholds: at least 40 domains/10 held-out groups for structures; 200 sequences/five programmes for the broad model sample. Rare tetrads remain descriptive.
3. Within-tetrad models: local prior; length; CDR3 composition+six endpoints; ancestry; ancestry+length; ancestry+composition/endpoints; all inputs. The tetrad is held constant, so no tetrad feature is supplied.
4. Match the earlier fixed regularized multinomial logistic models (C=0.1, 20 AA classes, 1% uniform probability mixture). Fit encoders/scalers within training folds. Length uses fixed splines. No tuning on held-out data.
5. Hold out entire existing study/related-CDR3 components for structures and entire programmes for the repertoire. Within each tetrad, weight each training study equally; score each test study equally. Individual sequence predictions are not independent replicates.
6. Compare five model pairs per cohort/tetrad/site using paired study log losses. Bootstrap studies 4,000 times for confidence intervals; cluster-level t tests and BH correction across the entire primary within-tetrad comparison family. Global comparisons use a separate declared family. Smaller re-analysis families do not replace the previous 120-comparison q values; both are retained in the report.
7. Sensitivity labelled `without_cevica` excludes CeVICA from **evaluation only**, reusing the same trained folds. It is not a retrained natural-only benchmark.
8. These intervals condition on fitted models and shared CV training sets; they do not represent full training uncertainty. With only 13 broad programmes, transfer claims are provisional.

## Conditional associations

On the near-representative/model cohort, within each eligible tetrad/site, test AA outcomes with at least 20 observations on each side. Study fixed effects and target-masked nearest-alpaca V/J amino-acid proxies adjust ancestry. Test a linear frequency change per three additional CDR3 residues, then add CDR3-cysteine presence. At 55 also test CDR3-cysteine presence conditional on a length spline. Report cluster-robust uncertainty, overlap counts and BH correction across all tested associations; require five groups varying in both exposure and outcome for a supported signal. The binned plots and spline predictions capture departures from a linear trend.

The ancestry variables are approximate sequence-based proxies, not verified germline calls. A residual association may still reflect unmeasured lineage, donor, selection, engineering or study effects. Frequency/prediction is not proof of folding, physical necessity, causality or novelty. No novelty claim is made without a separate literature assessment.
