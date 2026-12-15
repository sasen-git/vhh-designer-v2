# Site amino-acid identity versus CDR3 and hallmark context

Analysis plan recorded 24 November 2026, after inspecting the existing cohort and the previous two-bin summaries, before fitting the new models. This is a new exploratory analysis, not a preregistered study or causal test.

## Questions and scope

1. Rebuild P(outside-site amino acid | CDR3-length bin) in three-residue bins: 9–11, 12–14, 15–17, 18–20, 21–23, 24–26.
2. Compare the information in length, CDR3 composition and end residues, and the framework tetrad (IMGT 42/49/50/52).
3. Ask whether CDR3 adds held-out information after ancestry and tetrad, and whether individual associations survive study adjustment.

Primary sites are 42, 52, 55, 57 and 66, matching the prior site-frequency figure. Descriptive tables and an exploratory association scan cover all 107 previously eligible outside positions. No hallmark-family restriction is applied.

## Cohorts

- Same 674 unique experimental structural domains as the prior controlled analysis. Per-site missing or unknown amino acids are excluded from prediction; all descriptive denominators are explicit. These are selected solved proteins, not a folding-success/failure cohort. Longest-bin n=19 is a limitation.
- Broader repertoire check uses the existing study-balanced, exact-CDR3-deduplicated sample. Frequencies use all eligible 9–26-residue representatives. For computational prediction, retain the existing <=1-substitution CDR3 connected-component representatives, excluding components shared between programmes; remove CDR3 strings matching the structural cohort; select up to 2,000 minimum-hash representatives per programme among the 13 programmes with at least 1,000 primary examples. Report this sampling and excluded small programmes explicitly. This provides a broader sequence-population check, not independent validation of contacts, folding, or causal mechanisms. Source/study overlap remains possible, and no true clone assignments are available.

## Leakage safeguards

- Exclude the target site from the tetrad predictors when predicting position 42 or 52 (and any tetrad position in the exploratory scan).
- Recompute V/J ancestry proxies with the target site masked; never reuse an unmasked mismatch score as a predictor.
- Study/identical-CDR3 connected groups are held out together in structural prediction. Repertoire prediction holds programmes out; near-CDR3 components spanning programmes were excluded by the existing preprocessing.
- Fit all encoders/scalers on training folds. No contact geometry, other outside residues or target-site amino acid is used as a prediction feature, except through the declared target-masked ancestry summaries and other tetrad sites.
- CDR3 is permitted because the outcome is outside-site identity, not CDR3 length. Composition is normalized by loop length; models adding CDR3 are compared with baselines already containing length. No exact full-CDR3 lookup is used.

## Models and endpoints

Fixed-regularization multinomial logistic models, evaluated by grouped cross-validation. Primary feature blocks: ancestry/species A; length L (fixed spline basis); tetrad T (remaining sites and their joint category); CDR3 composition C (20 amino-acid fractions); six terminal residues E (first and last three). Compare prior, A, A+L, A+T, A+C+E, A+L+T, A+L+C+E, A+T+C+E, and full A+L+T+C+E. Decompose the full model using A+L+T+C and A+L+T+E. All models use an explicit probability floor for classes absent from a training fold.

Report group-weighted log loss, multiclass Brier error, accuracy, per-group results, and paired improvements with group-bootstrap intervals conditional on fitted predictions. Correct the prespecified model-block comparisons across sites; intervals do not include complete model-training uncertainty. These are comparative predictive results, not conditional mutual information or proof of causation. Fixed regularization avoids choosing models using test outcomes. Any nonlinear follow-up or alternate regularization is labeled exploratory and evaluated on the same held-out design.

## Associations

For site amino acids with >=20 positive and >=20 negative structural observations, and >=10 publications containing the amino acid, use publication fixed effects, species and target-masked V/J proxies. Test length adjusted for the remaining tetrad. Test CDR3 composition and sufficiently supported terminal identities adjusted for length and tetrad. Retain all eligible tests, including nulls and unidentifiable fits, and correct the search jointly. A supported pattern must have exposure variation in >=8 publications. Report frequencies, effect units, sample/study counts, uncertainty and lack of common support. Follow leads into the repertoire cohort with programme-level contrasts; treat broad repertoire sample size as correlated sequence information, not millions of independent experiments.

## Interpretation

A strong raw trend can reflect germline composition, study selection, synthetic library design, loop length or other sequence correlations. An association does not show that choosing an amino acid improves folding. Tetrad positions must be labeled as predicted from the *other* tetrad residues. Separate known cysteine/disulfide-compatible patterns from potentially new conditional leads; do not assign novelty based on statistical significance.

## Outputs

Three-residue-bin frequency matrices with study counts; held-out model comparisons; full controlled association tables; a signal-specific follow-up; publication-ready figures and a plain-language report. The designer is not updated by this analysis.

## Recorded exploratory extensions after inspecting initial structural results

The initial models showed a stronger remaining-tetrad contribution and possible endpoint-only gains. The following are explicitly post-hoc diagnostics on the existing folds, not new confirmation data: standalone L/T/CDR3 comparisons; length-given-tetrad and separate composition/end additions (120 paired comparisons across sites/cohorts in the final primary comparison file); shallow nonlinear binary models for G52, F52, C55 and Y66 (eight comparisons); C55 cysteine-presence/count/fraction diagnostics (eight comparisons); and endpoint single-addition/leave-one-out models for 42 and 66 (24 comparisons). Per-family corrections do not constitute control over every adaptive analysis in the project. The original plan hash remains in cohorts.json; verification records the final document hash.
