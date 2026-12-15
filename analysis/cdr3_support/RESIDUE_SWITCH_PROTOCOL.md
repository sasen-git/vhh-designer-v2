# Residue-switch analysis — 24 November 2026

Explore what predicts C/A at IMGT55 in FARG/FERG and T/S at IMGT57 in FQRL; extend to every supported two/three-state candidate at the previously examined sites 55, 57 and 66. These are identity-prediction outcomes, not folding or causal outcomes. All other framework/CDR1/CDR2 sites are candidate predictors.

## Scope and frozen choices

The prior frequency atlas already selected the biological questions. This is exploratory, not a preregistered independent discovery study. Before fitting, enumerate all tetrad/site candidates from its six length bins. A supported bin has >=100 observations and >=5 programmes. Select a fixed pair if its mean coverage across supported bins is >=75% (at least three bins), or any supported bin reaches 80%; both states must have >=5% mean frequency. Otherwise select a fixed triple if mean coverage is >=80% (at least three bins), or any supported bin reaches 85%; all three states must have >=5% mean frequency. Retain the three requested seed cases regardless. Record all screening decisions.

Use all available near-CDR3 representatives from the earlier 9–26-aa cohort, not the previous 25,978-row general benchmark. Up to 5,000 minimum-SHA sequences per programme/tetrad enter training, selected before filtering target identity. Keep all available rows for descriptive denominators. A modeled case needs >=150 selected-state rows, >=25 per state, >=3 programmes containing each state and >=5 programmes overall. Sparse cases are reported, not silently omitted. Whole programmes follow the original frozen five-fold split. Near-CDR3 filtering is an imperfect clone proxy.

Primary predictions are conditional on the observed target belonging to the selected pair/triple; report this coverage prominently. Seed cases also receive models including an explicit OTHER state, to test how results change outside the conditional subset.

## Inputs and leakage protection

- A: target-masked nearest-alpaca V/J amino-acid ancestry proxies, distances and ambiguity/coverage. These are **not verified germline assignments**; residual lineage confounding remains possible.
- L: CDR3 length.
- C: CDR3 amino-acid composition; formal K+R−D−E charge and density; positive/negative/H fractions; cysteine presence/count/location; aromatic/hydrophobic/polar/glycine/proline summaries; five N/C endpoint residues; composition and charge of disjoint first-three/middle/last-three segments and the central five residues.
- F: other framework amino-acid identities, excluding the target and constant tetrad positions.
- O: other CDR1/CDR2 identities and lengths. Their compositional summaries use only numbered base residues and omit the target. No unmasked CDR2 sequence composition is used to predict position57.
- D: all 400 CDR3 dipeptide frequencies, fixed in advance rather than mined from outer-test labels. Used for seed diagnostics and interpretable residual trees.

Changing the target amino acid must leave every input unchanged. Study identity is used for splitting, weighting, residual centering and inference, never as an unseen-study predictor. Sequence IDs are never predictors.

## Modeling and recursive transfer

Fit fixed, conservative categorical gradient-boosting classifiers for prior, A, AL, ALC, ALF, ALO, ALFO and full ALCFO blocks. Seeds additionally receive full+dipeptides and AL/full models with OTHER retained. No held-out hyperparameter tuning. Report study-balanced log loss, multiclass Brier, accuracy, within-study balanced accuracy and binary AUROC where both states are present.

For interpretable layers, cross-fit AL predictions within the outer-training programmes, subtract them from one-hot outcomes, then remove programme means from those residuals. Fit a depth-three regression tree to the residuals using target-free L/C/D/F/O features; length is retained to allow interactions beyond the AL baseline. Each tree correction is shrunk by a fixed factor of 0.5. Evaluate corrections at depths 1/2/3 on untouched outer-study rows. All node choices stay inside training data. A point-estimate tree is explanatory only; performance comes from the outer held-out predictions.

At each target position, take the seed's outer-training-selected features (55: FERG; 57: FQRL; 66: largest supported candidate if any) into other tetrads. Refit a depth-two residual tree using that feature template in each recipient tetrad. Then fit a second depth-two tree to remaining residuals using the wider feature bank. Compare ancestry baseline, transferred feature template, and template plus additional layer on held-out studies. This tests **feature reuse with recipient refitting**, not zero-shot probability transfer. Seed feature selection never sees the recipient's held-out programmes.

## Inference and stopping

Pair model errors within programmes, use programme-bootstrap intervals conditional on fitted models, cluster-level t tests, and joint BH correction over declared model-comparison families. Keep negative results. Accuracy alone is insufficient under class imbalance.

For selected interpretable signals, assess within-study effects with target-masked ancestry and length controls, overlap counts and leave-study-out sensitivity; distinguish these exploratory selected-feature estimates from predictive validation. Assess whether framework predictors still hold within inferred V/J strata and whether CDR3 signals add beyond framework. Do not call an association fully germline-independent or causal.

Continue from seed cases through every supported candidate and its added residual layer. A further layer is useful only if it improves held-out error consistently; lack of an improvement is a stopping result, not proof that no biological effect exists. No designer rules are updated by this analysis.

## Gene-call recovery and exploratory follow-up

Source OAS nucleotide-derived V/J annotations were recovered after the initial ancestry-proxy run, by canonical-domain → original-input SHA256 → source-row joins, retaining only matching programmes. Calls must be consistent across linked observations; comma/semicolon/multiple-call strings are excluded. Reference species prefixes are part of gene identity. These remain inferred primary calls, not verified genotypes or proof of unambiguous assignment. Some reference species differ from the source organism. A stricter subset requires every linked V-call reference species to match the organism; this criterion does not establish complete or correct germline coverage.

For every supported case, refit on the identical call-available subset: masked ancestry alone, masked ancestry plus provider V/J and organism, then length, CDR3, framework and other-CDR blocks. Do not use unmasked nucleotide mutation-identity scores. Provider calls themselves used the target-containing nucleotide sequence, so these are conditioning/sensitivity analyses, not target-masked predictive inputs. Use the original programme splits. Compare against an uninformative training-frequency predictor as a sanity check.

After noticing the CDR1/CDR3 cysteine co-occurrence in the seed cases, evaluate fixed cysteine, charge and endpoint feature blocks, plus the two binary CDR1/CDR3 cysteine flags, at the other position55 candidates. Compare the full model with this smaller cysteine model to seek an additional explanatory layer. This is an exploratory follow-up chosen using these data, not independent confirmation. The gene-model comparison family contains all such additions, including negative results.

For a uniform final matrix, also evaluate these fixed biochemical blocks in the supported position57 cases. Add target-masked local germline-divergence summaries (CDR1, CDR2 and framework mismatch count/fraction and biochemical-composition changes) as a final diagnostic, using only compatible alpaca-reference calls and leaving other reference species missing. Test both the small mutation-summary model and its addition to the full model. These models introduce no target residue into the local divergence calculation. They are included in the same expanded sensitivity correction, not promoted to a separate favorable family.

The localization scan uses exact study × V/J × organism (when available) × CDR3 length strata. Each binary outcome is a selected state versus the remaining selected states; all three outcomes are retained for three-state cases. Report within-stratum linear probability effects and programme-clustered intervals. Numeric predictors are standardized within the original modeled case. Targeted cysteine contrasts additionally control the other loop's cysteine flag. A quality audit found that residualizing rare predictors on mutation burden could make non-informative studies appear to contribute; the final scan therefore uses exact-stratum centering and measures overlap before any joint-feature projection. An inferential test requires at least five actually informative programmes, 100 informative rows and residual exposure sum of squares ≥10. All remaining estimates are marked unsupported. These exploratory estimates are corrected together and are not used as independent validation of the selected features. The support gate was added during analysis, not preregistered.

Programme bootstraps condition on fitted predictions and are not full retraining bootstraps. The small number of programmes, inherited source composition, imperfect near-CDR3 clone filtering and uncertain germline calls limit conclusions. No held-out donor/genotype data, causal mutation experiment or folding assay is claimed.
