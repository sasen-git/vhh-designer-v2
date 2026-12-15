# CDR3 length prediction — all VHH candidates

Frozen before model fitting, 2026-11-23. No YQRF restriction or focused comparison.

## Population and sampling

Use the complete-domain, exact-sequence-deduplicated crossdb-v1 inventory (38,509,428 domains), not the historical 128-tetrad panel. Sample up to 50,000 domains per indexed study by the smallest SHA256 sequence identifiers; retain every study. This is a reproducible, study-balanced sample, not a fit to every database row. Unlinked domains cannot participate in study-transfer validation. Require agreement with the inventory's numbered framework and CDR3 length, and nonempty CDR1, CDR2 and CDR3; do not trim target length outliers. Keep missing predictor positions as an explicit category.

Wang/Zhang (PRJNA1148326/PRJNA1291406) form one programme. Hanke2020/2022 (PRJNA638614/PRJNA814713) form one programme conservatively, without claiming the same donor. Remove domains recorded in multiple programmes. Collapse identical CDR3 amino-acid strings within a programme to one minimum-hash domain and exclude strings shared across programmes. These are redundancy controls, not true clonotyping. A stricter sensitivity analysis collapses equal-length CDR3 connected components joined by one substitution; transitive chaining is possible. Retain exact sequence, study and programme provenance.

## Predictors and leakage exclusions

Target: insertion-preserving IMGT CDR3 length, positions 105–117 including insertions.

Compare: tetrad (42/49/50/52); designer vernier (2/4/41/47/52/66/67/68/69/71/76/78/82/87/89/91/94); their union (20 distinct positions); all frameworks; CDR1/2 alone; all frameworks plus CDR1/2 residues; and the latter plus CDR1/2 lengths and physicochemical summaries. Amino acids are categorical, never ordinal. CDR1/2 insertions are represented by insertion count and whole-loop summaries; individual insertion identities are not exhaustively modeled.

Never use CDR3 residues, composition, aligned occupancy, target-derived clusters, total sequence length, sequence IDs, source identity, or study identity as prediction features. Framework4 is allowed but reported separately because it is linked to J ancestry and the CDR3 junction. Reference controls use framework-only nearest alpaca V and FR4-only J matching; they are imperfect ancestry proxies, especially for other species, not validated germline calls.

## Search and evaluation

Use grouped cross-validation by programme; programmes with fewer than 1,000 usable representatives are a separate small-study challenge set. Primary metric is mean study MAE (amino acids), equally weighting studies, with RMSE, R², ±2-AA accuracy and baseline-relative improvement. Report individual studies and uncertainty obtained by resampling study scores, not treating millions of sequences as independent studies.

Use additive one-hot ridge regression and fixed-complexity categorical histogram gradient boosting to separate additive and interacting signals. Models and preprocessing see training folds only. No early stopping on evaluation studies. Search individual residues and small sets inside outer training folds: inner grouped validation ranks single-position models, then sequentially adds promising positions using regularized combination tables. Evaluate the selected subsets on the outer held-out studies. The winning cross-validation score is an exploratory model comparison, not a prospective confirmation or causal result.

Follow the leading signals with pair/conditional summaries, masked ancestry controls, framework4 ablation, redundancy sensitivity and study-specific direction checks. Any follow-up chosen from outer results is explicitly exploratory. Distinguish a useful length predictor from a validated folding, binding, or grafting rule. Do not change designer rule bundles.

## Resources

Bound DuckDB memory (6 GB) and spill (12 GB), use at most four analysis threads, preserve at least 170 GiB free disk. Store sampled features and predictions compactly; do not duplicate the full database.
