# Associations after ancestry-proxy controls

Checked 22 November 2026. Retrospective research follow-up; designer rules and folding scores were not updated.

**Ten of 69 preselected binary associations survive the specified proxy-control screen. Two have published biological counterparts; eight remain potentially new associations, not established discoveries.** Of the other tests, three weaken, two vary in direction, and 54 lack enough comparable data to meet the recurrence requirement. Underpowered comparisons are not failures of biology.

## What was separated

The original 174 rule passes contain 118 CDR3–FR4 junction or FR4 outcomes. Twenty-three exactly match a six-residue motif in a J reference; 95 are further junction-linked patterns for which inheritance is plausible. These are retained in a separate inventory, not ranked as new residual framework associations. A reference motif does not assign an allele to every matching observation. V-reference compatibility checks only the V-encoded residue/loop states. For scaffold rules it checks the hallmark and outcome residue, not the complete family condition, because V references lack recombined CDR3 cysteines.

The remaining 56 framework rules and all 13 earlier pair/CDR hypotheses that passed their original two-study screen were analysed. This is a follow-up of selected hypotheses, not a new unbiased genome-wide discovery scan. Earlier three-/four-way and charge-neighborhood tests remain exploratory in their original sections; they were not silently promoted by this binary screen.

## Leading results

| Association | Strict median directional OR | Near-CDR3 median directional OR | Matching / supported studies, strict → near | Interpretation |
|---|---:|---:|---|---|
| A24 + A25 | 2.37 | 2.37 | 7/7 → 6/6 | Broadest potentially new residual lead; joint state also occurs in 59 V references. |
| S68 + glycine-poor CDR2 (≤5% G) | 2.93 | 2.39 | 5/5 → 4/4 | Targeted search did not establish an exact published counterpart; joint state absent from the checked references. |
| Q49 + short CDR2 (≤7 residues) | 2.96 | 5.08 | 5/5 → 5/5 | Stronger effect, but V-gene/loop architecture remains a plausible explanation. |
| V42 + aromatic-rich CDR1 (>25% F/W/Y) | 2.94 | 3.22 | 5/5 → 5/5 | Effect varies considerably among studies; compatible with many inherited references. |
| L52 + short CDR2 | 2.53 | 4.83 | 6/6 → 5/5 | Residual association; do not claim a new mechanism. |
| Y42 + short CDR2 | 2.37 | 3.61 | 5/5 → 5/5 | Same caveat concerning inherited loop architecture. |
| F_C2 / FERF → A15 | 2.27 | 2.72 | 3/3 → 3/3 | Narrower scaffold-specific candidate. |
| F_C2 / FERF → M39 | 2.00 | 2.28 | 3/3 → 3/3 | Narrower scaffold-specific candidate. |
| C55 + CDR3 cysteine | 2.68 | 2.16 | 5/5 → 5/5 | Published relationship; corroboration, not novelty. |
| F42 + long CDR3 (≥15 residues) | 1.64 | 1.95 | 7/7 → 6/6 | Published relationship; corroboration, not novelty. |

These are odds ratios, not lift. Medians are computed on the log scale across separate study estimates (the geometric midpoint for an even number of studies); they are not a donor-weighted meta-analysis or a mutation-benefit prediction. For C55 we originally tested zero CDR3 cysteines; the presentation complements that outcome and reciprocates the OR and interval. Exact original values remain in JSON.

The C55 relationship is documented by [Fernández-Quintero et al.](https://onlinelibrary.wiley.com/doi/full/10.1002/pro.5176). A sequence pairing does not prove a disulfide bond in each row. The F42/long-CDR3 comparison has a counterpart in [Zhang et al.](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1647230/full). Source repertoire overlap remains unresolved. Searches for A24/A25 and S68/CDR2 glycine did not establish exact matches; this was not an exhaustive novelty review.

## Controls and denominators

1. Start with 3,565,942 final representatives from the prior uncapped seven-study analysis. It already selected one minimum sequence-hash representative per exact CDR3/hallmark/CDR1-length/CDR2-length group and symmetrically removed cross-study proxy or representative-sequence overlap.
2. Recover full insertion-aware CDR3 and run identifiers by matching full-domain hashes to the original files. Validate region-length reconstruction, CDR3 length and ending. Recovery rates exceed 99.6% in every study. Missing provenance is excluded from adjusted comparisons.
3. For **each test separately**, find the nearest set of 73 functional alpaca V references on common occupied framework columns in positions 1–104. Exclude all tested positions, all CDR1/2 columns, and the hallmark positions used in rule-family/context definitions. Retain tied best reference sets; require at least 90% of the remaining assignment columns to be observed. This coverage criterion is not 90% sequence identity.
4. Assign J-reference groups from FR4 alone. Anchor the conserved W at IMGT118; one library J-reference record has a padding offset that would otherwise shift the alignment. Use only columns present in every J reference. Identical FR4s, including IGHJ2/3/5, remain indistinguishable. No CDR3-ending information enters J assignment.
5. Estimate each association separately within each study, stratifying on run × masked V × J, then adding minimum-reference mismatch bins with cutoffs 3/6/10. Earlier within-hallmark hypotheses also retain hallmark stratification. Rule tests retain their original scaffold-family population. Family restrictions can themselves introduce selection effects.
6. Retain a stratum only when all four binary-table cells have at least ten representatives. Estimate an inverse-variance weighted mean log OR across these strata. Export coverage, count-model intervals and subgroup I². Matched raw estimates use the same covered records, allowing inspection of population loss versus adjustment. Different strata can still have different effects.
7. Repeat strict adjustment after keeping one minimum-hash representative per equal-length CDR3 connected component with edges at ≤1 amino-acid substitution, within run × J group. This deliberately merges across V assignments. Transitive components can span multiple substitutions; convergent unrelated clones can merge. Retained fractions vary from about 14% to 61%. This is a strong redundancy sensitivity, **not biological clonotyping**.

The ranking rule was written before these expanded estimates: at least three studies, ≥80% matching the original direction, median directional OR ≥1.5, and ≥1,000 covered representatives plus ≥5% coverage in each counted study. Both strict and near-CDR3 stages must pass. Ranking uses the smaller stage-specific median directional OR. Studies below the threshold are still shown. They are not cherry-picked away from the audit.

## Interpretation and next validation

The original references are alpaca-only, while our studies include llama, Bactrian camel and engineered libraries. CDR1/2 are excluded to avoid assigning ancestry from the outcome itself, but this reduces ancestry resolution—particularly for associations involving inherited loop lengths. Somatic mutation, unobserved alleles, primer effects, selection rounds, donor structure and species composition remain potential explanations. Mismatch bins are a sensitivity control, not a mutation-rate estimate.

A24/A25 illustrates why two labels are needed: **reference-compatible** describes the joint state; **survives proxy controls** describes a conditional statistical association. Neither establishes a folding benefit. S68/CDR2 glycine is an attractive follow-up because it survives the screen and is not an observed reference combination, but absent references are not proof of novelty.

Preserve the additional OAS-nano studies as future validation, map original nucleotide and sample metadata, audit exact/near-clone overlap and primer effects, and predeclare the primary A24/A25 and S68/CDR2-glycine hypotheses before inspecting their outcome associations. Other residual candidates can be secondary tests. Evaluate functional utility separately with measured stability/expression data or experiments.

Files: `results.json`/`results.csv` contain all 69 tests; `recovery_audit.json` gives provenance recovery; `PLAN.md` records the criteria; `databases.json` and the download manifest provide access routes. The scripts cache local intermediate arrays and never change active designer bundles.
