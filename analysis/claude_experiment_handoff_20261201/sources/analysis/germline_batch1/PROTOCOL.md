# Batch 1: six candidate sites, audited ancestry and study controls

Frozen before new outcome fits, 2026-11-27. This is a targeted follow-up of previously explored data, not an independent replication or a preregistration.

## Questions and contrasts

All positions use IMGT numbering. Test F42−Y42; G52−L52, F52−L52, W52−L52; C55−A55; D62−G62; Y66−N66; R80−S80. Position 62 is in CDR2; 55 is the FR2 boundary. Each contrast restricts to its two observed states. Other states are counted but are not pooled into an arbitrary comparator.

Three primary outcomes: CDR3 length in the existing broad sequence sample; fraction of midpoint ±2 CDR3 residues contacting framework in experimental structures; CDR3 reach in Å in experimental structures. Contact fraction measures local fold-back and reach measures extension; neither labels a literal base kink. Architecture models additionally adjust for length using a cubic spline. These are association tests, not mutation effects or folding-success predictions.

## Audit before inference

Use all 73 available functional alpaca V reference proteins and the six existing J reference tails. Preserve every tied nearest reference. Compare unmasked ancestry to ancestry with all six candidate positions withheld. Only framework positions shared by all V references enter this proxy; position 62 was never part of it. Record missing coverage, mismatch distance, ties, margins and changes. An identical amino-acid sequence cannot resolve synonymous nucleotide alleles or a gene versus somatic mutation. These are ancestry proxies, not genotypes. Non-alpaca sequences are cross-species proxies.

Recover original provider V/J calls, alternate V calls, species, donor labels and source provenance for the full existing primary sequence sample. Separate consistent primary calls from alternate-call ambiguity and species/reference mismatch. Never call a provider label experimentally verified. Provider calls use the tested residue, so compare with target-masked ancestry rather than treating them as independent truth.

## Cohorts and controls

Reuse the SHA-selected, source-audited sample; do not resample after viewing results. Primary sequence analysis uses one representative per existing equal-length CDR3 connected component with edges at ≤1 AA substitution, excluding cross-programme components. This is a redundancy sensitivity, not true clonotyping; true clone IDs are unavailable. Include all VHH programmes, with known synthetic CeVICA excluded in a specified sensitivity. Excluding CeVICA alone does not establish a natural-only cohort.

For structures, use experimental domains only; build equivalent near-CDR3 components and choose the lowest-resolution-value representative (stable instance-ID tiebreak). Unknown resolution comes last. Preserve all structures as a sensitivity. Separate known publication identities from PDB-only grouping and check alpaca-only results.

Primary controlled estimator: within-stratum linear regression, with strata = study/programme × full masked V tie set × J tie set × species (provider species when available, otherwise explicitly unknown). Use mismatches as numeric covariates; architecture also uses length spline terms. A stratum must contain both compared states. Cluster uncertainty by study/programme. Require at least five informative studies and adequate residual degrees of freedom for inferential status; otherwise report the estimate as sparse/exploratory or not identifiable. Report overlap and effective study support, not only total N. No extrapolation between ancestry strata.

Also report marginal and study-only estimates on the same redundancy-reduced cohort, leave-one-study-out stability, per-study estimates, strict provider-call controls (consistent species-matching V/J labels; ambiguous alternates tracked), full exact-CDR3 sequence representatives, and non-synthetic sensitivity. If provider controls or exact ancestry matching remove the signal, classify it as unresolved rather than validated.

Use study-clustered finite-sample t intervals and a null-imposed cluster score sign-flip test (enumeration for ≤16 informative studies; deterministic Monte Carlo otherwise). The conservative primary p value is the larger of t-test and sign-flip p values. Apply BH across the 24 prespecified contrast × outcome tests, counting non-estimable tests as p=1. Sensitivity results have their own labels and do not replace primary tests. A small p value does not prove cross-study consistency, novelty or causality.

## Deliverables and verification

Audited cohort and reference tables; all test results and denominators; germline audit visuals; raw-to-controlled forest plots and study consistency plots; a readable report with scientific limitations and next experiments. Verify masking, sample alignment, duplicate control, within-stratum estimator against explicit dummy regression, null/perfect-confounding behavior, confidence calculations and the 24-test correction. Do not update the designer or generate synthetic structural evidence.

## Audit-driven clarifications and supplementary checks (2026-11-27)

After the assignment audit and initial fits, add separately labelled single-position masking, ≤5 masked-framework mismatch sensitivity, and agreement between unique masked protein candidate and species-matching provider call. Compare masked versus provider controls on the same provider-eligible cohort and, more strictly, iteratively intersected overlap rows. These checks are exploratory sensitivities, not additional primary discoveries. In final fits, match the full original source-study link set exactly inside strata; cluster uncertainty at the broader programme level (merging related Hanke and Wang/Zhang studies). This is stricter than using programme alone as a study intercept. Multi-study sequences retain their complete study-link set; they are not duplicated into multiple observations. The allele labels remain inferred, even in the agreement subset.

The sign-flip calculation enumerates sign configurations when feasible, but assumes symmetric independent programme-level errors; it is not an exact randomized-experiment test. The reported t intervals are not simultaneous intervals and are not obtained by inverting the conservative max(t-test, sign-flip) p value. Thus an interval can exclude zero while the reported p/q does not pass the evidence gate.
