# Batch 1 — germline audit and CDR3 associations

Executed 27 November 2026. IMGT positions 42, 52, 55, 62, 66 and 80. All VHHs; no tetrad-specific restriction.

## What the batch establishes

G52 versus L52 is the strongest length-associated candidate in this batch. Three contrasts pass the primary BH correction (G52/L52, D62/G62 and R80/S80); only G52/L52 also passes the more conservative BY correction for dependence among tests. None is established as a causal, germline-independent or clone-independent mechanism. No architecture association is established under the strict controls.

![Length associations](figures/length_associations.png)

| Contrast (IMGT) | Primary effect [95% CI], aa | BH q / BY q | Provider-call effect [95% CI], aa | Interpretation |
| --- | --- | --- | --- | --- |
| F42 − Y42 | +1.95 [+0.42, +3.47] | 0.0766 / 0.2892 | +0.89 [+0.57, +1.22] | Secondary lead; primary q > 0.05 |
| G52 − L52 | +3.81 [+2.19, +5.43] | 0.0117 / 0.0442 | +1.74 [+0.29, +3.20] | Leading candidate; uncertainty remains |
| F52 − L52 | +1.94 [+1.24, +2.64] | 0.1009 / 0.3811 | -0.24 [-0.59, +0.11] | Sensitive to ancestry control |
| W52 − L52 | -0.48 [-1.01, +0.04] | 0.7687 / 1.0000 | -0.50 [-1.25, +0.24] | No primary support; subset-only lead |
| C55 − A55 | +1.46 [+0.69, +2.23] | 0.0516 / 0.1950 | +0.11 [-0.29, +0.50] | Largely attenuated by gene-call control |
| D62 − G62 | +0.56 [+0.19, +0.94] | 0.0463 / 0.1748 | +0.30 [+0.08, +0.52] | Small conditional signal; needs replication |
| Y66 − N66 | +0.94 [+0.11, +1.77] | 0.1009 / 0.3811 | +0.22 [-0.45, +0.88] | No primary support; ancestry-sensitive |
| R80 − S80 | -1.01 [-1.33, -0.68] | 0.0374 / 0.1410 | -0.38 [-0.73, -0.02] | Secondary candidate; strict check inconclusive |

The primary controlled estimates are conditional mean differences, not exact-length prediction accuracy, structural necessity, or the effect of experimentally changing a residue.

## Germline assignment audit

The audit covered 353,493 exact-CDR3 representatives. Original provider metadata were recovered for 270,732 (76.6%). Of those, 128,425 had consistent primary V/J calls with both reference species matching the organism; 142,223 had a V-reference species mismatch. After near-CDR3 redundancy reduction, 88,589 of 269,480 representatives retained the species-matching consistent calls. These are inferred nucleotide-derived labels, not experimentally verified animal genotypes.

Using the five tested framework positions in the ancestry calculation gives 242,278 unique nearest V assignments (68.5%). Withholding them reduces this to 181,670 (51.4%); 190,343 sequences change their best-reference tie set, including 18,203 with no shared candidate before and after masking. IMGT62 is CDR2 and was never used by the framework-only ancestry proxy. The 73 reference genes form 72 distinct complete framework profiles before masking and 68 after masking. Sequence mutations, distance and tied near-matches create substantially more ambiguity than reference identity alone.

251,050 metadata-linked sequences have an alternate V call; this does not automatically mean an equal-quality assignment. For 17,716 sequences, the primary and second support values are equal to within 0.01 log10 units. These are descriptive provider-score flags, not calibrated confidence probabilities. Provider calls agree with at least one masked protein candidate for 182,794 of 270,519 sequences with consistent primary V/J labels (67.6%). The masked median framework distance is nine amino acids. A unique nearest reference is therefore not sufficient to call the germline confidently.

![Assignment audit](figures/assignment_audit.png)

## Length: the leading signal and what weakens it

G52/L52 has a primary difference of **+3.81 aa [2.19, 5.43]**, qBH=0.0117 and qBY=0.0442, using 111,192 overlapping representatives across 15 programmes. It is positive in all 13 individually estimable programme fits. Leaving out any one programme gives +3.11 to +4.23 aa. Effective programme support is about 6.2, reflecting unequal contributions; the largest supplies 26.8% of residual exposure information.

The magnitude drops to **+2.10 aa** when only position 52 is withheld from ancestry assignment, and **+2.67 aa** when the other five target sites are also adjusted. With original species-matching provider V/J calls it is **+1.74 aa [0.29, 3.20]**, using 47,611 representatives across seven programmes. Its conservative p=0.0313 does not pass the separate eight-sensitivity BH correction. In the stricter provider/unique-masked agreement subset it is **+0.92 aa [−0.64, 2.49]**, so that subset does not establish the effect. Donor matching gives +1.63 aa [−1.63, 4.89] from only three programmes. This is the best follow-up candidate, not a finished discovery.

![G52 sensitivities](figures/g52_sensitivity.png)

R80/S80 and D62/G62 pass the primary BH screen, with −1.01 aa and +0.56 aa respectively, but do not pass BY and remain inconclusive under the strict agreement checks. F42/Y42 is directionally interesting but misses the primary correction. F52/L52 and Y66/N66 are strongly ancestry-sensitive. W52/L52 becomes more negative in the strict agreement subset (−1.25 aa), but its primary test fails; that subset result is a secondary hypothesis, not a rescued primary finding.

## Is the attenuation just a different sample?

No: an additional check iteratively retained rows that had residue-state overlap under both ancestry definitions, then fit both controls to exactly the same rows. For C55/A55, 35,856 identical rows give +2.72 aa with masked protein ancestry versus +0.06 aa with original provider calls. For G52/L52 the corresponding same-row contrast is +5.38 versus +1.65 aa. The precise row counts for every contrast are in the downloadable results. Provider calls use the tested residue and may over-control or misclassify ancestry, while broad masking may under-control it. Neither is a gold standard; the discrepancy is a finding that must guide follow-up.

![Same-row ancestry comparison](figures/same_rows_controls.png)

## Architecture: inconclusive, not disproven

The experimental cohort contains 674 unique domains, reduced to 616 near-CDR3 representatives (516 with a known publication; 437 publication-or-PDB groups overall). Most candidates lack both amino-acid states within the same publication, species and masked V/J ancestry group. G52/L52, W52/L52, C55/A55 and R80/S80 have zero such overlap. D62/G62 has five overlapping structures and Y66/N66 fourteen, but the length/covariate adjustment exhausts their residual degrees of freedom. F52/L52 has nineteen structures and only five residual degrees of freedom, below the planned inferential gate.

F42/Y42 is the only pair with adequate residual information for the planned architecture inference: 32 structures in ten groups. Its adjusted contact difference is −3.0 percentage points [−24.4, +18.3], and reach difference −1.02 Å [−4.39, +2.35]. Neither supports an association. The broad unadjusted F42/Y42 contact difference is +32.5 percentage points, but the fully controlled sample is much smaller; loss of significance cannot be interpreted as proof that ancestry explains the entire raw difference.

![Architecture support](figures/architecture_support.png)

Midpoint contact measures the fraction of CDR3 residues within ±2 positions of its geometric midpoint that have a framework heavy-atom contact within 4.5 Å: five residues for odd lengths and four for even lengths. Reach is the maximum CDR3 Cα distance from the midpoint of Cα positions 104 and 118. Architecture models condition on length. These measurements capture local fold-back and extension, **not a canonical kink/extended base classification**, and no predicted structures were treated as experimental evidence.

## What “controlling clones” means here

No reliable clone identifier was available. The sequence analysis uses one representative per equal-length CDR3 connected component with ≤1 amino-acid substitution per edge and excludes components spanning programmes. Exact-CDR3 representatives provide a sensitivity check. Structural data were independently reduced to one best-resolution representative per equivalent near-CDR3 component. These controls reduce redundancy; they cannot establish independence of real B-cell clones. Within-clone length regression is not possible with this proxy because its definition holds length constant. Donor-label matching leaves only three informative programmes, so it does not resolve the limitation.

## Design, uncertainty and limitations

This is an analysis sample, not the entire database: it reuses the existing deterministic selection of up to 50,000 domains per source study, followed by exact- and near-CDR3 redundancy filters. All VHH hallmark groups are eligible. For each contrast, only the two named amino-acid states are compared. The primary sequence estimator compares rows within the exact original source-study link set × full masked V tie set × J tie set × species. It also adjusts for V/J mismatch counts. Related studies share one uncertainty cluster (Hanke and Wang/Zhang programmes); multi-study sequence links remain one observation. Structural comparisons use publication/PDB groups and also adjust for CDR3 length with a cubic spline. Only strata containing both residue states contribute. Uncertainty uses study-clustered CR1 t intervals. The testing p value is the larger of the t-test and null-imposed cluster-score sign-flip p values. The latter assumes symmetric programme-level errors; enumeration does not make this an exact randomized-experiment test. At least five informative programmes and eight residual degrees of freedom are required for inferential status.

The primary sample includes 36,771 known synthetic CeVICA representatives; excluding them leaves the G52/L52 estimate essentially unchanged at +3.81 aa. That exclusion alone does not establish a natural-only cohort. This is targeted follow-up of data already explored, not a held-out replication. BH correction covers the 24 planned contrast × endpoint tests, not all previous project searches. The BY calculation is a separate, more conservative dependence sensitivity. Non-identifiable or sparse tests count as p=1 in that correction, but are displayed as unavailable rather than biological nulls. Provider and agreement sensitivity p values are corrected separately across eight length contrasts; none passes that separate BH family. Pointwise t intervals are not simultaneous and do not invert the conservative combined p value, so an interval can exclude zero while its p/q fails the evidence gate. Species and donor metadata are incomplete; cross-species nearest-alpaca ancestry is especially uncertain. Missing IMGT62 can be a numbered CDR2 gap, not a failed residue measurement. Structures are selected experimental/engineered molecules and may include antigen or crystal-environment effects.

## Next batch

Prioritize G52/L52 for a genuinely independent cohort with species-specific nucleotide germline assignments and donor/clone identifiers. Inspect the contrary provider-controlled study, PRJDB13473, before fitting another global interaction model. Keep D62/G62 and R80/S80 as smaller secondary candidates. Treat C55 as a cysteine-topology hypothesis rather than a validated independent length rule. For architecture, the missing resource is matched variation: seek or generate pairs in the same independently assigned germline and study that vary at the target residue, with independent CDR3 lineages and comparable lengths. Fit loop-contact and reach outcomes first; add explicit kink geometry only after measuring it. An engineered residue swap can test accommodation, conformation and stability across fixed loop lengths; it cannot itself change the encoded CDR3 length. Use prediction models to select such experiments, not as independent proof of the discovered association.

## Files and reproducibility

- [Visual report](report.html), [primary results](primary_results.csv), [all results with sensitivity q values](all_results_with_sensitivity_q.csv), [reader summary](reader_summary.csv).
- [Per-study estimates](per_study.csv), [leave-one-programme-out estimates](leave_one_study_out.csv), [audit-driven sensitivity results](audit_sensitivity.csv).
- [Gene × site × amino-acid state counts](gene_site_state_counts.csv), [experimental structures in overlap cells](experimental_structure_overlap.csv), [assignment by species](assignment_by_species.csv), [reference profile collisions](reference_profile_collisions.csv).
- [Frozen protocol and recorded clarifications](../PROTOCOL.md), [verification checks](verification.json). Data snapshots remain in `data_library/derived/germline-batch1-v1`; no source rows were overwritten.

All estimates were generated locally from existing sequence and experimental structure data. No designer rules, prediction scores, external services or paid modelling jobs were changed or launched. This batch does not assess literature novelty.
