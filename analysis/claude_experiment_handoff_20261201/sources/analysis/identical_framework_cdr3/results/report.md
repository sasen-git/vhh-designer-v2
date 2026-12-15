# CDR3 consistency within completely identical frameworks

28 November 2026 · exploratory analysis across the full VHH inventory

**Update:** [Independent predictor and training-overlap audit](../../independent_structure_validation/results/report.html) now supersedes the original model calibration. Synthetic 9G13 is excluded from active analysis. Tamarind authentication works; wet-lab access and experimental measurements remain pending.

[Open the interactive report](report.html). It contains both matching hierarchies, CDR3 length distributions, rotatable structure comparisons, clickable annotated sequences, contact partners and model uncertainty.

## Main findings

1. **Identical sequence outside CDR3 does not specify one CDR3 sequence or length.** There are 1,249,456 repeated groups identical in all four framework segments and both other CDRs. Of these, 247,097 (19.8%) contain multiple CDR3 lengths. For groups with at least 100 distinct sequences, that fraction is 80.6%. These are observations in repositories, not functional validation of every member or an estimate of maximum tolerated diversity.
2. **There are experimentally observed cases where contact geometry survives substantial CDR3 sequence change.** In the selected equal-length, exact-framework subset with known publications, 28 pairs from 12 framework backgrounds all have framework-aligned CDR3 Cα RMSD below 1.39 Å. Their median contact-fingerprint overlap is 83.4%. Related constructs, engineering histories and shared publications limit independence and generality.
3. **No simple cross-study chemical or length relationship survived the matched analysis.** Fourteen tests on the full study-linked catalogue covered both directions of charge, cysteine presence, proline, glycine, aromatic and hydrophobic fractions, and loop length. Minimum adjusted q = 0.693. This does not rule out nonlinear, architecture-specific or residue-pair interactions.
4. **The apparent sequence trend is sensitive to deduplication and close-CDR3 relatedness.** Exact outside-CDR3 matches necessarily have different CDR3s in a full-domain-deduplicated inventory. One-edit CDR1/2 neighbours can retain identical CDR3s. A naive trend mixes these different situations. Removing pairs within close-CDR3 connected components eliminates the corrected main association; those components are not verified clones and the sensitivity may also remove real structural signal.
5. **Structure predictions are useful for triage, but their uncertainty is substantial.** The active panel contains 157 sequences after the synthetic exclusion; both NanoBodyBuilder2 and IgFold now have four native models per case. Only 56 of the 114 repertoire cases have unanimous midpoint-contact categories across all four ensemble members. Structure buckets are exploratory, not experimentally validated folding classes.

## Exhaustive catalogue and requested bins

The starting inventory contains 38,509,428 distinct full-domain amino-acid sequences. Valid shared-framework annotations gave 8,900,857 candidate domains; 61 ambiguous framework reconstructions were excluded, leaving 8,900,796 records. Seventeen are singletons after requiring exact framework boundaries, so 8,900,779 domains belong to repeated strict framework groups.

| Exact matching requirement | Repeated groups | Domains in repeated groups |
|---|---:|---:|
| FR1, FR2, FR3, FR4 | 1,949,019 | 8,900,779 |
| Framework + CDR2 | 1,624,529 | 6,623,462 |
| Framework + CDR1 | 1,574,962 | 6,331,990 |
| Framework + CDR1 + CDR2 | 1,249,456 | 4,704,681 |

Framework identity includes both residue identity and the boundaries between the four segments; a matching concatenated framework string alone is insufficient. The four regions are IMGT 1–26, 39–55, 66–104 and 118–128, including insertions within those numbered regions.

Both requested directions were enumerated across 5,445,571 distinct CDR1/CDR2 contexts:

- Exact framework + exact CDR2, then rank CDR1: **12,309,518 context pairs**.
- Exact framework + exact CDR1, then rank CDR2: **9,829,323 context pairs**.

The rank prioritises minimum global unit edit distance. Ties prefer conservative BLOSUM62 changes, maximising BLOSUM score among minimum-edit alignments with a −6 gap score. Loop-length differences are retained. These are context comparisons, not independent experiments. The local `inspect_context.py` retrieves either hierarchy and example CDR3s with study/source links for any context. Four large examples are embedded in the report.

## Study, framework and relatedness controls

The full chemistry analysis uses **8,771,259 domains with exactly one original study link**. Within each programme, each framework receives equal total weight. Chemistry comparisons hold framework, the other CDR, original study and CDR3 length fixed, with variable-loop length as a covariate. Length tests do not condition on their CDR3-length outcome. Programme effects are averaged equally; known overlapping studies are merged. The tests use the larger of the programme t-test and sign-flip p values, with Benjamini–Hochberg correction across 14 comparisons.

The full catalogue does not independently recover species or clonotypes for every record. The detailed panel provides a separate species-matched sensitivity: **101,481 domains, 19,573 frameworks and 3,558,921 within-framework pairs**, restricted for inference to the same original study, species and single programme. Fixed strata include the exact other CDR. Exact observed frameworks control measured scaffold sequence; they do not establish germline or donor identity.

In the initial pair regressions, every 10-percentage-point increase in CDR1 dissimilarity was associated with −3.03 points of CDR3 dissimilarity when CDR2 was fixed; the reverse direction gave −2.91 points. Both q ≈ 0.0028. These are not convincing compensation rules. The zero-edit baseline has a deduplication constraint, and the curve is non-monotonic. Excluding within-component pairs shrank these estimates to −0.53 (q = 0.418) and −0.28 (q = 0.846). Restricting further to positive variable-loop edits yielded no corrected trend.

The full-catalogue length slopes were small and uncertain: +0.038 CDR3 residues per extra CDR1 residue (95% interval −0.142 to +0.219), and +0.009 per extra CDR2 residue (−0.102 to +0.120). Neither supports reliable length compensation.

The detailed panel's 22 biochemical/site tests also produced no corrected signal. Cysteine at IMGT38 had only two eligible programmes, so the lack of significance there is especially inconclusive. Full results, support counts and per-programme effects are downloadable.

## Experimental structures and contact sites

The 673-domain active experimental set contains 17 repeated exact frameworks, 43 domains and 44 pairs. Forty-one pairs have equal CDR3 length; 28 of those have known publications and span 12 frameworks. All 41 have CDR3 RMSD below 1.39 Å. The primary report emphasises the known-publication subset and treats comparisons descriptively.

Examples, after framework Cα alignment:

| Pair | Fixed other CDR | Variable-loop edits | CDR3 edits / length | CDR3 RMSD | Contact overlap |
|---|---|---:|---:|---:|---:|
| 9EZU-B / 5IMM-B | CDR1 | 5 in CDR2 | 7 / 18 | 0.87 Å | 68.2% |
| 4POY-A / 2P4A-B | CDR2 | 4 in CDR1 | 7 / 14 | 1.07 Å | 77.8% |
| 6DBA-A / 6U14-B | CDR2 | 1 in CDR1 | 1 / 16 | 0.48 Å | 93.9% |

Distance is global unit edit distance; an edit is not necessarily a same-position substitution. The first two comparisons illustrate similar observed shapes, but do not isolate causation from antigen selection, engineering or lineage.

Contacts use minimum heavy-atom distance ≤4.5 Å, excluding local sequence neighbours fewer than four residues apart. Fingerprints retain outside IMGT position and CDR3 zone: first three positions, interior, last three. Across the known-publication equal-length pairs, recurrent sites include CDR1 38 and framework positions 39, 40 and 42. Contact conservation at these sites is complete in this small sample; 55 and 66 also conserve contacts across the nine represented framework backgrounds in which they occur. Site 57 is less conserved. The denominator is pairs where the site contacts CDR3 in either structure, not every VHH. Framework matching already fixes framework amino acids, so this cannot establish which alternative framework amino acid is preferred.

The residue-level CSV gives amino-acid identities and their actual CDR3 partners, plus whether the nearest contact involves backbone atoms. Backbone participation does not imply that side-chain identity has no influence.

The R303 disulfide intervention provides a useful known mechanism: IMGT C38 in CDR1 links to C110 in CDR3. The published C→A mutant retains similar coarse structure but has lower thermal stability and poorer recovery after heating. Shape/contact similarity therefore cannot substitute for a stability measurement. [Mendoza et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7096713/).

## Synthetic exclusion and independent prediction audit

Synthetic-library 9G13 is excluded from the active experimental set and the 157-sequence model panel. The historical files are retained separately for provenance. It is not used as evidence for a natural extended-loop architecture.

The [independent validation report](../../independent_structure_validation/results/report.html) supersedes the original model calibration. Four IgFold and four NanoBodyBuilder2 members are available for each active case. Only nine of the 43 experimental references have no close hit detected in either published supervision pool; both methods recover CDR3 within 2 Å in only 2/9. Median CDR3 error in this small screened set is 5.46 Å for NBB2 and 7.32 Å for IgFold. A paired framework-weighted comparison does not establish a reliable winner.

The report compares identical atom subsets and provides overlap tiers, uncertainty, rotatable structures and a 12-sequence experimental pilot. All-heavy-atom categories in this earlier sequence/structure analysis differ from the backbone/Cβ category used for predictor fairness. Shape buckets remain exploratory. Expanded prediction and designer scoring are on hold.

## Interpretation and next action

The strongest useful hypothesis is **conserved contact geometry with flexible sequence chemistry**, with architecture and disulfide arrangement as separate variables. No universal new CDR1/2-to-CDR3 rule has been established by this batch.

The next discriminating experiment is a matched scaffold with multiple CDR3s, independently supported structure predictions, and separate single/double substitutions at an observed CDR3–CDR1/2 contact. Include compensatory double mutants and noncontact controls, and measure monomer fraction, expression, thermal stability and refolding separately. Whole programmes and close CDR3 clusters should be held out for generalisation tests.

IgFold comparison and training-overlap auditing are now complete for the frozen panel. Tamarind authentication works; its account still reports wetLabAccess=false. The exact sequence panel and assay plan are prepared locally, but no lab quote or order has been sent. No designer scores were changed.

## Verification

Independent checks passed for 500 freshly numbered/reconstructed domains; exhaustive graph edge counts; 1,000 independently recomputed edit/BLOSUM scores; all original 46 experimental framework alignments (44 remain active after exclusion) and 41 equal-length CDR3 RMSDs; every predicted shape-bucket bound; all 632 ensemble summaries; the full-catalogue regression algebra; programme averaging and multiple-testing correction. Scientific figures were inspected and report files checked statically. Live browser interaction testing was unavailable under the browser access policy.
