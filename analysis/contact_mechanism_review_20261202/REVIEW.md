# Review of the proposed contact-mechanism analysis

2 December 2026. **Recommendation: decompose the existing contact association before selecting or spending on a mechanistic assay.** The direction is useful, but the proposed selection into observed-contact strata needs to change. These are composition/cohort checks, not completed mechanism-specific regressions.

## What independently reproduced

The contact file contains 7,099 edges across 673 domain representatives. Its 463 citation labels comprise **360 known publications and 103 fallback PDB labels**, not 463 verified publications.

At IMGT57 there are 797 edges across 374 contacting domains:532 edges have neither residue classified as charged,11 domains have an opposite-charge residue pair, and 6 have opposite charged atoms within 3 Å. At 66 the corresponding values are 864 edges,396 contacting domains,611 neither-charged edges,22 opposite-charge domains and 11 with charged atoms within 3 Å. S57 contributes 150 domains and 289 edges,263 of them neither-charged.

The cited 93.4% and 100% values refer to **closest residue-pair atom contacts involving at least one sidechain**, not fractions of domains or necessarily the sidechain of 57/66. The actual outside-site closest atom is sidechain in 72.6% of 57 edges and 91.3% of 66 edges. Closest-atom classification is not a complete energetic description of the residue pair.

The six short R57–acidic contacts reproduce:5IMM,8IM0,8YVO,9H6V,9G5K and 9GCN. They span **six different exact framework sequences**, five resolved publications and one unresolved publication label. Recurrence across backgrounds is interesting; it is not matched variation within a background, verified lineage independence or a complete natural-origin audit. The partners include insertion labels 111A and 111D; preserve those labels.

## The decisive cohort restriction

The original E22 model was independently reconstructed with the same covariates and publication fixed effects. Both 262-domain sets and the original+26.574pp/+20.562pp effects reproduce exactly. The 262 rows occupy 96 publication strata; residual exposure variation after covariate adjustment identifies 76 active publication groups at 57 and 78 at 66.

| Domain count in E22's 262 informative rows | IMGT57 | IMGT66 |
|---|---:|---:|
| Any recorded contact |152|158|
| At least one opposite-charge residue pair |3|7|
| Opposite charged atoms within 3 Å |2|2|

Only **8IM0-B and 8YVO-A** of the six R57 short-contact examples survive these restrictions. Each is in a different publication. **5IMM itself provides no identifying within-publication length contrast.** The six broad examples are useful candidate backgrounds, but are not six matched observations supporting a charged-mechanism slope in E22.

Sparse positive events clustered in two publications require an explicit outcome-support check; the original gate based on exposure information alone would not establish a robust mechanism-specific result. A numerical regression could still return a coefficient, but the availability of that coefficient would not repair the missing independent positive-event support.

## What the chemistry does and does not say

“Neither charged” means neither residue is D/E/K/R, and histidine is recorded separately. It does **not** mean nonpolar, purely hydrophobic, or incapable of hydrogen bonding. Serine, asparagine and tyrosine provide polar groups. Many 57 edges are backbone–sidechain. The supported description is **predominantly nonionic contacts, frequently involving a sidechain**, with the energetic mechanism unresolved.

A≤3 Å charged-atom contact is a narrowly defined putative ionic geometry, not measured salt-bridge energy. Keep the existing≤4 Å ionic definition and 3/3.5 Å sensitivity thresholds distinct. Do not choose the threshold that produces the preferred conclusion.

## A better reanalysis design

1. Freeze the original eligible observations, controls and missing-coordinate rules. Retain the zero-contact domains. At a site, reconstruct the actual risk set from observed coordinates; missing atoms are not no contact.
2. Create chemistry-specific **outcomes** for every eligible domain: any contact of that class, number of distinct CDR3 partners in that class, and that count divided by the stated loop denominator. Do not first restrict to domains already exhibiting the selected contact. Otherwise “any contact” is selected to equal 1 and the estimand changes; conditioning on a consequence of length/chemistry can also introduce selection bias. [Primary methodological discussion](https://doi.org/10.1093/ije/dyx206).
3. Separate two classification axes: residue-pair chemistry and which side supplies backbone versus sidechain atoms. Use the existing five chemistry labels as an exhaustive primary decomposition; investigate polar/aromatic/aliphatic features in a clearly defined secondary analysis. A different classification need not represent mutually exclusive energetic mechanisms.
4. For mutually exclusive edge categories, partner counts and partners/length can be additively decomposed on identical rows using the same linear design. The fitted component slopes should sum to the original slope as a verification check. Any-contact probabilities do **not** add because one domain can contain several classes.
5. Separately quantify **opportunity**: the number of observed chemically eligible CDR3 residues at each length and the first-three/interior/last-three zones. For an R57 site, an acidic partner cannot occur without an available D/E. Separate overall association from association conditional on composition/eligible-partner opportunity; these answer different questions. State how zero eligible-partner counts and missing atoms are handled.
6. Stratification or interactions by the **site's sequence identity**, such as S57/R57 or Y66/N66, may be informative because those states exist for contacting and noncontacting domains. Require actual within-publication length overlap in each group. A site main-effect adjustment in E22 does not test an identity×length interaction.
7. Report exposure-support and positive-event-publication counts, effect uncertainty, deletion sensitivity and a prespecified multiplicity family. Compare slopes directly; one significant p value and one nonsignificant p value do not demonstrate a difference. Treat the charged 57 subset as sparse unless broader justified definitions supply real support.
8. Do not treat normalized fractions narrowly missing BY as evidence for a mechanism. The effect sizes, intervals, denominator and new decomposition—not threshold proximity—must drive interpretation.

This extension remains exploratory because it follows examination of the same outcomes. It would identify which recorded contact classes accompany the length association, not prove their contribution to folding energy.

## Consequence for P01 and other branches

P01 is a **specific Nb 119 contact-network perturbation**, not a representative test of the entire 57/66 length association. Its four variants also hold CDR3 length fixed, so even a convincing thermal interaction would not demonstrate length dependence. Generalizing that interaction needs additional backgrounds and controlled loop variants. Its residues contact antigen and W58 contributes to the same network; isolated salt-bridge causation remains a stronger claim than the experiment can immediately support.

Rarity alone does not make P01 useless: a rare contact can have a large stability effect in its background. But P01 should not currently be advertised as validation of E22. The new analysis can justify retaining it as a charged-contact pilot, moving priority to a better-supported S57/Y66 interaction, or keeping separate experiments for distinct mechanisms. **Y66 is not automatically the better perturbation solely because it is common.** Actual partner geometry and the distinction between aromatic packing and polar interactions matter.

G52 is limited by both concentrated support **and uncertainty**: the current ungated conservative p=.0635 and interval includes zero. Re-fitting the same nonoverlapping cells cannot solve identification, but retrieving new matched contrasts elsewhere in the existing larger catalogue or better nucleotide/donor evidence may help. “No further analysis of any existing repertoire can help” is too absolute.

The pooled cysteine-switch claim is not confirmed. That does not dismiss a perturbation of an experimentally observed disulfide, especially with published intervention controls. Likewise, current model outputs are useful for triage and hypothesis generation but should not be treated as measured mechanism labels; the benchmark does not prove all future prediction-assisted analyses impossible.

## Audit files

- `composition_by_cohort.csv`: broad and exact-E22 composition, with separate edge/domain denominators.
- `six_short_charged_contacts_at57.csv`: identities, ancestry proxies, exact framework strings and retention flags.
- `audit_summary.json`: counts, original E22 reproduction and source checksum.

No new mechanism-specific tests, structure predictions, assay orders or designer changes were made during this review.
