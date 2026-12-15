# Revised 57/66 contact analysis and experimental decision

2 December 2026. [Open the visual report](results/report.html). All results are retrospective, exploratory associations in experimental structures. No assays, additional predictions or designer updates were performed.

## Decision

For testing the recurring 57/66 surface, **prioritize the nonionic contact network of PorM_01, starting with Y66–L112C and a companion S57 perturbation**, rather than presenting P01 as validation of E22. Keep P01 as a separate, narrower experiment on Nb119's charged contact network. This is a reasoned experimental-priority choice, not a statistically established superiority of Y66 over other amino acids.

The strongest new chemistry result is **neither-charged contact presence at 57**. The strongest new atom-class result is **sidechain–sidechain partner count at 66**. They pass BH within their respective analysis families, but neither passes the more conservative BY correction. No new primary chemistry test passes BY. The evidence therefore narrows the hypothesis; it does not establish a folding mechanism.

## What was retained

The original E22 controls and representative selection remain: publication fixed effects, species, masked V/J assignment proxies, site amino acid, masked V mismatch and J mismatch counts, and near-CDR3 clone-redundancy filtering. These are proxy controls, not verified individual germlines or complete clone lineage reconstruction.

Of 517 eligible known-publication representatives, **262 domains in 96 publications** have within-publication length variation. Both sites use those same 262 domains. After the remaining covariates, 76 publication groups at 57 and 78 at 66 provide exposure information. The comparison retains **110 noncontacting domains at 57 and 104 at 66**. The original six coefficients, confidence intervals and conservative p values reproduce to numerical precision.

Original observed-coordinate eligibility was retained. Full coordinate reinspection found a smaller complete-standard-heavy-atom subset: 244 informative domains at 57 and 242 at 66. It is a sensitivity analysis, not a replacement selected for favorable results. Missing eligible charged atoms remove one informative domain per site from ionic-geometry fits; those unavailable outcomes are not set to zero. Unknown amino acids cannot meet the complete-heavy-atom definition.

## The chemistry decomposition

All effects below are per **four additional CDR3 residues**. Intervals are pointwise 95% intervals. “Neither charged” excludes D/E/K/R and handles histidine separately, but includes polar residues such as S, N and Y. “One charged” is not an opposite-charge salt bridge.

| Outcome | IMGT57 effect [95% interval] | IMGT66 effect [95% interval] |
|---|---:|---:|
| Original: any contact, percentage points | +26.57 [12.71, 40.44] | +20.56 [6.65, 34.47] |
| Neither-charged contact present, percentage points | **+24.32 [9.57, 39.08]** | +14.75 [0.52, 28.98] |
| Neither-charged partner count | +0.411 [0.072, 0.749] | +0.441 [0.130, 0.752] |
| One-charged partner count | +0.264 [−0.011, 0.538] | +0.190 [−0.016, 0.397] |
| Opposite-charge partner count | −0.005 [−0.021, 0.012], insufficient support | +0.061 [−0.009, 0.130] |
| Neither-charged partners / full loop length, percentage points | +1.740 [−0.078, 3.559] | +1.636 [0.019, 3.253] |

The five chemistry-specific count and fraction coefficients sum exactly to the original total on identical rows. Neither-charged counts account for approximately 60% and 62% of the **point-estimate decomposition** at 57 and 66; these are not proportions of causal explanation or energy. Contact-presence effects do not add, because a domain can contain several classes.

There are 36 primary chemistry tests, including six explicit neither-minus-opposite contrasts. At 57, neither-charged presence has BH q=.030 / BY q=.125. Its direct presence-slope contrast against opposite charge also has BH q=.030 / BY q=.125. Neither-charged count has BH q=.130 at 57 and .072 at 66; neither passes the primary correction. None of the chemistry-specific loop-normalized fractions passes BH.

### The charged branch is sparse, not disproved

The 57 opposite-charge outcome has three positive domains but only **two exposure-active event publications**. It fails the new independent-outcome support gate. Even a numerical coefficient with a narrow model-based interval cannot establish equivalence or absence of energetic effects. At 66 there are seven opposite-charge domains across seven active event publications, but the association is uncertain and does not pass correction.

For actual opposite charged atoms within 4 Å, the 57 count slope is −0.0043 and still support-limited; the 66 slope is +0.0393 [−0.0220, 0.1005], BH q=.411 across six ionic tests. The 3 and 3.5 Å sensitivities do not supply a robust charged-mechanism result. These geometric definitions are not protonation, solvation or energy calculations.

## Closest atoms and available partners

At 66, the sidechain–sidechain count slope is **+0.520 [0.216, 0.824]**, BH q=.025 / BY q=.094 across 24 secondary atom tests. At 57, both site-sidechain/loop-backbone and sidechain–sidechain counts increase, but neither passes that family's BH correction. This classification describes the closest atoms; other atoms in the same residue pair may contribute.

The opportunity analysis controls the number of observed, chemically eligible partners in the first three residues, interior and last three residues. It keeps zero-opportunity domains and adds missing-loop-residue count. The neither-charged count slopes become:

| Site | Original controls | Plus eligible-partner opportunity |
|---|---:|---:|
| 57 | +0.411 [0.072, 0.749] | **+0.085 [−0.481, 0.652]** |
| 66 | +0.441 [0.130, 0.752] | **+0.156 [−0.345, 0.657]** |

No opportunity-adjusted test passes correction. Longer loops supply additional possible partners, and this deserves explicit treatment. However, these coefficients estimate a different conditional association. Length and available-partner count are related, intervals widen, and conditioning on composition is not an identified mediation analysis. We cannot conclude that composition fully explains the original association, or that geometry no longer matters.

## Identity, ancestry and sensitivity checks

Neither the S57-versus-R57 nor Y66-versus-N66 length interaction is supported. In the all-contact count model, the interaction estimates are −0.568 [−2.545, 1.408] and −0.246 [−1.238, 0.746], respectively. S57 alone retains 60 within-study informative domains, Y66 alone 62; R57 alone is not adequately estimable under the existing controls. The N66 subgroup has inadequate independent outcome support. The data do not identify a special Y66 length law.

Neither-charged count effects remain positive at 4/5 Å, without extra disulfides, with complete heavy atoms and within exact publication × species × masked-V × masked-J strata. The strict-ancestry estimates are +0.414 [0.096, 0.733] at 57 and +0.564 [0.119, 1.009] at 66, on 122 domains. Precision and corrected strength vary; these sensitivities cannot rescue failed primary tests. Complete-heavy-atom and 5 Å results at 66 pass BH within the separate sensitivity family, but none passes BY.

## Concrete experimental target: PorM_01

PorM_01 is an experimentally characterized llama nanobody with an antigen-free structure [5LZ0](https://www.rcsb.org/structure/5LZ0) and PorM-bound structure [6EY0](https://www.rcsb.org/structure/6EY0). Its generation and crystallization were reported in the [original PorM nanobody study](https://doi.org/10.1107/S2053230X17005969), followed by the [PorM structural study](https://www.nature.com/articles/s41467-017-02784-7). These sources establish provenance, not our new mechanistic hypothesis.

We independently re-read the atom coordinates and verified the full variable-domain sequence is identical across the two entries. The six inspected chains are repeated observations of **one sequence**, not six independent backgrounds.

| Local contact | Antigen-free 5LZ0 A/B | PorM-bound 6EY0 E/F/G/H | Interpretation |
|---|---:|---:|---|
| Y66–L112C | 3.994–4.020 Å | 3.678–3.754 Å | Closest atoms are sidechain carbons; plausible packing contact |
| S57 OG–G110 O | 2.642–2.677 Å | 2.620–2.742 Å | Polar sidechain to loop backbone; hydrogen-bond-compatible distance, not an energy measurement |

**L112C means leucine at the IMGT insertion label 112C. It does not mean cysteine.** Both Y66 and L112C are beyond 4.5 Å from annotated antigen in all four bound chains (Y66 6.24–6.68 Å; L112C 5.82–5.93 Å). S57 is also beyond 4.5 Å, but G110 contacts antigen at approximately 2.97–3.07 Å. The two inspected apo chains do not contact this local pair in the asymmetric unit; crystallographic symmetry mates were not exhaustively audited. Crystal structures do not establish solution persistence.

The Y66–L112C contact is present before antigen binding and is a cleaner starting point for an **antigen-free packing-network perturbation** than Nb119's antigen-contacting charged pair. Its apo distance lies close to 4 Å, underscoring that our threshold is an operational definition. Y66 also contacts nearby arginine residues; the experiment would not isolate one pair's energy automatically.

Proposed first panel: parent, Y66A, L112C→A and the double mutant; add Y66F as an aromatic-preserving/hydroxyl-removing comparison. S57A is a useful companion perturbation of the backbone-contacting surface. These are untested suggestions, not a final order or evidence that alanine is the optimal mutation. Mutating G110 would alter flexibility while retaining a backbone oxygen, so it is not a clean deletion of the observed oxygen contact.

Primary measurements should be antigen-free recovery/monomer quality and thermal or equilibrium stability with independent preparations. A double-mutant interaction in Tm is thermal nonadditivity, not an equilibrium coupling energy. Equilibrium free-energy interpretation requires reversible unfolding under common conditions. Experimental structure or solution evidence is needed to determine whether the intended contact changes.

To test the **length** hypothesis, extend beyond a fixed-length cycle: compare controlled loop-length variants in several backgrounds, measure a contact-state × length interaction, and measure architecture/quality rather than assigning shape from unvalidated predictions. Insertions may change loop geometry, so preservation of the intended architecture must be checked. The current analysis does not specify a universal minimum number of contact sites per CDR3 length.

## Reproducibility and statistical safeguards

The plan was frozen before fitting the new endpoints, after the earlier composition audit. Chemistry outcomes are not used to select the cohort. This avoids an additional selection problem from conditioning on contact presence; broader structural selection remains. See the [primary discussion of selection/collider bias](https://pmc.ncbi.nlm.nih.gov/articles/PMC5837306/).

Tests retain the original conservative maximum of publication-clustered CR1, full publication-deletion jackknife and fixed-seed cluster-score sign-flip p values. Confidence intervals use the larger CR1/jackknife standard error. Original exposure gates remain; additionally, at least five active event publications and five with within-study outcome variation are needed. These pragmatic thresholds do not guarantee rare-event inference. For contrasts, nonzero outcome and within-study contrast variation determine the event support.

Correction families: 36 primary chemistry; 24 atom; 6 ionic; 12 ionic-threshold sensitivity; 10 opportunity; 12 identity/interaction; 50 chemistry sensitivity. Six original fits are reproduction only. Failed support gates receive p=1 for multiplicity accounting; raw ungated values remain available. Matrix calculations were checked against the original estimator and full-dummy least squares. The implementation preserves the common length slope when estimating identity interactions, including informative comparison-identity publications.

The deliverable contains seven reusable SVG/PNG figures, an offline interactive report with four experimental structure examples and clickable annotated sequences, all fitted outcomes/support measures, per-domain zeros and coordinate audits. No new finding is labeled independently replicated, causal or experimentally validated. No model predictions were used as outcomes.
