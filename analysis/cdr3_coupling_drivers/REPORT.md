# What drives CDR3–CDR1/2 similarity?

28 November 2026. Exploratory follow-up of the fixed-length CDR3 neighbourhood analysis. [Open the visual report](results/report.html).

## Main conclusion

The strongest measured predictor of CDR1/2 sequence dissimilarity is the difference between the surrounding frameworks. Similar CDR3s still have more similar CDR1/2 sequences after tighter matching, but the effect shrinks. Experimental structures show a recurring connection between the beginning of CDR3 and the end of CDR1, particularly IMGT position 38. This contact location is much more conserved than its amino-acid identity.

The data do **not** establish which CDR3 mutation causally forces a CDR1/2 replacement. There is also no supported general rule that an increase in CDR1 length is compensated by a decrease in CDR2 length.

## 1. How much is shared background?

The working panel contains 673,111 distinct full domains and 354,355 distinct CDR3s. The new substitution analysis uses 89,078 single-residue CDR3 comparisons, corresponding to 80,668 unique CDR3 pairs and 16,710 near-CDR3 components. These are dependent repertoire observations, not independent mutation experiments.

The stricter control experiment holds study, species label, complete tied V/J ancestry assignment and exact CDR3 length constant. Controls additionally match framework substitution count, numbered gap differences and common observed framework positions relative to the anchor. Distant controls differ at five or more CDR3 residues. Where the observed framework is identical, the control's framework must also be identical.

There were 171,260 eligible comparisons after excluding 25,203 with differing species labels, often known versus unknown. Controls were found for 63,281 after 256 draws. This is a matchable subset, not a representative census of all possible VHH pairings. A failed search does not prove that a suitable control does not exist.

For the same **22,223 one-residue comparisons**, involving 6,120 component/programme blocks and 13 sufficiently supported programmes:

| Outcome | Original matched controls | With framework-burden matching | Residual 95% interval | Residual adjusted q |
|---|---:|---:|---:|---:|
| CDR1 identity surplus | 23.38 pp | **13.50 pp** | 3.08 to 23.93 pp | 0.0232 |
| CDR2 identity surplus | 25.42 pp | **15.97 pp** | 7.34 to 24.59 pp | 0.00664 |

The paired reduction is 9.87 pp for CDR1 and 9.45 pp for CDR2 (q=0.000366 for each). These reductions are about 42% and 37% of the original surplus in this same subset. They are **not causal fractions of variance explained**.

Matching mismatch burden does not match every framework identity. The identical-framework-only subset has 640 one-residue comparisons and only three sufficiently supported programmes; its estimates are not inferential. Shared lineage, antigen selection, synthetic-library design and other background differences remain unresolved.

Held-out prediction reaches the same broad conclusion. Thirteen source programmes were each held out, with every shared near-CDR3 component removed from training. Mean prediction error for CDR1/2 dissimilarity decreases from 19.79 pp with ancestry/length/reference-mismatch features to 11.88 pp with framework differences. Adding CDR3 position, chemistry and exact exchange gives 11.97 pp. Nonlinear models give 10.27 pp with framework features and 10.31 pp after adding CDR3 features. These additions yield no reliable improvement in the tested models.

## 2. Which CDR1/2 positions stay fixed at a given CDR3 length?

Across 366 well-supported, well-occupied exact-length × base-position cells, no single amino acid reaches 95% programme-balanced frequency. The maximum is G27 at CDR3 length 23, at about 89.7%. Numbered gaps are not treated as amino-acid conservation.

At CDR3 length 18:

| Site | Modal amino acid and frequency | Fixed inside an identical-CDR3 group |
|---|---:|---:|
| CDR1 27 | G, 87.3% | 81.5% of eligible groups |
| CDR1 37 | Y, 58.8% | 63.7% |
| CDR1 38 | A, 40.5% | 65.5% |
| CDR2 56 | I, 74.0% | 76.7% |
| CDR2 57 | S, 38.1% | 65.5% |
| CDR2 63 | G, 63.1% | 72.4% |
| CDR2 64 | S, 34.3% | 61.8% |
| CDR2 65 | T, 72.8% | 73.6% |

“Fixed inside a group” asks whether every member of an exact-CDR3 × study × species × inferred-V/J group has the same nonmissing residue. Groups require at least three distinct full domains. Different groups can be fixed at different amino acids. Frequencies balance components and programmes; they are not raw percentages of all domains.

The within-group analysis covers 21,914 eligible groups and 217,883 domains. Site summaries require sufficient independent-component support. No individual exact-length/site neighbour-matching effect survives the 947-test family after framework matching (minimum q≈0.107).

## 3. The clearest structural explanation

The experimental analysis includes 563 distinct full-sequence representatives from 361 resolved publications. Another 111 structures without resolved publication records were excluded. Contacts require minimum heavy-atom distance ≤4.5 Å and sequence separation ≥4.

* CDR1 position **38** contacts CDR3 in **563/563** structures.
* CDR3's **second residue** contacts CDR1 in all 563; the specific N2–38 contact occurs in **559/563**.
* Programme/publication-balanced contact frequencies are approximately 96.9% for CDR1 37, 75.5% for CDR1 36, 52.7% for CDR2 57, and 29.4% for CDR2 64.
* Only 353/563 structures have any CDR3–CDR2 contact, whereas all have a CDR3–CDR1 contact.

The location of the contact is stable, but its chemistry can vary. At position 38, the closest atoms are backbone–backbone in 1,609/2,870 residue-pair contacts (56.1%), backbone–side-chain in 785 and side-chain–side-chain in 476. A recurring backbone geometry is therefore a plausible reason the contact need not demand a fixed side chain. Closest-atom categories are not hydrogen-bond assignments, and repository variability is not experimental proof of tolerance.

Conversely, G27 is highly conserved in sequence but position 27 contacts CDR3 in only about 2% of the balanced structural sample. Conservation can reflect inherited or local-fold constraints rather than direct CDR3 contacts.

The visual report includes real, rotatable Cα traces for 5IVN chain A (FERG with an extra C55–CDR3 disulfide), 9EZU chain A (18-aa CDR3 without an extra disulfide), and 7ON5 chain A (long CDR3 with a framework-detached midpoint). Exact heavy-atom partners and distances are linked to selectable sequence residues. The drawn contact connectors join Cα markers for navigation and do not represent the measured atom-to-atom distance.

### Sequence identity is not structural identity

4POY-A and 4PPT-A have identical CDR1 (`GYPHPYLH`) and CDR2 (`MDSGGGGT`) sequences. Their 14-residue CDR3s differ at residue 6, Q versus E. After framework superposition, framework Cα RMSD is 0.38 Å, but CDR1 RMSD is 4.69 Å and CDR2 RMSD is 2.44 Å.

**Ligand/state also differs**, so these structures cannot isolate a Q6E effect. They illustrate why unchanged CDR1/2 sequences can conceal substantial conformational changes. This metal-switch behaviour was already reported by [Fanning et al. (2014)](https://pubmed.ncbi.nlm.nih.gov/25143596/); it is not a new mechanistic discovery from this analysis. Deposits: [4POY](https://www.rcsb.org/structure/4POY), [4PPT](https://www.rcsb.org/structure/4PPT).

Only 11 experimental structure pairs have identical CDR3 lengths and exactly one CDR3 substitution; eight share inferred V/J, and four share a publication. This is insufficient for a general mutation-specific structural regression.

## 4. Do CDR1 and CDR2 lengths compensate?

Among within-study, same-inferred-ancestry, one-residue CDR3 neighbours:

| CDR1/2 length pattern | Balanced frequency |
|---|---:|
| Both unchanged | 88.91% |
| Only one changes | 9.34% |
| Both change in opposite directions | 0.89% |
| Both change in the same direction | 0.86% |
| Exact nonzero cancellation, a subset of opposite changes | **0.32% of all pairs** |

The within-study/species/V/J/exact-CDR3-length CDR2-on-CDR1 slope is −0.042 aa per aa (95% interval −0.107 to +0.023; q=0.321). Excluding CeVICA does not change the conclusion. Among the small subset where both lengths change, opposing changes are about 51.5%, with six sufficiently supported programmes. That conditional proportion does not establish compensation.

CDR1 + CDR2 averages about 15.6–15.9 residues across CDR3 lengths 8–28. Total CDR length therefore rises almost one-for-one with CDR3 length. This does not imply a constant three-dimensional paratope shape: [Gordon et al. (2026)](https://www.nature.com/articles/s42003-026-09594-y) distinguish loop length from compactness and other structural properties.

## 5. Which substitutions or properties are the strongest leads?

Primary models use exact study × species × tied-V/J × exact-CDR3-length strata, component weighting, framework mismatch percentage and gap differences. Effects are summarized across source programmes; the more conservative of programme-level t and sign-flip p values is used, followed by disclosed BH families.

The framework difference term survives for both loop outcomes (q=0.00415). Its effect is +2.49 pp CDR1 dissimilarity and +2.47 pp CDR2 dissimilarity per one percentage point of framework mismatch. Framework effects also survive at 16 individual CDR1/2 base positions.

No primary CDR3 positional or chemical feature survives correction. No exact amino-acid exchange survives the family of 190 possible exchanges × two outcomes. No CDR3 feature survives the separate 374-test site-level family (minimum q≈0.146). The tests include substitution position, end-distance, BLOSUM62 penalty, charge, cysteine, proline, glycine, aromatic and hydrophobic changes.

Specific exploratory leads remain:

* Proline exchanges initially associate with *less* CDR1/2 dissimilarity; evidence weakens after framework adjustment. Primary CDR1 effect −1.30 pp, q≈0.100.
* A charge term passes in the equal-CDR1/2-length subset for CDR2 (−0.84 pp, q≈0.037), but not the primary analysis. It is an isolated sensitivity result, not a robust rule.
* N↔Y is among the strongest unadjusted exact-exchange leads for increased CDR1 dissimilarity (+4.98 pp, 11 programmes), and P↔T for decreased CDR2 dissimilarity (−2.49 pp, nine programmes). Both have adjusted q=1 in their 380-test family.
* Mapping structural contact propensity at the changed CDR3 coordinate onto these pairs does not yield a supported extra predictor after framework/chemistry adjustment (minimum q≈0.303).
* One CDR3 cysteine associates with +6.16 pp prevalence of any CDR1 cysteine after study/species/V/J and all three loop-length controls, but q=0.178. This does not negate directly observed disulfides; it limits a universal conditional sequence rule.

A [2026 preprint by Ali et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13119344/) motivates testing disulfide and sequence-encoded conformational constraints; it is not peer reviewed and is not independent validation of our associations.

## 6. Most informative next experiment

Use identical framework/CDR1/CDR2 backgrounds, then vary CDR3 at contact-bearing N2/N3 positions and at selected proline/cysteine sites, with central/non-contact substitutions as controls. Hold antigen, metal/ligand state and disulfide arrangement fixed. Measure **backbone conformation and contact persistence**, alongside stability and function, rather than expecting every structural response to appear as a CDR1/2 sequence replacement. Prediction ensembles can prioritize cases but do not replace experimental validation.

## Limits and reproducibility

The panel is not an exhaustive all-pairs analysis of the entire database. Protein-level V/J assignments retain ties and are ancestry proxies, not donor-genotype or clone calls. Framework matching reduces but cannot eliminate lineage effects. Cross-source overlap, engineered libraries, antigen selection and incomplete metadata remain possible confounders. Structural sampling is highly selected. Numbered-site maps exclude insertion-letter positions, whereas full-loop lengths/edit distances include all residues. No result here certifies foldability or a mandatory design rule.

All aggregate contrasts, programme-level estimates, failed hypotheses, exact-length maps, structural examples, model predictions and verification records are retained. See [README](README.md) for reproduction and [the manifest](results/manifest.json) for file hashes. No designer changes were made.
