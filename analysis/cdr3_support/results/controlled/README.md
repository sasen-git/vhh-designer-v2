# CDR3 ends, contact partners, and length

Analysis completed 23 November 2026. **674 unique experimental domains; 24,883 nonlocal residue-pair contacts; 107 eligible outside positions.** All available VHH contexts were included, without a hallmark-family restriction.

**The strongest result is a conserved set of contacts at the loop base plus increased contact with a CDR2-facing surface as CDR3 gets longer. Positions 57 and 66 are the most robust length-associated sites. The first and last three CDR3 residues improve prediction of framework-contacting placement, but no exact residue combination is yet established independently of ancestry and study.**

## 1. Why the same positions keep appearing

![Conserved endpoint contacts](conserved-stem-contacts.png)

The first CDR3 residue contacts IMGT 40 in 674/674 domains. The second contacts IMGT 38 in 670/674, and the third contacts IMGT 38 in 665/674. For these three contacts respectively, 99.7%, 94.0%, and 93.1% of the closest atom pairs are backbone–backbone. This provides a direct structural explanation for repeated positions despite substantial variation in amino-acid identity: the common fold keeps these backbones together. Backbone proximity alone does not prove a hydrogen bond.

The last three residues have different roles. The third from last contacts 42 in 60.4% of domains and 55 in 38.6%; the last residue contacts 4 in 92.5%, 2 in 88.4%, and 104 in 87.7%, using observed-site denominators. The second from last has relatively few contacts with the rest of the VHH. Thus the six residues should not be treated as interchangeable end features.

Across the shortest (9–12) and longest (21–26) bins, **9 of the 10 most frequently contacted outside sites are shared**. Contact-frequency ranks across 56 sufficiently observed, ever-contacted positions correlate at Spearman r=0.78. These are descriptive conservation measures, not an independently tested discovery of those anchors.

The first three residues contribute roughly 14.1 → 12.8 outside residue-pair contacts between these bins; the last three contribute 4.6 → 7.8; the interior contributes 5.8 → 27.1. Most of the additional contacts therefore arise along the interior while the N-terminal base retains a similar contact count. Different CDR3 residues can reuse the same outside surface.

## 2. What survives controls at 42, 52, 55—and elsewhere

![Contact growth](length-contact-followup.png)

“Short” is 9–16 residues (314 domains), and “long” is 17–26 (360). These pooled short/long values describe the data. The q-values below come from separate continuous-length models controlling study, species and amino-acid V/J ancestry proxies. **Ancestry proxies are not validated germline calls.**

| IMGT position | Any contact: short → long | Partners: short → long | Adjusted q: any contact | Adjusted q: partner count | Adjusted q: fraction |
|---|---|---|---|---|---|
| 42 | 98.1% → 99.2% | 2.38 → 4.20 | 1 | 0.8964 | 1 |
| 52 | 43.5% → 89.4% | 0.78 → 1.88 | 0.03503 | 0.1102 | 1 |
| 55 | 54.1% → 89.4% | 0.98 → 2.26 | 0.8964 | 0.03814 | 1 |
| 57 | 27.1% → 80.3% | 0.36 → 1.90 | 0.000306 | 0.002004 | 0.0259 |
| 66 | 26.8% → 86.9% | 0.45 → 2.01 | 0.0259 | 0.001386 | 0.05522 |

I screened all 107 positions meeting coverage thresholds, including null positions, and corrected the 321 position × outcome tests together. The full adjusted positive results are:

| Position | Outcome | Adjusted change per +4 residues | 95% interval | BH q | BY q |
|---|---|---|---|---|---|
| 52 | any contact | +19.21 percentage points | +8.10 to +30.32 | 0.03503 | 0.2224 |
| 55 | partner count | +0.47 partners | +0.19 to +0.75 | 0.03814 | 0.2422 |
| 57 | any contact | +28.80 percentage points | +17.27 to +40.32 | 0.000306 | 0.001943 |
| 57 | partner count | +0.75 partners | +0.41 to +1.09 | 0.002004 | 0.01273 |
| 57 | partner fraction | +3.29 percentage points | +1.46 to +5.13 | 0.0259 | 0.1645 |
| 66 | any contact | +21.32 percentage points | +9.44 to +33.21 | 0.0259 | 0.1645 |
| 66 | partner count | +0.66 partners | +0.37 to +0.95 | 0.001386 | 0.008801 |

The intervals are pointwise 95% intervals; q-values account for the search across tests. A probability effect is a percentage-point difference per four residues, not a relative percentage increase or a guaranteed extrapolation to any length.

- **57, in CDR2:** contact probability and number of partners survive all seven sensitivity analyses. The fraction of CDR3 contacted also increases in the primary model, but that fraction result loses corrected significance at a 4 Å cutoff and after exact-CDR3 deduplication.
- **66, just after CDR2 in framework 3:** the partner-count increase survives all seven sensitivity analyses. Its contact-probability result is less robust, becoming borderline with known publications only or a 4 Å cutoff.
- **52, in framework 2:** contact probability increases in the primary model. The result weakens after controlling the amino acid at 52, restricting to known publications, or restricting to closer ancestry matches. Residue composition contributes to this association.
- **55, in framework 2:** the partner-count increase passes the primary analysis and remains after adjusting for extra disulfides, but is weaker under several stricter checks.
- **42, in framework 2:** contact is nearly saturated already. Its raw partner count increases substantially, but this does not survive the study/ancestry-adjusted search. The current data do not establish an independent length effect at 42.

The more conservative Benjamini–Yekutieli correction, which allows arbitrary dependence among the tested outcomes, retains the increases in **57 contact probability, 57 partner count, and 66 partner count**. Positions 4 and 39 show significant decreases in the fraction of CDR3 contacted, consistent with a stable number of base contacts being diluted as the loop grows.

Sensitivity analyses repeat the full search at 4.0 and 5.0 Å, retain only one structure per exact CDR3, additionally control outside-site amino-acid identity, additionally control extra disulfides, retain known publications only, and retain closer ancestry matches. These reuse the same cohort and are robustness checks rather than independent replication.

## 2a. Additional disulfide sensitivity audit — 24 November 2026

The 57/66 length-associated surface persists in 560 domains with no observed extra disulfide, and in the nested 549-domain restriction also excluding CDR3 cysteine. The canonical bond is not excluded. Position 52 is also supported in this subset. The audit retains all 107 positions and three outcomes, with correction across both restrictions (642 tests): 57 contact probability q=0.00192, 57 partner count q=0.0125, 66 probability q=0.00192 and 66 partner count q=0.00310. Position 42 partner count does not pass (q=0.194). A further 471-domain restriction requiring confirmed canonical-bond geometry also retains these probability/count effects, with 57 partner count borderline after joint correction across all three restrictions.

These are sensitivity analyses on the same cohort, not independent replication. No C55 profile contrast survives the separate study/ancestry-adjusted search; the intervals remain too wide to establish no effect on placement. [Full audit, figures and preserved source files](disulfide_followup/README.md).

## 3. Amino-acid frequencies where contacts are more common

**Updated 24 November 2026:** the [three-residue-bin analysis](../site_identity/README.md) replaces the coarse visual with bins 9–11, 12–14, 15–17, 18–20, 21–23 and 24–26, plus a broader repertoire check and held-out identity models. Position 52 is non-monotonic: F peaks at intermediate lengths while G becomes more common in the longest loops. The original two-group summary below remains a coarse descriptive reference.

![Amino-acid frequencies in three-residue bins](../site_identity/site-amino-acids-3aa.png)


The table shows **P(amino acid at this outside position | group)**, not the probability that a sequence will fold. For example, F occupies position 52 in 48.9% of long-loop domains versus 26.2% of short-loop domains. Contact/no-contact columns ask a different question: what occupies that site among domains in which it actually touches CDR3?

| Position | AA | Class | Short loop | Long loop | No contact | Contact |
|---|---|---|---|---|---|---|
| 42 | F | aromatic | 39.5% | 88.1% | 11.1% | 66.2% |
| 42 | Y | aromatic | 50.6% | 7.5% | 0.0% | 28.0% |
| 42 | V | aliphatic | 6.7% | 3.6% | 66.7% | 4.2% |
| 52 | F | aromatic | 26.2% | 48.9% | 16.3% | 48.7% |
| 52 | G | glycine | 7.7% | 32.5% | 12.6% | 24.9% |
| 52 | L | aliphatic | 41.2% | 5.3% | 50.2% | 8.7% |
| 55 | A | aliphatic | 26.1% | 35.6% | 23.1% | 34.1% |
| 55 | C | cysteine | 4.1% | 18.6% | 0.0% | 16.3% |
| 55 | R | positive | 9.9% | 2.8% | 3.8% | 6.9% |
| 57 | S | polar | 30.6% | 42.2% | 32.7% | 40.1% |
| 57 | T | polar | 28.7% | 10.8% | 29.3% | 11.0% |
| 57 | R | positive | 5.4% | 10.6% | 4.7% | 11.0% |
| 57 | N | polar | 14.3% | 11.9% | 13.0% | 13.1% |
| 66 | Y | aromatic | 22.6% | 45.3% | 18.1% | 46.3% |
| 66 | N | polar | 29.9% | 10.0% | 33.2% | 9.6% |

These frequencies are descriptive, before adjustment. The complete table contains every observed amino acid, biochemical class and charge class at every measured outside position, including denominators and P(contact | amino acid). Position 42 has only nine no-contact observations, so its no-contact composition is especially unstable.

Aromatic F/Y, small A/G, polar S/T/N and cysteine all appear; there is no single charge-based explanation. K/R and D/E are grouped separately; histidine is separate because its protonation varies. Glycine, proline and cysteine each have their own category. Unknown identities are explicitly marked rather than assigned a biochemical class.

## 4. Which CDR3 residues are the partners?

The detailed records preserve both the outside IMGT position and the partner's CDR3 IMGT position, amino acid, offsets from each end, structure, citation, closest atoms, distance and charge classes.

| Outside residue | Observed CDR3 partner | Domains | What the contact records show |
|---|---|---:|---|
| F42 | A and Y | 362 and 303 | Common partners, often involving the beginning and third-from-last region; counts include contacts elsewhere too. |
| F52 | Y | 125 | A common partner across CDR3 placements. Full offset distributions are retained. |
| G52 | L | 38 | All closest pairs involve backbone atoms on glycine; 22 are backbone–backbone. This is not a glycine hydrophobic-side-chain interaction. |
| C55 | C | 77 | 78 residue pairs; 72 meet the recorded disulfide criterion. |
| S57 | C | 32 | Every partner cysteine also contacts C55; 29 form the C55 disulfide. |
| Y66 | C | 38 | 31 partner cysteines also contact C55; 30 form the C55 disulfide. |
| Y66 | L | 50 | Another recurring interior partner, showing that the region supports more than cysteine-containing loops. |
| D66 | R | 15 | 13 domains have opposite charged side-chain atoms within 4 Å: putative ionic contacts. |

**The S57–C pairing is largely part of the C55–CDR3 disulfide neighborhood.** Treating it as an independent amino-acid preference would overstate the finding. The 57 length/contact association nonetheless persists after controlling the observed extra-disulfide count.

I also compared pair counts with a within-domain reference that preserves the number of contacts and the available CDR3 amino-acid composition, separately for the first three residues, interior and last three. Examples: interior C55–C is enriched 5.25-fold, G52–L 4.00-fold, and S57–C 3.94-fold relative to that mixing reference. **These are descriptive composition-adjusted lifts, not binding energies, significance tests or proof of novelty.** Position within an interior loop is not exchangeable in a physical sense; geometry and disulfides explain part of these enrichments.

## 5. Which end combinations predict placement?

![Controlled prediction and motif tests](stem-prediction-controls.png)

Primary outcome: at least half of the midpoint ±2 residues touch framework versus none doing so. Mixed cases are excluded, leaving 325 contacting and 174 detached examples. This describes **midpoint framework contact**, an operational proxy for placement; it is not the same as a universal kink-angle or globally folded-back/extended classification.

N1/N2/N3 denote the first three CDR3 residues; C3/C2/C1 denote the third-last, second-last, and last residues respectively.

| Features | Held-out AUC | Brier error (lower is better) |
|---|---|---|
| Length + species | 0.767 | 0.1860 |
| Length + species + V/J proxies | 0.805 | 0.1640 |
| + first three residues | 0.812 | 0.1514 |
| + last three residues | 0.820 | 0.1556 |
| + both ends | 0.831 | 0.1443 |
| + end–end pair features | 0.840 | 0.1400 |
| + whole end-triplet categories | 0.815 | 0.1591 |
| Baseline + all outside positions | 0.828 | 0.1500 |
| Baseline + outside positions + both ends | 0.845 | 0.1415 |

The baseline includes a quadratic length term, species, V/J proxy categories and reference mismatch counts. Models use fixed regularization, and preprocessing is fitted within each training fold. Test folds hold out linked publication-or-PDB and exact-CDR3 groups. Publication metadata limitations are addressed below.

Adding both ends improves Brier error by **0.0197**, with a group-bootstrap 95% interval of **0.0113–0.0282**. Across ten different grouped fold assignments, the gain remains 0.0184–0.0205. Joining CDR3s that differ by at most one substitution preserves the improvement. Restricting to 421 examples with identifiable publications improves AUC from 0.808 to 0.837. The bootstrap conditions on the fitted held-out predictions; it does not include all model-training uncertainty.

Removing the first residue or the last residue causes the largest errors in the additive end model. Individual residue contributions are correlated and should not be interpreted as mutational effects. An amino acid can carry information through sequence context even when it rarely contacts the outside surface.

**No exact combination is confirmed by the controlled association search.** Here are illustrative raw patterns and their adjusted estimates:

| Example motif | Examples with motif | Contacting with motif | Contacting without motif | Adjusted difference (95% interval) | BH q |
|---|---|---|---|---|---|
| N1=A | 347 | 81.3% | 28.3% | +11.2 pp (-21.2 to +43.6) | 0.9834 |
| N1=A & N3=T | 22 | 95.5% | 63.7% | +28.2 pp (-10.8 to +67.2) | 0.9834 |
| N1=N & C1=Y | 54 | 9.3% | 71.9% | -29.8 pp (-61.0 to +1.3) | 0.9834 |

These percentages apply only to the contacting/detached subset. None of the 184 eligible end-motif tests passes FDR correction. Only 30 publication/PDB groups contain both classes. Requiring matches on study, species, V/J proxies and length bin leaves at most 3 informative groups for any tested motif. Full six-residue end motifs are sparse: even the most frequent joint pair of triplets has only 16 examples. That limits what can be identified independently of inheritance and study.

I additionally screened **1,768 end–outside amino-acid combinations**, masking the outside position when assigning ancestry. None survives correction. Adding all 690 outside-position × end-position categorical interaction features to the model gives AUC 0.826 and Brier error 0.1565, compared with 0.845/0.1415 without those interactions. This broad interaction expansion provides no demonstrated improvement with the present sample size and fixed regularization.

A second contact definition excludes both three-residue ends and tests whether at least two interior CDR3 residues contact FR2 versus none. In 639 clear examples, end features improve AUC from 0.926 to 0.948. They improve prediction of continuous loop reach only slightly: mean absolute error changes from 2.01 to 2.00 Å. The strongest end-sequence signal therefore concerns **which surface the loop contacts**, with much smaller demonstrated information about how far it projects.

## 6. Why “darker with length” needs normalization

![Normalized heatmap](normalized-contact-map.png)

The original map asks whether **any** residue in a relative CDR3 bin contacts a site. A 24-residue loop contributes more possible partners per bin than a 12-residue loop. That alone can darken a cell. The revised map also shows the fraction of eligible residues contacting the site, calculated within each domain before averaging.

The conserved base remains visible after normalization. Some apparent growth diminishes, while interior contacts toward CDR2/FR3 remain. The longest loops do not simply darken every site: normalized contact at 42 and 52 declines from the 17–20 to 21–26 bin, and several other curves plateau. Fixed N-terminal and C-terminal offset maps are also exported so users can inspect the base without stretching it onto relative coordinates.

## 7. What the controls establish—and what remains unresolved

This cohort comes from the local SAbDab2 22 November 2026 snapshot. The existing extraction retains experimental X-ray/cryo-EM structures at resolution ≤3 Å, validates sequence/numbering correspondence, requires complete CDR Cα traces, and retains the best-resolution complete instance per exact domain sequence. It is a selected set of experimentally solved domains, not a representative sample of the full sequence database or a comparison of folding successes and failures. A static antigen-bound structure may also reflect binding-induced conformation.

Of 674 domains, **563 have PMID/DOI publication identifiers covering 361 publications; 111 lack publication identifiers and use 103 PDB groups instead**. One DOI/PMID alias was reconciled before analysis. Unknown-publication entries could share an unrecorded study, so known-publication-only sensitivity is essential. Full-cohort fixed effects use 464 publication-or-PDB groups; singleton groups cannot identify within-study effects. Exact-CDR3 deduplication and near-CDR3 holdouts reduce dependence but do not replace donor or clonotype annotations.

Germline adjustment uses existing **alpaca amino-acid references**, with V assignments from framework 1–3 and J assignments from framework 4. CDR3 is excluded. A tested outside position is also excluded from its ancestry assignment. Tied references are retained as groups, with species and mismatch counts included as covariates. The median V-reference distance is eight substitutions. These proxies cannot fully distinguish true germline alleles, engineered scaffolds and somatic mutation, especially across species; FR4 alone cannot remove all inherited J-segment contributions to the CDR3 end. Therefore **“germline-independent” would be too strong a label**.

Contact tests use closest non-hydrogen atoms ≤4.5 Å, excluding residue pairs separated by fewer than four sequence positions. They separately test any contact, partner count and the fraction of eligible CDR3 residues contacted. A linear fixed-effect model removes publication intercepts and adjusts ancestry/species; motif tests additionally adjust a length spline. Publication-clustered uncertainty and small-sample correction are used. Motif inference requires enough exposed and unexposed examples, and supported effects require at least eight varying publication/PDB groups. Exact matched tests expose the severe loss of overlap rather than filling it with model-based assumptions.

**Priority for further work:** validate the 57/66 contact surface in an independently sourced structural cohort with stronger germline/study labels; compare within the same scaffold and length; then test selected residue changes experimentally. The current analysis supports a distributed predictive end-sequence signal and a shared structural contact surface. It does not establish a contact quota required to fold, a novel universal residue-pair recipe, or a causal benefit from adding a contact.

## Literature context

See the [specific novelty assessment](NOVELTY_AUDIT.md) for closer prior work, numbering checks, and the distinction between established mechanisms and potentially new controlled results.

The general relationship among FR2 residues, CDR3 conformation and compactness is already studied, including F42–CDR3 interactions in the [Therapeutic Nanobody Profiler paper](https://www.nature.com/articles/s42003-026-09594-y). The [2026 NbFrame/NbForge preprint](https://doi.org/10.64898/2026.02.13.705647) also examines sequence-encoded placement and noncanonical disulfides. These provide related biological support, not independent validation of the exact 57/66 adjusted coefficients here. Different conformation labels and data splits prevent direct comparison of published classifier scores with this benchmark. No novelty claim is assigned to the observed pairs.

## Files and verification

All five figures are provided as PNG, SVG and PDF. **74 checks passed**, including an independent full-dummy regression and cluster-sandwich comparison, an exact-test comparison with Fisher's test, contact reaggregation, ancestry masking, FDR, frequency denominators, and holdout separation. Input hashes and package versions are saved in [verification.json](verification.json).

- [Complete structural cohort with sequences, PDBs, citations and ancestry proxies](structural_cohort.csv)
- [All outside-position effects, confidence intervals and q-values](position_trends.csv)
- [Coverage and eligibility, including positions not tested](position_eligibility.csv)
- [Every amino-acid, biochemical and charge frequency with denominators](site_composition.csv)
- [Every partner-contact record, compressed CSV with provenance](partner_contact_records.csv.gz)
- [Numbered partner positions](partner_numbered_positions.csv), [offsets from both CDR3 ends](partner_offsets.csv), [biochemistry](partner_biochemistry.csv), and [charge](partner_charge.csv)
- [Composition-adjusted partner lifts](partner_composition_lift.csv) and [shared disulfide neighborhoods](partner_neighbourhoods.json)
- [First/last-three contact positions](stem_contact_positions.csv) and [exact amino-acid partners](stem_partner_amino_acids.csv)
- [All end-motif tests](stem_motifs.csv), [all end–outside motif tests](outside_end_motifs.csv), and [full end-triplet frequencies](end_triplet_combinations.csv)
- [All position sensitivity results](position_sensitivity.csv), [held-out model results](stem_prediction.json), [known-publication-only prediction](known_publication_prediction.csv), and [repeated splits](repeated_stem_prediction.csv)
- [Normalized relative maps](normalized_contact_maps.csv), [fixed end-offset maps](fixed_end_contact_maps.csv), and [contact growth by loop zone](contact_growth_by_zone.csv)

The designer was not changed by this follow-up. Reproduction is available through `analysis/cdr3_support/controlled_run.py` in the project environment; it uses the existing local structure extraction and reference files.
