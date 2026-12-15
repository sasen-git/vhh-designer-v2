# Novelty assessment — 23 November 2026

**Most broad structural findings have direct precedent. The strongest potentially new contribution is the controlled, position-specific quantification and robustness ranking, not discovery of a new folding mechanism. No finding is currently designated a confirmed novel biological rule.**

This is a targeted literature assessment, not an exhaustive proof that no earlier paper, supplement, thesis or patent contains a result. Statistical support in our dataset and novelty relative to literature are separate questions.

| Finding | Closest precedent | Assessment |
|---|---|---|
| Longer CDR3s contact FR2/CDR2 more and often bend toward the domain | Zhang et al. 2025 directly analyzes length-dependent intramolecular contacts, including residue contact maps and comparisons within conformation classes | Established direction; our analysis refines it |
| F/Y at IMGT 42 and F/G/L at IMGT 52 associate with CDR3 properties | Zhang et al. 2025 and the 2026 NbFrame preprint report related residue preferences | Already in literature; raw frequency differences are not novel rules |
| The extra C55–CDR3 disulfide and a surrounding support region | Fernández-Quintero et al. 2024 explicitly discusses Cys55 and CDR3 stabilization | Established mechanism |
| Alanine versus asparagine at the first IMGT CDR3 residue predicts contacting placement | NbFrame reports A/N enrichment at AHo 107, which maps to IMGT 105 in all 674 local domains | Direct prior association, obscured by numbering/CDR-boundary differences |
| IMGT 57 contact probability/partner count and IMGT 66 partner count are the most robust positive length effects after our controls | Related sites/regions and contacts are known; no exact match to this adjusted, multiple-testing-corrected ranking was identified in the reviewed sources | Potentially new quantitative extension; novelty unconfirmed |
| Every observed S57–CDR3-C contact shares the C55 cysteine neighborhood (32/32; 29 disulfides) | Known C55 crosslink architecture | Potentially new cohort-level quantification, not a new chemical interaction or mechanism |
| End-sequence features add held-out predictive value beyond length and ancestry proxies | Prior sequence-based placement classifiers and stem geometry analyses | Potentially new evaluation result; not proof of a novel residue combination |
| Stable endpoint contacts plus growth of interior contacts, with relative-bin opportunity normalization | Anchoring and CDR3 packing are well established | Useful quantitative decomposition and visualization correction; no new mathematical method claimed |

## Primary sources checked

1. [Zhang et al., Comparative analysis of CDR3 length-dependent patterns in VHHs (2025)](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1647230/full). Sections 3.3–3.4 and Figures 3–5 are close precedent. They examine 633 nonredundant antigen–VHH complexes; the general increase in CDR2/FR2 contacts is therefore not new. They also discuss germline contributions to sequence associations. I did not identify the same publication-fixed-effect, candidate-masked ancestry analysis and robustness ranking used here.

2. [Fernández-Quintero et al., On the humanization of VHHs (2024)](https://onlinelibrary.wiley.com/doi/full/10.1002/pro.5176). Describes hallmark/CDR support, Cys55 crosslinks and the relevance of numbering-dependent loop boundaries. This is strong precedent for the underlying support architecture.

3. [Disulphide and sequence-encoded conformational priors guide nanobody structure prediction (2026 preprint)](https://doi.org/10.64898/2026.02.13.705647). NbFrame uses stem geometry and sequence associations. Its hallmark table already contains A/N at AHo 107. The local numbering check identifies this as our first IMGT CDR3 residue, so that raw signal is not newly discovered here. Its labels and evaluation split differ from ours; classifier scores should not be directly ranked against one another.

4. [Desmyter et al., Antigen Specificity and High Affinity Binding Provided by One Single Loop of a Camel Single-domain Antibody (2001)](https://doi.org/10.1074/jbc.M102107200). Table II documents CDR3 contacts with other VHH residues, including Tyr58 in the paper's numbering. In the local 1F2X/1G6V sequences, Tyr58 maps to IMGT 66. Thus even contact at position 66 itself has old structural precedent; a controlled length dependence is a narrower claim.

## Numbering and dataset overlap matter

The checked local crosswalk maps IMGT 42→AHo 44, 52→54, 57→59, 66→69, and 105→107. Kabat mappings can vary with loop gaps: IMGT 57 maps to Kabat 52 in 659/674 domains, but not all. Comparisons therefore need sequence-aware mappings rather than a universal offset. The complete checked counts are in [novelty_numbering_crosswalk.csv](novelty_numbering_crosswalk.csv).

Several prior studies and our analysis use SAbDab/PDB structures. Exact overlap with their structural cohorts has not yet been removed. Our results should be described as a reanalysis/extension of public structural evidence until a genuinely disjoint validation set is demonstrated.

## The strongest defensible candidate claim

“Among known VHH contact surfaces, IMGT 57 and 66 retain particularly strong length-dependent contact associations after publication and amino-acid ancestry-proxy adjustment, with robustness to distance thresholds, CDR3 deduplication and additional residue/disulfide controls.”

This needs novelty verification against supplementary analyses and independent structural validation. True germline assignments remain unavailable for the structural cohort. None of our 184 end-motif tests or 1,768 end–outside combination tests produced a corrected, independently supported amino-acid recipe. The present result supports targeted follow-up rather than a new universal design rule.
