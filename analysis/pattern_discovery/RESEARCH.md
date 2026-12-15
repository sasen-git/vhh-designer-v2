# Framework pattern discovery: methods and evidence

Literature checked through **21 November 2026**. This is a targeted primary-source review, not a systematic review. Publication status is explicit below. Recommendations are our interpretation of the cited work; published performance on conventional antibodies does not establish performance on these VHHs.

## What is most useful now

The strongest next step is to combine **source-aware sequence statistics, multivariate framework context, and experimental structural contacts**, then test selected interactions with expression/stability measurements. A larger language model alone cannot distinguish inherited framework haplotypes from compensatory mutations. This project now has enough sequences to estimate common patterns precisely, but far fewer independent studies, lineages, and measured phenotypes than its row count suggests.

The local analysis implements the first six levels below. Language-model methods and phylogenetic models are evaluated as follow-up options, not represented as already run. Detailed numerical findings are in `README.md` and machine-readable results alongside it.

| Level | Question | Matrix/model | Why it helps | Main limitation |
|---|---|---|---|---|
| 1 | What varies, and how often? | Study × tetrad × position × amino acid, with counts and entropy | Separates prevalence from confidence in an estimate | Conservation is not measured tolerance |
| 2 | Which framework sites travel together? | 93 × 93 pooled and conditional mutual information | Compares intra-FR and inter-FR patterns | Pairwise association includes ancestry and indirect effects |
| 3 | Does the CDR change the framework preference? | 21 CDR characteristics × 93 framework positions; separate within-tetrad and between-tetrad views | Avoids treating a family-defining residue as an independent within-family discovery | Binning loses detail; observed CDR lengths required rebuilding |
| 4 | Is there information beyond the remaining framework? | Regularized site-prediction models: hallmark → other framework residues → CDR features → selected interactions | Tests incremental predictive value, approximating one side of a pseudolikelihood analysis | Directed binary models are not a joint Potts model or a causal model |
| 5 | Is a three-variable pattern genuinely beyond pairs? | 2 × 2 × 3 tables; maximum-entropy distribution matching all pairwise margins | A common triple need not contain a three-way interaction | Sparse cells and study-specific mixtures limit inference |
| 6 | Is there a plausible physical relationship? | Experimental heavy-atom contacts and framework-to-CDR3 distances | Distinguishes local packing candidates from distant haplotype markers | Contact supports plausibility, not a mutation's benefit |
| 7 | Does the interaction reflect repeated evolution? | Ancestral substitution / lineage models | Counts independent evolutionary changes instead of many descendants | Requires better lineage and nucleotide provenance |
| 8 | Does it improve the desired property? | Matched perturbations with expression, aggregation, stability and binding outcomes | Converts a sequence association into a testable engineering claim | Needs experiments and independent validation |

## Recent approaches worth applying

### VHH-specific geometry and developability

**Therapeutic Nanobody Profiler (TNP), peer reviewed, January 2026.** Its analysis connects IMGT tetrad positions 42/49/50/52 with CDR3 compactness, a more mechanistic axis than length alone. Our next structural matrix should therefore cross tetrad identity with CDR3 compactness, aromatic contacts, exposed hydrophobicity and charge patches. These are complementary descriptors, not interchangeable scores. The published reference includes 36 clinical-stage sequences and experimental measurements on 108 nanobodies **expressed as IgG constructs**, so those measurements cannot be assumed to represent isolated untagged VHHs. [Paper](https://www.nature.com/articles/s42003-026-09594-y), [official profiler](https://tnp.opig.stats.ox.ac.uk/), [public data and code](https://github.com/oxpig/TNP).

**181 untagged VHHs, peer reviewed, online 13 November 2026.** This newly published study selected and produced 521 representatives and characterized 181 untagged domains for titer, purity, aggregation, thermal stability and hydrophobicity. It is a particularly relevant potential external outcome dataset. Selection between production and characterization must be modeled: analyzing only the characterized survivors can hide expression failures. We verified the paper and abstract, but have not imported its sequence-level supplementary dataset or reproduced its models. [Primary record and figures](https://pubmed.ncbi.nlm.nih.gov/43023544/).

**Cluster-aware VHH nonspecific-binding prediction, peer reviewed, September 2026.** The authors analyzed 1,563 VHHs and explicitly compared validation across sequence clusters and more diverse sequences. They found optimism from random splitting and worsening performance with sequence distance. This directly supports whole-study holdouts plus sequence-distance checks in our designer. Their nonspecific-binding classifier is not a folding predictor; its useful validation design transfers more readily than its fitted thresholds. [Full primary article](https://www.tandfonline.com/doi/full/10.1080/19420862.2026.2732787).

**Experimental nanobody framework engineering, 2025.** Structure-guided changes in FR3 or the paratope improved stability and/or affinity in studied examples, while excessive stabilization could reduce affinity. This supports treating framework–CDR compatibility as a multi-outcome problem: a more stable scaffold may alter the binding conformation. It does not establish a universal favorable residue. [Primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12042621/).

### Separate mutational opportunity, ancestry and selection

**CoSiNE, ICML 2026.** A context-conditioned neural continuous-time evolutionary model separates somatic-hypermutation opportunity from selection. Its mutation-response Jacobian can nominate context-dependent site pairs. This is more relevant to antibody evolution than generic sequence likelihood, but its training transitions and substitution model are not a ready-made VHH folding assay. Applying it responsibly requires checking domain transfer and handling variable-loop insertions separately; rebuilding our own evolutionary training data would require nucleotide sequences and credible lineage trees. [Paper](https://arxiv.org/abs/2602.18982), [official implementation](https://github.com/songlab-cal/cosine).

**EPAM / nucleotide-context models, peer reviewed, December 2025.** This work shows that nucleotide-context models can outperform protein language models at predicting affinity-maturation mutations. The practical lesson is that an abundant amino-acid substitution can reflect the accessibility of its codon mutation, rather than an advantage in folding. Our current exported amino-acid records cannot fully separate these explanations. [Primary article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12685221/).

**Ancestral-reconstruction coevolution, peer reviewed, February 2025.** Mapping concurrent and separate substitutions onto a tree can distinguish repeated evolutionary associations from a combination inherited by an expanding clade. This addresses a weakness of raw covariation directly. For VHHs, use credible within-lineage or appropriate germline-group histories; do not build one naive tree over unrelated rearrangements and variable CDR3s. Framework-only trees can be a sensitivity analysis, not a substitute for clonal provenance. [Primary article](https://www.nature.com/articles/s42003-025-07676-x).

**iGC, preprint, 3 November 2026.** This combines a learned somatic-hypermutation prior with reinforcement learning toward an antigen-specific reward and a penalty for exploiting that reward. It is a promising optimization method once an appropriate validated objective exists. It is not the first tool for discovering framework rules in unlabeled cross-sectional sequence data. Optimizing our present frequency score with RL would risk amplifying exactly the biases we are trying to identify. [Preprint](https://arxiv.org/abs/2611.05270).

### Extract information from protein models without overinterpreting it

**Categorical Jacobian, peer reviewed, 2024.** Perturb each residue and measure changes in model outputs elsewhere. This creates a residue-state interaction tensor rather than relying on a single whole-sequence score. For this project, compare a small panel of representative framework/CDR combinations and matched substitutions, then ask whether the responses agree across model seeds and experimental contacts. A Jacobian measures model sensitivity, not thermodynamic coupling. [Primary article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11551344/).

**Selected attention heads as a cheaper contact readout, preprint, June 2026.** The authors report a single-forward-pass alternative to the roughly 19L passes of a categorical Jacobian, with explicit attention to pretraining leakage. It is attractive for initial screening on this computer. Head selection must be separated from contact evaluation, and protein-contact performance should first be checked on VHHs. Attention alone is insufficient evidence of a beneficial mutation interaction. [Preprint](https://arxiv.org/abs/2606.21876).

**AbTune, peer reviewed, July 2026.** Layer-selective adaptation offers a more economical alternative to retraining an entire protein model. Consider it after an interpretable baseline and a clean outcome dataset exist. Every adaptation and feature-selection step must remain inside the training fold. Improved antibody task performance does not by itself validate framework interactions in VHHs. [Primary article](https://academic.oup.com/bib/article/27/4/bbag374/8732927?searchresult=1), [author code](https://github.com/haddocking/AbTune).

**Preferential CDR masking, peer reviewed, August 2026.** Region-aware learning can help binding-affinity prediction for paired antibody chains. It motivates separating framework and loop representations rather than averaging all residues into one embedding. VHHs lack the paired light-chain context, and optimizing CDR representation does not guarantee improved framework mutation assessment. [Primary article](https://www.nature.com/articles/s44488-026-00010-2).

**Neural mutual-information audit, preprint, 6 November 2026.** The authors show that apparent higher-order conclusions can change with estimator, execution and evaluation pairing, and that stable estimates can still fail known-signal recovery. Before using neural MI here, require synthetic positive controls, shuffled controls, seed stability and a non-neural baseline. This is a methodological warning, not proof that language models lack higher-order information. [Preprint](https://arxiv.org/abs/2611.09046).

### Use lower-order explanations before adding complexity

Sparse pairwise Potts/pseudolikelihood methods remain valuable baselines because they ask whether a pair carries information after other sites are considered. They also need sequence weighting, regularization and held-out evaluation; direct-coupling scores are not automatically causal. Our first implementation uses tractable binary conditional models, with no claim that a complete Potts model has been fitted. [Foundational pseudolikelihood method](https://arxiv.org/abs/1211.1281).

For measured phenotypes, distinguish direct interactions from nonlinear response scales. A nonlinear transformation of an additive latent property can produce apparent higher-order effects. Fit and test a global-nonlinearity baseline before interpreting every interaction coefficient mechanistically. [Primary sequence–function study](https://www.nature.com/articles/s41467-024-51895-5).

## How to gain statistical power

1. **Add independent diversity, not just more reads.** Preserve study, donor, species, library construction, selection round, nucleotide sequence, germline calls and lineage identifiers. New donors and independent framework backgrounds can add more inferential value than millions of expanded relatives.
2. **Preserve insertion-aware loops and missingness.** The recovered files' historical CDR strings omit many insertion positions. Their length, charge, aromaticity and cysteine classes must be regenerated before using old rules as evidence.
3. **Keep both failures and successes.** Record expression failures, insoluble fractions, aggregation and assay censoring. Training on purified survivors estimates a different quantity from the chance that a newly designed sequence will express and fold.
4. **Use partial pooling when outcome data arrive.** Model study/assay and scaffold effects separately, allowing related contexts to share information without forcing identical effects. Compare with simple regularized baselines using leave-study and leave-scaffold evaluation.
5. **Choose informative perturbations.** For one pair, compare baseline, each single substitution, and the double substitution across several framework and CDR contexts. This distinguishes an additive benefit from an interaction and exposes context reversals.
6. **Estimate power from biological variation.** A feasible pilot is six framework backgrounds × two CDR contexts × four factorial variants = 48 constructs, with independent biological replication. This is a diversity-oriented pilot, not a claim of 80% power. Use its variance and a prespecified minimum useful effect to size the confirmatory experiment; technical wells are not independent constructs.
7. **Use fresh confirmation after adaptive exploration.** Once a held-out study has guided a new hypothesis, it is no longer untouched evidence for that hypothesis. Fourth-order follow-ups here are labeled exploratory. Preserve a future external dataset or prospectively collected panel for confirmation.

## Recommendation for the designer

Keep three quantities visibly separate: **observed sequence preference**, **predicted structural compatibility**, and **measured developability**. Show support and study consistency for the first, structural uncertainty and model disagreement for the second, and assay-specific calibrated predictions for the third. None currently warrants a universal “probability of folding.”

Use the new matrices to nominate small, testable mutation sets. Require consistent study effects, adequate contrasting states, multivariate support where available, and a plausible structural or physicochemical explanation. Unstable or unsupported contexts should trigger abstention rather than a more confident numerical score. The expanded structure benchmark supports selecting a useful local structural model, but cannot convert natural-sequence prevalence into folding probability.
