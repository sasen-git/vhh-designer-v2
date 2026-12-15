# Germline associations with VHH CDR3: evidence and starting points

Research date: 27 November 2026. Scope: all VHHs, with species and germline uncertainty retained. This is a targeted primary-literature review and an audit of existing project results, not a new repertoire-wide model benchmark or a systematic review claiming exhaustive coverage.

**Main finding.** Germline background changes the probability distribution of CDR3 length, chemistry and conformation. The strongest practical starting points are coarse loop conformation and alternative cysteine arrangements. Neither the literature reviewed nor our existing held-out results establishes a near-deterministic mapping from V germline to exact CDR3 length. Treat a germline as a probabilistic starting point, not a list of allowed loops.

## 1. Which of our 17 reference germlines have direct supporting evidence?

| Reference/group | Tetrad in our reference alignment, IMGT 42/49/50/52 | Literature-supported direction | Interpretation |
|---|---|---|---|
| IGHV3S53*01 | YQRL | Shorter CDR3 distribution; extended conformation enriched | Best-supported short/extended reference group |
| IGHV3-3*01 | FERF | Longer than S53 in a llama comparison; kinked conformation enriched | Strong structural prior, not an exact-length rule |
| IGHV3S61*01, S65*01, S66*01 | FERG; C55 in these references | Longer and extra-cysteine-associated groups; S65 particularly associated with long loops | Useful group-level hypothesis; individual-gene precision is less secure |
| Remaining 12 references | Several tetrads, including the same ones above | Insufficient individually resolved evidence in the reviewed studies for quantitative predictive rules | Do not copy one gene's percentages to another merely because their tetrads match |

The 2023 structural analysis included 385 unique VHHs: 75% of S53-assigned structures were extended (106 total S53 structures), whereas 82% of IGHV3-3-assigned structures were kinked (175 total). These are sampled structural frequencies, not prospective accuracy estimates. Its repertoire comparison found similar D/J gene usage between these V groups, with differences in retained junctional sequence; it interpreted selection as a plausible explanation. That does not establish a causal recombination mechanism. [Bahrami Dizicheh et al., 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10439903/)

A 2025 comparison supports shorter S53 and longer S65-associated repertoires, with weaker length-related patterns in Bactrian camels than in alpacas/llamas. Reported species means were 15.73, 15.74 and 19.34 amino acids for alpaca, llama and Bactrian, respectively. The study also associated length with lower CDR3 charge and increased sequence hydropathy, while exposed surface hydrophobicity decreased. These are different measurements, not contradictory claims. Population correlations are not demonstrated individual-sequence accuracy. [Zhang et al., 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12394203/)

The tetrads in the table come from our aligned reference sequences. Somatic mutations can change a mature sequence's tetrad. The 17-reference panel is not a complete catalogue of camelid V genes, and the same tetrad does not establish a shared exact germline.

Our S61/S62 reference fragments differ at one nucleotide/codon. An observed mature sequence can match either because of mutation, incomplete reference coverage or genuine inherited variation. Use an unresolved candidate group where the data cannot distinguish these possibilities. A sharply different fitted length distribution between such labels would first require an assignment audit.

## 2. What is most predictable, and what is merely associated?

| Target | Most useful starting inputs | Evidence strength | Main limitation |
|---|---|---|---|
| Coarse kinked/extended conformation | Actual framework residues, germline background and CDR3 stem | Strong published association; promising sequence classifier | Structural ascertainment, label definition, related sequences and boundary differences |
| Extra CDR3 cysteine / likely alternative disulfide arrangement | C55, extra CDR1 cysteine, germline group, species | Strong biochemical rationale and descriptive associations | Cysteine presence does not prove a bond; conditional probabilities must be measured in the correct direction |
| Exact CDR3 length | Framework plus CDR1/2, with germline/species context | Useful but moderate prediction in our existing benchmark | Broad overlapping distributions; substantial residual error |
| CDR3 terminal motifs and chemistry | J assignment/retention, V background, actual scaffold, length | Mechanistic and repertoire leads | Outcome-derived junction measurements can make prediction circular |
| Folding, expression, affinity or stability | Sequence, geometry and assay conditions | Requires separate functional labels | Natural occurrence and structural class are not measured folding probabilities |

**A particularly relevant new method: NbFrame.** The 2026 preprint reports sequence-based kinked/extended classification at 86% accuracy and ROC-AUC 0.939 on 100 held-out structures. Its separate structure-based classifier reaches 94%; those numbers must not be interchanged. The sequence model uses 20 residue-state features at 10 positions. This is an attractive low-cost baseline, but it is not a length predictor or a folding-success assay. [Ali et al., 2026 preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC13119344/)

**New audit performed here.** Across all 12 unique real sequences in our portable example files, numbering with AntPack under both schemes maps AHo107 to IMGT105: the first residue of IMGT CDR3. NbFrame includes AHo107A and AHo107N among its features. Its definition of framework therefore differs from our outside-CDR3 definition. This does not invalidate its conformation prediction. It means our strict scaffold-only comparison must retrain without these two features: 18 residue-state features at nine sites. Removing them only at inference would not be a valid ablation.

| AHo feature positions | Corresponding IMGT positions in the audited examples |
|---|---|
| 12, 15, 17 | 12, 15, 17 |
| 44, 51, 54, 56 | 42, 49, 52, 54 |
| 85, 103 | 83, 101 |
| **107** | **105: first CDR3 residue** |

This audit validates a coordinate crosswalk, not NbFrame's performance on our data. We have not run or retrained that model in this review. Its [public repository](https://github.com/Mateusz-Jaskolowski/NbFrame) supplies a concrete implementation to benchmark.

## 3. Cysteines: an especially useful hypothesis, with two statistical traps

A 22-alpaca study grouped sequences partly by F42/Y42 and **total cysteine count**. Its four-cysteine F group had longer loops and approximately 99% carried a CDR3 cysteine. Because the grouping already includes cysteines inside CDR3, this percentage is not an independent prediction from the scaffold. It nevertheless motivates testing outside-loop cysteines explicitly. [Wang et al., 2024](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2024.1447212/full)

Our selected residue-switch cohort shows an informative alternative-partner pattern: among FERG sequences that already contain CDR3 cysteine, C55 frequency is 97.3% without CDR1 cysteine and 11.0% with CDR1 cysteine. FARG shows the same direction (98.5% versus 12.5%). This is **P(C55 | CDR3 cysteine, CDR1 state, selected cohort)**. It is not **P(CDR3 cysteine | C55)**. The latter is the useful forward prediction when CDR3 is hidden, and it remains to be estimated prospectively.

The inference worth testing is competition between alternative cysteine partners: CDR1–CDR3 versus FR2 C55–CDR3. Sequence alone supports a *candidate arrangement*. Actual bond assignment requires geometry or experimental evidence. Our existing structural analysis directly observed many C55–CDR3 disulfides, providing a separate basis for this hypothesis.

A second warning comes from our controls: the raw two-disulfide structures have longer CDR3s, but the C55 length effect becomes uncertain after matching ancestry/study context. A feature can strongly describe a family while contributing little additional length information within that family. The adjusted residue-switch screen also did not establish a broad collection of FDR-significant new predictors.

## 4. What our existing analyses already establish

The main length benchmark uses 353,200 exact-CDR3 representatives, 15 studies grouped into 13 programmes, and five programme-held-out folds. Scores weight programmes equally. It covers all included VHH sources, including synthetic sequences; it is not a pure natural-repertoire germline study.

| Inputs available to the existing length predictor | Mean absolute error, amino acids |
|---|---:|
| No sequence; median baseline | 3.85 |
| V/J amino-acid nearest-reference proxies | 3.29 |
| Four-residue tetrad | 3.22 |
| Tetrad plus vernier | 3.21 |
| All framework positions | 3.07 |
| Framework plus CDR1/2 sequence/properties | **3.02** |

The last model places about 50.6% of rounded predictions within ±2 residues; mean programme R² is about 0.135. Adding the ancestry proxy changes MAE to 3.01, without a clear incremental gain in the reported uncertainty interval. These proxies are not donor-genotyped germline assignments. A random sequence split looks substantially better and is inappropriate as the main evidence for transfer across studies.

IMGT52 was the strongest single-position signal in all five existing folds; 42 and 55 also recur. In a stricter matched analysis, F42, G52 and A55 retain modest positive length associations, whereas the adjusted C55 effect is uncertain. That supports investigating actual residues alongside germline background; it does not establish that mutating them forces a particular loop length.

Our separate structural analysis uses a different endpoint: whether the CDR3 midpoint contacts the scaffold. Adding the first and last three CDR3 residues to a length/species/VJ-proxy baseline improves AUROC from 0.805 to 0.831 and improves probability error. However, none of the individually tested exact stem motifs passed the reported multiple-testing correction. A useful joint predictor can exist without a single decisive motif. These scores cannot be compared directly with NbFrame's different conformation labels.

Local source reports: [length benchmark](</Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_prediction/results/README.md>), [contact controls](</Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_support/results/controlled/README.md>), [residue switches](</Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_support/results/residue_switches/README.md>). The portable same-background examples also include CDR3 lengths 11, 12, 15, 16, 18, 19 and 21 despite identical outside-CDR3 sequence.

## 5. Experimental evidence for scaffold–loop compatibility

In the 7D12/Vobarilizumab grafting experiment, the graft had approximately 350-fold weaker affinity and its melting temperature fell from 63.6°C to 52.2°C. Structural and back-mutation experiments implicated framework–CDR3 interactions, including positions 42 and 52. This is direct experimental support for compatibility affecting conformation and function in that system, not a universal rule linking a tetrad to a fixed length. [Kinoshita et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9601775/)

A separate humanization study found context-dependent effects involving framework residues and extra cysteines. It reinforces the need to evaluate combinations and starting scaffolds rather than assign one universal benefit to a residue. [Fernández-Quintero et al., 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11487682/)

This suggests an eventual causal experiment: hold a CDR3 fixed while varying a small mechanistically motivated framework panel; separately hold the framework fixed while varying CDR3 stem/partner residues. Measure conformation and function independently. Observational germline associations alone cannot establish these counterfactual effects.

## 6. Recommended next analysis

**First: predict loop architecture and cysteine arrangement, then ask how much exact length becomes predictable within those groups.** This is a proposed strategy, not a completed result.

1. **Define nonoverlapping prediction tasks.** For a completely hidden CDR3, allow only germline candidate sets, species, outside-CDR3 residues and CDR1/2. For a supplied CDR3, also allow its stem, cysteine locations, length and chemistry when predicting geometry. Do not let the supplied-loop task masquerade as a hidden-loop prediction.
2. **Build conditional distributions.** Estimate probabilities for three-residue length bins, extra CDR3 cysteine, terminal residue classes and conformation. Compare V background alone, actual tetrad alone, broader framework, CDR1/2, and their combinations. A useful output is a calibrated distribution with uncertainty and source counts, not one supposedly required length.
3. **Use uncertain germline assignments honestly.** Preserve candidate sets and assignment scores, perform target-position-masked assignments, and repeat analyses after collapsing indistinguishable references. Species-matched nucleotide V/J evidence should take precedence over amino-acid proximity where available.
4. **Test alternative cysteine partners in the forward direction.** Start with C55 and extra CDR1 cysteines as predictors; assess CDR3 cysteine occurrence and location. Separate natural from designed repertoires. Do not use total cysteine count or CDR3-derived labels as hidden-loop inputs.
5. **Benchmark geometry under matching definitions.** Compare NbFrame as released, a retrained IMGT-outside-CDR3 version, germline-only and tetrad-only baselines, then stem-enhanced models. Measure both stem-angle class and actual loop/scaffold contacts; they are related but not identical outcomes. Use measured structure labels, not one model's predictions as independent validation of another.
6. **Investigate J retention and stem chemistry.** Distinguish J gene identity from how much J sequence survives trimming. Evaluate terminal aromatic residues together with IMGT42/52 and alternative cysteine arrangements. Retained D/J and junction insertion lengths are explanatory components of observed CDR3 length; deriving them from that same CDR3 and calling them independent predictors would be circular.
7. **Validate across sources and biological groups.** Keep related publications/programmes, donors and near-clones together where identifiable. Use study-held-out and germline-group-held-out tests for different questions. Fit feature selection and calibration inside training folds. Report balanced accuracy, PR-AUC where classes are rare, Brier/log loss, MAE and length-bin calibration with study-level uncertainty. Bootstrap studies/donors rather than treating every sequence as independent.
8. **Quantify information added beyond inheritance.** Compare each added feature set against the same germline/study baseline using held-out predictive improvement and conditional permutation within adequate strata. Use hierarchical partial pooling for sparse genes rather than unstable per-gene estimates. Report FDR for exploratory interactions and replication separately from initial discovery.

Novelty would lie in reproducible conditional effects, alternative-partner interactions or prospective design benefit beyond existing germline/tetrad rules. The broad findings that framework affects CDR3 shape, long loops associate with extra cysteines, and germlines differ in length preference are already published.

## 7. Additional recent resources and limits

The Therapeutic Nanobody Profiler evaluates multiple structural/developability descriptors; its study reinforces that compactness is not fully captured by length and computational descriptors have limited correspondence with measured assays. It is a complementary measurement panel, not a validated universal folding classifier. [TNP, 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC12963540/)

The November 2026 study of 181 untagged VHHs provides valuable experimental developability evidence, but its data statement says protein sequences were omitted and proprietary sequences are unavailable. It is therefore not immediately a complete open sequence-to-assay training set. Selection and protein-A purification also need accounting for. [Fricke et al., 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13772841/)

NanoAbLLaMA's high germline-generation percentages describe compliance with a requested germline during generation. They are not accuracy for predicting an unknown CDR3's length, shape or experimental folding. [Wang et al., 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11893428/)

Amass also identified a 2026 dromedary study reporting 34 selected VHH sequences from one animal, including unusually long CDR3s and germline origins the authors describe as previously unreported. It is a candidate challenge set for the limits of our current reference panel, not an unbiased repertoire or proof of newly validated genomic V genes. Its overlap with our database has not been checked. [Idoudi et al., 2026](https://pubmed.ncbi.nlm.nih.gov/41662528/)

**Search and provenance.** Searches combined Amass, web searches, primary full texts, and the NbFrame repository; a final recent-literature search was restricted to 2025–27 November 2026. Elicit access was unavailable under the connected plan and Wiley access was denied; accessible primary sources were used. Three recent full-text XMLs and their download checksums are saved under `sources/`. The attempted Tu 2020 XML download failed; its web-accessible paper was checked as background, not used for exact per-gene numerical estimates. [Tu et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7450171/)

Published repertoire datasets may already be in our source collections, and multiple papers may reuse animals or sequences. Before claiming independent replication, match accession, study, donor and sequence provenance. Large sample counts do not resolve these dependencies.

**Deliverable status.** Literature review complete; existing results reconciled; 12-example numbering audit executed and passed. No new predictive model fitted, no designer score added, and no functional claim inferred from natural-sequence frequency.
