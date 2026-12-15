# From germline ancestry to CDR3 architecture

## An evidence-based programme for VHH association discovery

**27 November 2026 | All VHHs | Literature synthesis, existing results and proposed analyses**

**Recommendation:** first map germline-associated length distributions and the actual residues carried by those germlines. Then distinguish loop architecture and cysteine arrangements, and test whether these distinctions improve length prediction on independent studies. Use structure predictors to evaluate geometry and prioritize experiments; establish biological associations primarily against experimental structures and observed repertoires.

This report combines the two preceding literature reviews, the submitted CDR3-determinants artifact, our reference alignments, and existing sequence/contact analyses. Numerical project results below are reused, not newly fitted. Reference-residue tables are freshly extracted from the verified alignment. The analysis stages are proposals. No new predictor has been validated and no designer rules have been changed.

### The question we can answer

A germline label bundles many inherited features. The practical question is which of those features explain a reproducible preference for CDR3 length, chemistry or geometry, and which add information after ancestry and study are accounted for. A residue may be a useful family marker, a predictor within a family, or part of a causal support mechanism. These are different levels of evidence.

Length and architecture are also different outcomes. A short loop need not be extended, and a long loop need not be kinked. Base angle, whole-loop placement, local secondary structure and framework contact should be measured separately before deciding whether to combine them.

**The proposed order:** reliable annotation -> germline distributions -> residue contrasts -> architecture and bond classes -> length conditional on architecture -> structure-model benchmark -> focused experimental tests.

## 1. What the evidence currently supports

The 2023 structural study reported extended conformations in 75% of S53-assigned VHHs (106 structures) and kinked conformations in 82% of IGHV3-3-assigned VHHs (175 structures). The study included 385 unique structures overall. These are sampled structural proportions, not calibrated prospective predictions or proof that V-gene choice determines shape. [Bahrami Dizicheh et al., 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10439903/)

The 2025 repertoire comparison supports shorter S53-associated loops and longer S65-associated loops, with species-dependent strength of association. It links length to several charge, composition and structural properties, without establishing causal direction or a highly accurate exact-length predictor. Its data programme is represented in our inventory, so agreement with our results is not automatically independent replication. [Zhang et al., 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12394203/)

Experimental perturbations make scaffold-loop compatibility more than a statistical possibility. Grafting 7D12 CDRs onto another framework substantially impaired affinity and thermal stability; back-mutations implicated framework interactions including positions 42 and 52. A separate 2026 alpaca VHH study found that replacing an FR2-CDR3 disulfide could preserve binding despite a stabilizing role for that bond. Neither study establishes a universal rule for permissible loop length. [Kinoshita et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9601775/), [Akazawa-Ogawa et al., 2026](https://pubmed.ncbi.nlm.nih.gov/42448421/)

Finer structural labels are worth testing. A 370-structure analysis distinguishes helical bends, non-helical kinks and extended structures, with C-terminal Tyr preferences in some subclasses. It also shows why conventional antibody H3 rules should not be imported uncritically into VHHs. Its Chothia boundaries must be reconciled with our IMGT definition. [Kuroda and Tsumoto, 2023](https://link.springer.com/protocol/10.1007/978-1-0716-2609-2_2)

### What our existing data add

| Existing observation | What it supports | What it does not establish |
|---|---|---|
| IMGT52 is the top single-position length signal in all five existing programme-held-out folds | A compact, interpretable length baseline | A universal effect of mutating residue 52 |
| Framework plus CDR1/2 reaches about 3.02-residue MAE | Useful but incomplete sequence prediction | A narrowly determined length for each scaffold |
| First and last three CDR3 residues improve midpoint-contact AUROC from 0.805 to 0.831 | Joint stem information helps explain placement | A single confirmed decisive motif; none passed the reported motif FDR screen |
| Contact probabilities at 52/57/66 increase with length even without a detected extra disulfide | CDR2-adjacent support is not solely a disulfide phenomenon | Proof that every extra contact stabilizes the fold |
| C55 effects weaken or become uncertain after ancestry/study adjustment | Raw cysteine/length associations partly track background | Proof that the bond has no effect on shape or stability |
| Gene-adjusted residue-switch gains do not survive the expanded multiplicity correction | Stronger validation is needed for new rules | Absence of biological interactions |

Sources: [length benchmark](</Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_prediction/results/README.md>), [stem/contact analysis](</Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_support/results/controlled/README.md>), [disulfide sensitivity audit](</Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_support/results/controlled/disulfide_followup/README.md>), [residue-switch analysis](</Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_support/results/residue_switches/README.md>).

![Current held-out length benchmark](/Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/germline_cdr3_review/figures/length_prediction_baseline.png)

The length benchmark contains 353,200 exact-CDR3 representatives across 15 studies grouped into 13 programmes. Scores weight programmes equally; the cohort includes synthetic libraries. The V/J inputs are amino-acid nearest-reference proxies, not definitive inherited genotypes. The full framework/CDR1/2 model places about 50.6% of rounded predictions within two residues. These qualifications remain attached to every comparison with a new model.

## 2. Which specific germline residues are candidates?

All positions below use **IMGT**. These are actual residues in our reference alignment, not inferred consensus residues from mature sequences.

| Reference | Tetrad 42/49/50/52 | 15 | 35 | 54/55 | 57/62 | 66 | 80 | 98/99 |
|---|---|---|---|---|---|---|---|---|
| IGHV3S53*01 | YQRL | P | S | A/A | T/- | N | R | D/T |
| IGHV3-3*01 | FERF | A | S | A/A | S/G | Y | R | D/T |
| IGHV3S61*01 | FERG | P | D | S/C | S/D | Y | R | G/T |
| IGHV3S62*01 | FERG | P | D | S/C | S/D | Y | R | G/P |
| IGHV3S63*01 | FERG | A | D | S/C | S/D | Y | R | G/T |
| IGHV3S65*01 | FERG | P | D | S/C | S/G | N | R | D/T |
| IGHV3S66*01 | FERG | A | D | S/C | S/D | Y | S | G/T |

Position 35 is in CDR1; 57/62 are in CDR2; 66/80/98/99 are in FR3. A dash denotes a reference alignment gap, not missing evidence or a zero-frequency amino acid. The reference panel covers 17 alpaca V alleles and stops at IMGT104 because many reference sequences are partial at the 3-prime end. It does not specify a complete CDR3 or J region. [Verified reference alignment](</Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/germline_relationships/results/vhh17/README.md>)

![Residues across the 17 reference alleles](/Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/germline_cdr3_review/figures/reference_candidates.png)

### Priority residue hypotheses

| Site or feature | Association to investigate | Present evidence and limitation |
|---|---|---|
| **42: F versus Y** | Kinked/framework-contacting versus extended architecture; length preference | Published association plus our conditional length signal; strongly linked to germline/tetrad |
| **52: F/G versus L/W** | Packing mode, contact probability and length | Strong project predictor; F/G tendencies cannot be treated as interchangeable biochemical mechanisms |
| **49: E versus Q** | Whether local polarity/charge adds beyond 42/52 | Published conformation feature; highly linked to inherited background |
| **55: C versus A** | Alternative disulfide partner; length within an architecture | Raw association is strong in some groups; independent length role unresolved |
| **CDR1 extra cysteine** | Alternative partner for a CDR3 cysteine | Candidate competition with C55; must distinguish sequence compatibility from an observed bond |
| **57: S/T/N and other observed states** | CDR2 support and length-dependent contact | Directly follows our two-state/three-state work; FQRL57 has no established deterministic rule |
| **62: D/G/gap; 66: Y/N** | CDR2 geometry and its boundary with FR3 | Differences exist among related references; 66 has a structural contact signal, but state-specific independent effects remain to be established |
| **80: R/S and observed variants** | CDR2-CDR3 spatial relationship | S66 differs from several related references; VHH-specific causal evidence is limited |
| **15: P/A; 99: T/P** | Residual associations within very similar inherited backgrounds | Useful tests of confounding and assignment ambiguity; not confirmed new mechanisms |
| **35 and other CDR1/2 charged residues** | Charge pattern, surface chemistry and architecture | Test actual location and charge density, not only total charge; length/composition coupling can mislead |
| **CDR3 stem and terminal aromatics** | Base geometry and helical versus non-helical bending | Use only when the loop is supplied; do not call these outside-CDR3 predictors |

This is a prioritized candidate list, not a claim that each residue has already been proved to explain the germline association. Broader framework sites remain in regularized comparison models so that a short list does not conceal omitted predictors.

### Especially informative reference contrasts

**S61 versus S65** shares FERG and C55 but differs at four aligned sites: V2/L2, D62/G62, Y66/N66 and G98/D98. This is a focused hypothesis for CDR2/FR3 effects beyond the tetrad. It cannot isolate position 66 by itself.

**S61 versus S66** shares FERG and C55 but differs at Q1/E1, P15/A15, L30/F30, Y36/D36 and R80/S80. This motivates a CDR1-chemistry plus CDR2-support comparison, with all five changes considered.

**S61 versus S63** differs at P15/A15 across the displayed reference alignment; **S61 versus S62** differs at T99/P99. These apparently clean comparisons are also assignment traps: masking the sole distinguishing site removes their displayed reference distinction. Analyze observed P/A or T/P states within a pooled ambiguous ancestry group, supported by nucleotide/donor evidence where available. Do not claim to control a uniquely identified gene if the assignment depends on the tested residue.

**S53 versus S54** shares YQRL but differs at seven aligned positions, including 57, 58, a gap/G at 62 and N/Y at 66. This offers a same-tetrad comparison; it is not a one-residue experiment. **IGHV3-3 versus S60** shares FERF while differing in C55 status and seven other positions, another useful contrast with substantial linkage.

## 3. The statistical distinction that determines what we can claim

For each tested amino acid, record three versions: the candidate inherited reference state, the actual mature state and the deviation between them. A gene label and a fixed inherited residue are often perfectly collinear. No regression can separately estimate their independent effects without informative variation or stronger assumptions.

Use three complementary comparisons:

1. **Between germlines:** estimate total differences in CDR distributions, stratifying species and study. This describes inherited-background preferences.
2. **Within plausible germline groups:** compare mature residue states after masking the tested position from ancestry assignment. This asks whether a residue adds information beyond the inferred background. Mutation burden, lineage and selection remain potential confounders.
3. **Across backgrounds with the same residue change:** examine whether directions replicate where the surrounding sequence differs. Related clonal sequences do not constitute independent recurrences.

If a residue has no overlap within the required strata, report **not separately identifiable**. Do not replace that result with a highly confident coefficient from a model extrapolating across nonoverlapping groups. Conditional feature importance is descriptive prediction evidence; it is not proof of evolutionary selection or a mutation's causal effect.

Our stricter existing matched length contrasts prioritize F42 (+0.544 residues), G52 (+0.568), W52 (-0.705) and A55 (+0.622). A55 is positive in all 11 eligible programmes. C55 is -0.197 with an interval spanning zero. These contrasts are exploratory, not globally corrected discoveries or necessarily direct two-amino-acid substitutions. Freeze them as candidates for a new validation analysis rather than count them again as new findings. [Existing contrasts and intervals](</Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_prediction/results/README.md>)

## 4. Data and outcome definitions

| Data layer | Reuse | Required qualification |
|---|---|---|
| Sequence repertoire | Existing deduplicated sequences, provenance and programme grouping; rebuild from broad rows when available | Keep natural, immunized, selected and synthetic sources distinct; database overlap is not replication |
| Germline/reference layer | Species-matched nucleotide assignments where present; ambiguous candidate sets; verified 17-reference alignment | The panel is alpaca-specific and incomplete for all camelids; amino-acid nearest matches remain proxies |
| Experimental structures | Existing 674 unique-domain cohort and annotated contacts | Reaudit quality, missing sulfur atoms, sequence redundancy, bound/unbound state and source publication |
| Selected residue-switch cohort | Hypothesis generation and reproduction of conditional frequencies | Selected on outcomes/residue states; unsuitable for unweighted population prevalence |
| Predicted structures | New model benchmark and subsequently qualified expansion | Predictions are not independent biological validation of relationships encoded in model training |

An exact-sequence identity table should link every observation to all known database, study, donor, clone and assay records. Maintain separate observation tables for repertoire, coordinates and assays. Missing provenance must stay explicit. Counts in this report describe analysis cohorts, not the current total database size.

For all CDRs report exact IMGT length, three-residue bins and distributions rather than a single mean. Use bins 3-5, 6-8, 9-11, 12-14, 15-17, 18-20, 21-23, 24-26 and onward, with an explicit shorter tail. Empty or sparse bins must remain visible. CDR1/2 lengths are partly encoded by the V segment, so their predictability from V does not imply equally strong CDR3 prediction.

Architecture needs several independently recorded axes: C-terminal base geometry; reach and midpoint-framework contact; local helix/beta-hairpin content; contacts to FR2, CDR1 and CDR2; and disulfide topology. Start with the existing 4.5-A heavy-atom contact definition and sequence-neighbor exclusion, then perform the established distance sensitivities. Retain continuous measures and mixed/uncertain cases alongside categorical labels.

Bond classes are canonical-only **when verified**, C55-CDR3, CDR1-CDR3, other inter-region bonds, intra-CDR3, multiple extra bonds, and uncertain/unpaired cysteines. “No extra bond detected” is not identical to “one confirmed bond.” Geometry and coordinate completeness determine observed topology; cysteine sequence patterns provide compatibility features only.

## 5. Stage 0 - Freeze the analysis and audit identifiability

**Question:** which comparisons are supported by the available observations?

Create a germline-by-study-by-species coverage table, with counts of sequences, near-clone clusters, donors and structures. Add counts of each candidate residue state, each CDR3 length bin and each bond/architecture class. Reconcile all numbering schemes to residue identity and sequence index. Audit target-masked ancestry assignments and collapse references that become indistinguishable.

Freeze an analysis manifest covering outcomes, primary candidates, inference populations, source grouping, excluded synthetic subsets, validation folds and test families. Describe it as a prospective plan for these new analyses, not retroactive preregistration of the exploratory work already done.

**Output:** a coverage/identifiability matrix and locked validation manifest. No residue-specific independence claim proceeds without within-background support. Initial high-confidence reporting should require consistent replication in at least three independent study programmes where possible, meaningful state counts and a useful uncertainty interval; this is a proposed reporting gate, not a universal statistical guarantee.

## 6. Stage 1 - Quantify germline preferences without inventing limits

**Question:** how much do germline and species shift each CDR distribution?

Fit hierarchical distributional models for CDR1/2/3 length and CDR3 cysteine, aromaticity, charge density, hydropathy and stem-residue classes. Allow partial pooling across germline groups and studies. Use actual observed length distributions or flexible count/ordinal models rather than assuming every germline has one Gaussian peak. Repeat with clone-balanced and study-balanced weights and separate natural from engineered repertoires.

Compare a no-sequence baseline, species, germline candidate group, J assignment where reliable, and their combinations. Record the distinction between J gene identity and retained J length. Junction insertion/deletion lengths reconstructed from CDR3 are explanatory components of observed length, not independent hidden-loop predictors.

**Output:** one distribution card per germline group, showing median, central interval, bin probabilities, source counts and assignment uncertainty. Add distribution overlap and prediction intervals. No observed upper tail should be described as a biological maximum. The 31,720-row species-matched selected cohort from our prior germline work is useful for reproduction, not the main unbiased prevalence reference.

## 7. Stage 2 - Find which residues carry the associations

**Question:** does actual residue identity improve prediction beyond ancestry, and are its effects reproducible?

Run two aligned analyses. First, explanatory matched/fixed-effect contrasts estimate state differences within informative study, species and ancestry strata. Second, nested programme-held-out prediction compares feature blocks: germline; tetrad; broader framework; CDR1/2 sequence and properties; and targeted interactions. Where both states occur in enough donors, add donor/lineage controls. Distinguish within-gene deviations from between-gene means to expose inherited versus residual effects.

Prioritize 42x52, 55xCDR1-cysteine, 57x66, 62x66, and 80xCDR2-geometry interactions. Test 15 and 99 as preselected ancestry-sensitive candidates. Introduce CDR3 stem or terminal-aromatic interactions only for supplied-loop architecture tasks. Apply shrinkage and nested selection; use conditional rather than unrestricted permutation so that shuffled features do not create impossible germline backgrounds.

Report per-state denominators, effect sizes, cluster-aware uncertainty, directions across studies, incremental held-out performance and adjusted q-values. Correct the candidate interaction family separately from any expanded scan, and label both. A raw association that vanishes after adjustment remains biologically descriptive but does not become a new independent rule.

**Output:** a residue-evidence matrix with four statuses: inherited marker; residual replicated association; exploratory/sparse; not identifiable. Include negative results. SHAP values or model importance may help display a fitted predictor but must not substitute for these tests.

## 8. Stage 3 - Model loop architecture and cysteine arrangements

**Question:** which support mechanisms distinguish loops of similar length and ancestry?

Begin on experimental structures. Assign broad and finer architecture categories from reproducible geometry; blind/manual review resolves ambiguous examples without consulting their predicted sequence class. Fit classifiers for shape, contact pattern and bond topology with uncertainty and an unknown category. Keep quantitative reach, helix fraction and contact density as parallel outcomes.

Test compensatory support directly: within matched germline/study/length strata, compare covalent tethers with hydrophobic packing, hydrogen-bond networks and CDR2 contacts. Do not infer compensation solely because one type is absent. The existing disulfide audit shows that 52/57/66 length/contact associations persist in the no-extra-bond restriction, while adjusted C55 placement contrasts remain unresolved. Those two observations motivate this analysis but do not prove a mechanism.

For sequence repertoires, estimate **P(extra CDR3 cysteine | outside-CDR3 sequence, ancestry, species)**. Our previous 97.3% versus 11.0% FERG result estimates C55 frequency among selected CDR3-cysteine-positive sequences; it cannot be reversed into the requested forward probability. Likewise, total cysteine count contains part of the target when CDR3 cysteine is the outcome. [Selection issue in the alpaca grouping study](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2024.1447212/full)

Local backbone-state categories offer an additional analysis: test framework/CDR1/2 states against CDR3 substructures, conditioned on length and ancestry, with sparse-state pooling. This adapts published structural-alphabet and information-analysis methods; it is not a claim that the methods or the resulting VHH associations are novel. [VHH Protein Blocks analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC7061911/), [framework-loop information analysis](https://academic.oup.com/peds/article/32/3/109/5571587)

**Output:** an architecture/bond atlas with measured versus predicted status, informative sample counts, calibrated class probabilities and a separate catalogue of unresolved examples.

## 9. Stage 4 - Does architecture make length more predictable?

This stage must distinguish an explanatory question from a deployable prediction.

| Track | Inputs | What its result means |
|---|---|---|
| **Observed architecture** | Experimentally measured shape/bonds plus outside-CDR3 features | Descriptive length distributions within real structures; not an independent causal effect or a hidden-loop deployment score |
| **Predicted architecture, CDR3 hidden** | Architecture/topology probabilities generated using only outside-CDR3 inputs | Whether structured modelling improves length prediction without using the answer |
| **Supplied CDR3** | Entire loop, its length and/or stem, plus scaffold | Predict geometry, compatibility or measured function; length is already known |

For the hidden-loop track, compare a direct length model with a soft mixture of architecture-specific length models. The gate uses probabilities rather than a hard label, retaining ambiguity. Generate all training gates out of fold and fit/calibrate everything within the outer programme split. A true test-set geometry label or a prediction computed from the full CDR3 must never enter this benchmark.

The intended model is: **P(length | X) = sum over architecture/bond classes of P(length | class, X) x P(class | X)**, where X contains only permitted inputs. This is a modeling factorization, not a proven causal pathway. If the gate is derived from the same X, it introduces no new information in principle; any improvement comes from a better inductive bias or training strategy and must beat a strong direct model using the same X.

Compare MAE, probabilistic log score, interval coverage/width and three-residue-bin calibration. Report study-level paired uncertainty and performance in rare/long-loop groups. Compare models on the same eligible rows. A narrower distribution after conditioning on true observed shape is interesting but does not itself demonstrate predictive improvement.

**Output:** a clearly separated descriptive result and a genuinely CDR3-hidden prediction result. If the hierarchical model does not improve validation, retain the simpler length model while preserving the architecture findings.

## 10. Stage 5 - Evaluate NbFold, NbFrame and NbForge

These names identify different tools. **NbFrame** classifies loop conformation; **NbForge** generates structures with explicit nanobody/disulfide objectives. Their 2026 preprint reports 86% sequence-classification accuracy on 100 held-out structures for NbFrame. Its training choices make external calibration and definition-matched testing important. [Primary preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC13119344/)

**NbFold** is a separate nanobody structure-prediction resource. Its September 2026 V2 Zenodo deposit lists weights, benchmarks and predictions, totalling 70.4 MB. The newer v4 record, dated 20 November, lists only a small reviewer-support archive despite retaining the broader description. A reproducible inference package, associated publication status, training membership and platform requirements were not verified in this review. Pin the actual versions/files rather than assume “latest” is a complete installation. [NbFold V2](https://zenodo.org/records/22760546), [NbFold v4](https://zenodo.org/records/24389227)

### Benchmark sequence

1. **Feasibility and provenance:** record code/weight versions, file checksums, terms, dependencies, CPU/GPU requirements and exact training/test lists where available. For NbFold, first establish a supported inference path. Existing deposited predictions can be audited meanwhile, but are not a new inference run. Missing training membership limits claims of generalization.
2. **Small technical pilot:** select approximately 30-60 eligible experimental VHHs spanning length, architecture and extra-bond arrangements, subject to available independent cases. This checks successful execution, numbering, coordinates and metrics; it is not a powered biological validation.
3. **Common full benchmark:** evaluate NbFold if runnable, NbForge, NanoBodyBuilder2 and IgFold on the same experimentally solved sequences. Keep publication/near-clone groups together and exclude known training relatives where feasible. Report common-case and all-attempted results so failures cannot improve an apparent average.
4. **Metrics that answer our question:** CDR3 RMSD after framework alignment, backbone versus all-atom error, stem/middle error, architecture recovery, contact precision/recall, disulfide partner precision/recall and geometry, clashes, missing atoms, runtime, memory and calibrated confidence. Whole-domain RMSD alone can conceal the loop failure of interest.
5. **Boundary ablations for NbFrame:** reproduce the released classifier, then retrain a strict outside-IMGT-CDR3 version and compare with germline/tetrad baselines. Removing AHo107A/N yields 18 residue-state features at nine sites. Retraining is required; zeroing features only at inference is not a fair ablation. Our 12-example audit maps AHo107 to IMGT105; Kabat94 maps to IMGT106. Both are inside our CDR3.
6. **Expansion only after calibration:** fold a stratified repertoire subset, retain model disagreement and uncertainty, and store predicted geometry separately from measured geometry. Agreement between models with related training data is not independent experimental replication.

Models that take a complete sequence already know its CDR3 length. They can help predict architecture and compatibility, but their full-sequence outputs cannot validate a claim that the scaffold alone predicts length. Similarly, a conformation predictor used in a folding model's training cannot provide independent confirmation that the folding model discovered the same conformation rule.

For grafted or synthetic controls, label them as unmeasured designs, not known nonfolders. Preserve natural controls matched by ancestry and loop length; vary one hypothesized compatibility feature at a time where possible. Predicted confidence is a prioritization signal until linked to assays.

**Output:** a model scorecard with separate measured accuracy, training-overlap status, input availability, uncertainty and computational cost. Do not add a designer “folding probability” from an uncalibrated structural confidence score.

## 11. Stage 6 - Turn the strongest associations into experiments

Select a small panel of backgrounds representing the major architecture and cysteine arrangements, including an informative same-tetrad comparison. Hold CDR3 fixed while comparing framework states; separately hold the scaffold fixed while comparing stem/partner states. Include reciprocal combinations to detect interactions and distinguish a specific compatibility effect from a general expression defect.

The first candidates are 42/52 packing, C55 versus an alternative CDR1 partner, and CDR2/FR3 combinations at 57/62/66/80. Do not presume every natural substitution is tolerated. Measure expression/solubility, monomer fraction/aggregation, thermal stability and refolding separately; measure binding when a relevant assay exists. Structural characterization of selected contrasts tests whether the predicted geometric mechanism actually changed.

Use pilot variance and the intended smallest useful effect to size follow-up experiments. Sequence counts do not replace independent biological replication. For observational inference, power is driven by informative studies, donors and within-background contrasts, not the raw millions of rows.

**Output:** experimentally supported compatibility effects with context and uncertainty. A reproducible effect across backgrounds is a stronger contribution than another high-lift inherited motif.

## 12. Decision gates and deliverables

| Gate | Evidence needed before advancing | Deliverable |
|---|---|---|
| Annotation | Reliable positions, source grouping, ancestry uncertainty and state overlap | Coverage/identifiability matrix |
| Association | Reproducible direction, meaningful effect, corrected uncertainty and held-out improvement where claimed | Germline/residue evidence atlas including nulls |
| Architecture | Reproducible geometry definitions; missing and ambiguous bonds retained | Experimental architecture/bond atlas |
| Conditional length | Beats same-input direct model on unseen programmes with calibrated uncertainty | Length-distribution predictor or explicit no-gain conclusion |
| Prediction models | Reproducible inference, benchmarked loop/bond metrics and disclosed training overlap | NbFold/NbForge/NBB2/IgFold comparison |
| Design relevance | Measured benefit in matched experiments | Context-dependent rules suitable for later designer evaluation |

**Immediate first analysis batch:** complete Stage 0; rerun the broad germline length distributions; test the preselected 42/52/55 and CDR1-cysteine contrasts; then examine the S61/S65-associated 62/66 combination and the S66-associated 80/other-CDR changes. In parallel with these calculations, resolve NbFold inference feasibility and build the small experimental-structure pilot. Keep the much larger combinatorial scan behind the evidence and overlap checks.

The central opportunity is to discover whether several different support arrangements produce reproducible architecture preferences and whether those preferences explain residual length variation within inherited backgrounds. The broad framework-shape and cysteine-length relationships are established literature. The potentially new contribution would be conditional residue interactions, successful transfer across studies, and experimentally demonstrated compatibility beyond those inherited patterns.

## Provenance and reproducibility

The full reference-state export, exact reference-pair differences, candidate list and staged analysis plan accompany this report. Figures show existing benchmark results and reference sequence differences; neither is a new association test. Source hashes and quantitative verification are saved with the report build. The earlier [research review](</Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/germline_cdr3_review/RESEARCH_REVIEW.md>) and [artifact review](</Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/germline_cdr3_review/ARTIFACT_REVIEW.md>) retain additional source-specific qualifications.

Literature access is current to 27 November 2026. This is a targeted synthesis, not a claim of exhaustive systematic-review coverage. Predictive performance, biological causation and novelty remain separate questions throughout the programme.
