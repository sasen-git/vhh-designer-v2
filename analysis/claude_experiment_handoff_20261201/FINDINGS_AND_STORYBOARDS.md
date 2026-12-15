# Experiment and finding cards

Prepared 1 December 2026. New material after the 27 November germline handoff; historical literature is included only to explain decisions. Numerical results refer to the specified analysis snapshots, not new analyses.

## L01 — Why compare scaffold, ancestry and CDR3?

**Origin:** literature. **Status:** prior_evidence. **Evidence:** published observational literature.

**Question.** Do inherited scaffold differences help explain loop length and geometry?

**Why.** The broad association already exists in literature, so we need to test what remains after ancestry and study controls.

**What was compared.** Published length/contact and germline/conformation analyses; the supplied review reconciles definitions and numbering.

**Result.** Germline-associated conformation, length-related residue frequencies and framework contacts are established starting points. No universal exact-length rule follows.

**Boundary.** Do not badge broad length/contact or G52 enrichment as a new discovery. Study populations and numbering differ.

**Model scene.** Use 2P45_B, 7ON5_A; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Small evidence ladder: inherited association → controlled residual association → perturbation → transfer. Only mark the achieved steps.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Audit assignments before testing specific residues.

**Sources:** [COHESIVE_RESEARCH_PLAN.md](sources/analysis/germline_cdr3_review/COHESIVE_RESEARCH_PLAN.md), [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## L02 — An extra bond can matter without changing the coarse fold

**Origin:** literature. **Status:** prior_evidence. **Evidence:** published wet-lab intervention.

**Question.** Does preserving a similar shape imply preserved stability?

**Why.** A contact or bond can change thermodynamics without visibly changing the crystal fold.

**What was compared.** Published R303 disulfide removal and separate context-dependent disulfide studies.

**Result.** R303 loses thermal stability/refolding despite a similar measured fold. Other published systems motivate noncovalent alternatives.

**Boundary.** These assays were performed by the cited authors, not by this project; the 5IVN asset below is a different, illustrative bond, not R303.

**Model scene.** Use 5IVN C55–C110 only as a labeled geometric example. Display the R303 literature result separately; do not put R303 assay values on the 5IVN molecule.

**Supporting chart.** Evidence diagram: shape, thermal stability, refolding and binding as separate readouts; no invented quantitative bars for unread assay tables.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Test an actually observed bond with a controlled removal cycle.

**Sources:** [report.md](sources/analysis/identical_framework_cdr3/results/report.md), [ARTIFACT_REVIEW.md](sources/analysis/germline_cdr3_review/ARTIFACT_REVIEW.md), [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## L03 — More detailed loop shapes are a useful next layer

**Origin:** literature. **Status:** prior_evidence. **Evidence:** published methods and classification.

**Question.** Are coarse “folded back” and “extended” bins hiding different mechanisms?

**Why.** A base kink, midpoint contact, whole-loop reach and local backbone motifs are distinct properties.

**What was compared.** Published shape subclasses and Protein Blocks; framework–loop information methods from a different antibody domain.

**Result.** These provide testable methods for architecture-stratified analyses; they are not new project results.

**Boundary.** Protein Blocks and the proposed architecture-gated hidden-loop length model have not yet been run.

**Model scene.** Use 7ON5_A, 5IVN_A; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Separate axes for base angle, midpoint contact and reach; avoid one combined architecture score.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Measure the available base and midpoint geometry first.

**Sources:** [COHESIVE_RESEARCH_PLAN.md](sources/analysis/germline_cdr3_review/COHESIVE_RESEARCH_PLAN.md), [ARTIFACT_REVIEW.md](sources/analysis/germline_cdr3_review/ARTIFACT_REVIEW.md)

## E01 — Germline labels become less certain when tested sites are hidden

**Origin:** project. **Status:** completed_descriptive. **Evidence:** sequence annotation audit.

**Question.** Are we testing a residue independently, or reusing that residue to assign ancestry?

**Why.** An assignment can depend on the very site whose association is being tested.

**What was compared.** 353, 493 exact-CDR3 representatives, 73 references; compare framework nearest-reference calls before/after masking tested framework sites. IMGT62 was already excluded because it is CDR2.

**Result.** Unique nearest calls drop from 68.5% to 51.4%; 190, 343 best-reference tie sets change. Provider V/J metadata were recovered for 270, 732 rows; only 128, 425 have consistent calls with both reference species matching the organism.

**Boundary.** Nearest reference and provider call are proxies, not donor genotypes. Ties are retained; protein data miss synonymous variation. Components reduce redundancy but are not verified clones.

**Model scene.** Use 5IVN_A; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Before/after bars 68.5% and 51.4%, with common denominator 353, 493; a separate provenance funnel rather than mixing denominators.

**Motion.** Mask the five framework sites on a fixed sequence; split the assignment badge into several tied possibilities rather than animating a gene mutation.

**Next decision.** Compare masked, provider and nucleotide-based controls on overlapping rows.

**Sources:** [REPORT.md](sources/analysis/germline_batch1/results/REPORT.md)

## E02 — Initial residue screen nominated G52, D62 and R80

**Origin:** both. **Status:** historical_superseded. **Evidence:** controlled retrospective association.

**Question.** Which of 42/52/55/62/66/80 associates with CDR3 length?

**Why.** These sites were prioritized from prior project signals, reference differences and literature.

**What was compared.** 24 planned contrast × endpoint tests; length comparisons use source/species/tied ancestry strata and near-CDR3 representatives.

**Result.** Initial G52−L52: +3.81 aa [2.19, 5.43], BH q=.0117, BY q=.0442. D62−G62 +0.56 and R80−S80 −1.01 aa pass BH only. F42/Y42 misses primary BH; C55 and Y66 are ancestry-sensitive.

**Boundary.** Historical screening result. The Nov 30 stricter follow-up supersedes any claim that G52 is confirmed independently of germline. Do not compare estimates from different samples as if only one method changed.

**Model scene.** Use 5IVN_A, 2P45_B; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Forest plot from batch 1 primary_results.csv; a prominent “later assessment: E24” ribbon.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Follow G52 with stricter uncertainty and original nucleotide checks; retain D62/R80 as secondary hypotheses.

**Sources:** [REPORT.md](sources/analysis/germline_batch1/results/REPORT.md), [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## E03 — Most fully matched architecture tests could not be estimated

**Origin:** project. **Status:** insufficient_support. **Evidence:** experimental-coordinate association audit.

**Question.** Do those amino-acid states distinguish loop architecture within comparable ancestry?

**Why.** Strong pooled differences can disappear as estimable comparisons once controls are imposed.

**What was compared.** Experimental structures matched by publication/species/ancestry, with length adjustment; overlap counted before interpreting effects.

**Result.** G52/L52, W52/L52, C55/A55 and R80/S80 had zero strict within-stratum overlap. F42/Y42 had 32 structures in ten groups: contact −3.0 pp [−24.4,+18.3], reach −1.02 Å [−4.39,+2.35].

**Boundary.** Missing overlap is not a negative biological result. The F42 estimate is imprecise and does not prove absence. This earlier geometry used midpoint/reach, not formal base kink.

**Model scene.** Use 2P45_B, 7ON5_A; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Availability matrix: estimable / insufficient df / no within-group variation, with n in each cell.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Seek matched variation rather than extrapolate a more flexible model across empty cells.

**Sources:** [REPORT.md](sources/analysis/germline_batch1/results/REPORT.md)

## E04 — Similar CDR3 s travel with similar surrounding sequences

**Origin:** project. **Status:** supported_observational. **Evidence:** fixed-length sequence neighbourhood analysis.

**Question.** At the same CDR3 length, what else is similar when loops differ by only one residue?

**Why.** Length must be held fixed before interpreting amino-acid similarity.

**What was compared.** Catalogue: 38, 502, 148 verified domains and 13, 240, 812 distinct CDR3 s; inference panel 673, 111 domains. Controls differ at ≥5 CDR3 sites but match study/length/species/inferred V/J.

**Result.** One-residue neighbours have +11.0 pp framework, +33.0 pp CDR1 and +37.2 pp CDR2 identity surplus; q=.000392 each. The within-programme pattern survives measured ancestry/tetrad/loop-length restrictions. Across-programme effects are smaller in the primary comparison.

**Boundary.** Dependent repository observations, not known evolutionary substitutions. Related lineage, selection and engineered-library design remain possible explanations.

**Model scene.** Highlight CDR3, then CDR1/2 and framework on 5IMM as an anatomy guide. Actual neighbour sequence examples must come from the source report; this single structure is not the tested pair.

**Supporting chart.** Three surplus bars with CIs, then a separate cross-programme panel. Show the full-catalogue counts only in a scope chip.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Match the amount of framework difference to see how much shared background contributes.

**Sources:** [report.md](sources/analysis/cdr3_neighbourhoods/results/report.md)

## E05 — Matching framework differences weakens, but does not erase, similarity

**Origin:** project. **Status:** supported_observational. **Evidence:** matched controls and held-out prediction.

**Question.** How much of the CDR3–CDR1/2 association tracks the surrounding framework?

**Why.** Two similar loop sequences may share ancestry and context rather than directly require one another.

**What was compared.** Same 22, 223 one-residue comparisons across 13 sufficiently supported programmes; controls additionally match framework substitution/gap burden.

**Result.** CDR1 surplus 23.38→13.50 pp [3.08, 23.93], q=.0232; CDR2 25.42→15.97 pp [7.34, 24.59], q=.00664. Held-out linear error falls 19.79→11.88 pp with framework features; extra CDR3 features give 11.97. Nonlinear 10.27→10.31.

**Boundary.** Matching mismatch burden is not matching every residue identity. The reductions are not causal percentages explained; identical-framework-only inference had only three supported programmes.

**Model scene.** Use 5IMM_B; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Paired before/after bars on the SAME rows; adjacent small prediction-error plot, lower better, no causal pie chart.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Use exact framework strata and concrete contact hypotheses.

**Sources:** [REPORT.md](sources/analysis/cdr3_coupling_drivers/REPORT.md)

## E06 — A fixed CDR3 length does not lock one CDR1/2 amino acid

**Origin:** project. **Status:** not_supported. **Evidence:** conservation and multiplicity-controlled site tests.

**Question.** Are any CDR1/2 positions essentially fixed by exact CDR3 length?

**Why.** A strong overall similarity signal could still come from variable family-specific residues.

**What was compared.** 366 well-supported exact-length × base-position cells; programme-balanced amino-acid frequencies.

**Result.** No cell reaches 95% for one amino acid; maximum ≈89.7% G27 at length 23. At length 18, modal A38 is only 40.5% and S57 38.1%. No individual site-neighbour effect survives the 947-test family after framework matching.

**Boundary.** This rejects a near-deterministic rule in these supported cells, not all context-specific preferences. Gaps are not amino-acid identities.

**Model scene.** Use 5IMM_B; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Compact length 18 sequence-logo bars for selected sites, visibly show all remaining amino acids and gaps separately.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Look at geometry and inherited background instead of searching for one universally fixed residue.

**Sources:** [REPORT.md](sources/analysis/cdr3_coupling_drivers/REPORT.md)

## E07 — The CDR1–CDR3 stem contact is more conserved than its sidechain

**Origin:** project. **Status:** completed_descriptive. **Evidence:** experimental structures.

**Question.** Can the same contact location tolerate several amino acids?

**Why.** Backbone atoms can create a shared contact despite different sidechains.

**What was compared.** Historical Nov 28 cohort: 563 full-sequence representatives with known publications; ≤4.5 Å heavy-atom distance and sequence separation≥4.

**Result.** Position 38 contacts CDR3 in 563/563; CDR3 N2 contacts CDR1 in 563/563, specifically N2–38 in 559/563. At 38, nearest atoms are backbone–backbone in 1, 609/2, 870 residue-pair contacts (56.1%).

**Boundary.** N2 means the second CDR3 residue, not an asparagine. Historical cohort precedes later provenance exclusions. Closest atoms are not hydrogen-bond assignments, and sidechain identity can still affect packing/conformation.

**Model scene.** Zoom to IMGT38 and the second CDR3 residue. Show N–Cα–C–O backbone atoms as one explicit backbone trace, with the R group drawn separately. Compute/display the actual atom pair from supplied contacts; do not invent an H bond.

**Supporting chart.** Small contact-frequency bars plus backbone/backbone-sidechain/sidechain counts. Denominator 2, 870 contacts differs from 563 structures.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Test backbone conformation/contact persistence, not only residue replacement.

**Sources:** [REPORT.md](sources/analysis/cdr3_coupling_drivers/REPORT.md)

## E08 — Unchanged CDR1/2 sequence can hide large structural shifts

**Origin:** both. **Status:** completed_descriptive. **Evidence:** published structure comparison.

**Question.** Does identical loop sequence mean identical loop conformation?

**Why.** Our sequence associations alone cannot reveal changes in backbone placement.

**What was compared.** 4POY-A versus 4PPT-A: identical CDR1/2 sequences; length 14 CDR3 differs Q↔E at its sixth residue, while ligand/state also changes.

**Result.** Framework Cα RMSD≈0.38 Å, CDR1≈4.69 Å, CDR2≈2.44 Å after framework alignment.

**Boundary.** Known metal-switch system from literature. The comparison cannot isolate a Q6E causal effect because state/ligand also differs.

**Model scene.** Use 4POY_A, 4PPT_A; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Three RMSD bars beside the measured overlay. Label state difference prominently.

**Motion.** Cross-fade between two labeled experimental structures; no interpolated trajectory presented as measured motion.

**Next decision.** Hold ligand/antigen/metal state constant in mutation experiments.

**Sources:** [REPORT.md](sources/analysis/cdr3_coupling_drivers/REPORT.md)

## E09 — CDR1 and CDR2 lengths do not show a general seesaw rule

**Origin:** project. **Status:** not_supported. **Evidence:** controlled length analysis.

**Question.** Does a longer CDR1 get compensated by a shorter CDR2?

**Why.** The loops are spatially nearby, but spatial proximity does not guarantee length compensation.

**What was compared.** Same study/species/V/J and exact CDR3 length; one-residue CDR3 neighbours.

**Result.** 88.91% both lengths unchanged; 9.34% one changes; 0.89% opposite; 0.86% same direction. Exact nonzero cancellation occurs in 0.32% of all pairs. Adjusted slope −0.042 aa/aa [−0.107,+0.023], q=.321.

**Boundary.** No supported general compensation; rare architecture-specific cases remain possible. Total loop length is not three-dimensional compactness.

**Model scene.** Use 5IMM_B; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Stacked count/proportion chart plus a slope-and-CI dot crossing zero. Do not make opposite changes look common by showing only changed pairs.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Treat CDR lengths as separate variables and test contact-specific interactions.

**Sources:** [REPORT.md](sources/analysis/cdr3_coupling_drivers/REPORT.md)

## E10 — No reproducible CDR3 substitution rule emerged

**Origin:** project. **Status:** not_supported. **Evidence:** multiple-testing-controlled sequence analysis.

**Question.** Which CDR3 positions, charge changes or amino-acid exchanges require CDR1/2 changes?

**Why.** This was the natural mechanistic follow-up to the similarity association.

**What was compared.** Matched exact-length comparisons: position/end distance, charge, cysteine, proline, glycine, aromatic/hydrophobic and exact exchange terms; framework differences controlled.

**Result.** No primary CDR3 position/chemistry term survives correction. No exact exchange survives 190×2 tests; no extra site-level feature survives 374 tests. Structural contact propensity adds no supported predictor (minimum q≈.303).

**Boundary.** Insufficiently replicated conditional/rare effects could exist. Isolated sensitivity hits (e.g. charge) must not be promoted into confirmed rules.

**Model scene.** Use 5IMM_B; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** A small hypothesis matrix with tested/not-supported and corrected q values. Avoid a ranked “winner” for failed families.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Reduce the hypothesis space using real contacts and controlled perturbations.

**Sources:** [report.md](sources/analysis/cdr3_neighbourhoods/results/report.md), [REPORT.md](sources/analysis/cdr3_coupling_drivers/REPORT.md)

## E11 — The identical outside sequence supports many observed CDR3 s

**Origin:** project. **Status:** completed_descriptive. **Evidence:** exhaustive repository grouping.

**Question.** How much CDR3 variation appears with precisely the same framework and CDR1/2?

**Why.** Exact measured context is a stronger restriction than a coarse family label.

**What was compared.** Strict boundaries included. 1, 949, 019 repeated framework groups; 1, 249, 456 repeated groups identical everywhere outside CDR3.

**Result.** 247, 097/1, 249, 456 groups (19.8%) contain multiple CDR3 lengths; among groups with≥100 distinct sequences, 80.6% do. Framework+CDR2 groups 1, 624, 529; framework+CDR1 groups 1, 574, 962.

**Boundary.** Observed repository diversity is not validated folding tolerance. Depth changes the chance of observing diversity. Groups are not germlines or verified clones.

**Model scene.** Use a schematic fixed outside-CDR3 sequence with CDR3 alternatives from the source catalogue. 5IMM/9EZU may illustrate identical framework only, NOT identical CDR1+CDR2, because CDR2 differs.

**Supporting chart.** Nested matching requirements plus fraction with multiple lengths by sampling depth. Do not turn these counts into a total-VHH-space coverage estimate.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Examine structure/chemistry within matched contexts while retaining ascertainment.

**Sources:** [report.md](sources/analysis/identical_framework_cdr3/results/report.md)

## E12 — An apparent compensation trend was driven by comparison structure

**Origin:** project. **Status:** revised_interpretation. **Evidence:** exact-context regression and sensitivity.

**Question.** Does changing CDR1 or CDR2 systematically change CDR3 chemistry?

**Why.** Deduplication makes an exact outside-CDR3 match necessarily differ in CDR3, unlike nearby outside contexts.

**What was compared.** 8, 771, 259 singly study-linked domains; 14 chemistry/length tests. Detailed framework/species-matched pairs checked after excluding near-CDR3 components.

**Result.** Full-catalogue minimum q=.693. Initial dissimilarity slopes −3.03/−2.91 pp per 10 pp other-loop difference shrink to−0.53(q=.418)/−0.28(q=.846) after component exclusion. No reliable general compensation.

**Boundary.** Near-CDR3 components are not known clones, and their exclusion may also remove genuine signal. This revises the naive trend, not proof of biological independence.

**Model scene.** Use 5IMM_B; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Before/after slope plot with a highlighted deduplication explanation. Distinguish sensitivity subset from all-domain chemistry tests.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Focus on matched molecular perturbations and selected contact networks.

**Sources:** [report.md](sources/analysis/identical_framework_cdr3/results/report.md)

## E13 — Some matched frameworks preserve loop geometry despite sequence changes

**Origin:** project. **Status:** completed_descriptive. **Evidence:** experimental pair geometry.

**Question.** Can similar contact patterns persist with quite different CDR3 sequences?

**Why.** The observed repertoire does not identify which changes actually preserve shape.

**What was compared.** 28 equal-length exact-framework experimental pairs with known publications across 12 frameworks.

**Result.** All 28 CDR3 Cα RMSDs<1.39 Å; median contact-fingerprint overlap 83.4%. 5IMM/9EZU:18-aa loops, 7CDR3 differences, RMSD0.866 Å and contact overlap 68.2%.

**Boundary.** Related/engineered constructs and selection limit independence. 9EZU is engineered and Nb 119-related. Its CDR2 has 4 positional substitutions but unit-cost optimal edit distance 5: specify the metric.

**Model scene.** Use 5IMM_B, 9EZU_B, 6DBA_A, 6U14_B; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Pair dots: loop RMSD versus contact overlap, with engineered provenance badge; do not claim all experimental VHHs tolerate these changes.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Replace multi-change examples with a controlled two-site cycle.

**Sources:** [report.md](sources/analysis/identical_framework_cdr3/results/report.md), [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## E14 — Older predictors looked better on exposed structures

**Origin:** project. **Status:** completed_benchmark. **Evidence:** prediction benchmark and training-overlap audit.

**Question.** Can NBB2/IgFold reliably label our new loops?

**Why.** A benchmark can look excellent if close training relatives are included.

**What was compared.** 157 fixed sequences; 43 experimental references and 114 unmeasured repertoire sequences; 4 native members per predictor. Nine references have no close hit detected in the audited pools.

**Result.** All 43 median CDR3 Cα RMSD: NBB2 .57 Å, IgFold 2.03. Screened 9:5.46 and 7.32 Å; each only 2/9 within 2 Å. No reliable framework-weighted winner. Repertoire midpoint categories agree 85/114, but shape-cluster agreement is weak.

**Boundary.** No-close-hit is not proven unseen. Nine cases span five exact frameworks. Coarse category accuracy 7/9 or 8/9 compares with a 7/9 majority baseline. Contact metrics used common backbone/Cβ because native IgFold lacks full sidechains.

**Model scene.** Use 7TJC_A_observed_VHH, 7TJC_A_IgFold_sequence, 7TJC_A_NBB2_sequence; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Expose the change in cohort before showing error medians; separate all 43 and screened 9, no universal model ranking.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Keep predicted shape buckets exploratory and audit each new model separately.

**Sources:** [report.md](sources/analysis/independent_structure_validation/results/report.md)

## E15 — Supplying the rest of the structure did not solve difficult loops

**Origin:** project. **Status:** not_supported. **Evidence:** masked-template reconstruction benchmark.

**Question.** Can we predict only CDR3 by giving the model the actual surrounding coordinates?

**Why.** The scaffold may supply important constraints without needing a new full-domain solution.

**What was compared.** 43 references, 86 own/cross template conditions, 4 IgFold members each. All CDR3 atoms removed from templates; loop sequence remains supplied. Primary 9 screened cases.

**Result.** Mean Cα error 5.92 Å sequence-only→5.75 own→5.98 cross; same 2/9 within 2 Å. Own framework-weighted paired change−.161 Å [−.750,+.376]. Median outside drift≈.44 Å: templates are soft guidance.

**Boundary.** Not a dedicated missing-loop neural model and not evidence that surroundings do not matter biologically. Own context is deliberately optimistic. No speed-up was established.

**Model scene.** Use 7TJC_A_observed_VHH, 7TJC_A_IgFold_sequence, 7TJC_A_IgFold_own, 7TJC_A_IgFold_cross; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Nine paired error lines, labeled input conditions; show actual supplied/masked segments. Mean and median are different summaries.

**Motion.** Hide CDR3 coordinates in the input illustration, then reveal the actual prediction overlay. Never show the native loop influencing selection.

**Next decision.** Try explicitly sampled, complete-scaffold reconstruction only after a stronger benchmark.

**Sources:** [report.md](sources/analysis/scaffold_conditioned_cdr3/results/report.md)

## E16 — Local physical refinement had many invalid outputs

**Origin:** project. **Status:** not_supported. **Evidence:** bounded minimization diagnostic.

**Question.** Does fixing or locally relaxing the scaffold rescue a grafted predicted loop?

**Why.** Poor geometry can be introduced by grafting even when backbone placement seems plausible.

**What was compared.** Nine targets; 72 canonical-disulfide fixed/local refinements plus 16 extra-bond settings; bounded minimization, not exhaustive sampling or molecular dynamics.

**Result.** 42/72 canonical runs pass geometry/residual-force screens. Extra-bond comparisons: only 2 pairs pass both settings, from one target. No general rescue established.

**Boundary.** Pass-only medians compare different survivors. Failed runs stay in denominators. A prescribed disulfide is an input assumption, not a predicted discovery.

**Model scene.** Use 9Y3I_F_observed_VHH, 9Y3I_F_IgFold_own; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Attempted→valid→valid-and-accurate funnel by setting, plus explicit failure reasons.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Repair missing outside geometry, use true loop sampling and reference-free selection before expanding.

**Sources:** [report.md](sources/analysis/scaffold_conditioned_cdr3/results/report.md)

## E17 — A new model needed a new exposure screen

**Origin:** project. **Status:** completed_audit. **Evidence:** model-specific provenance audit.

**Question.** Could the new NbForge comparison reuse the old nine screened targets?

**Why.** Training independence is model/checkpoint-specific.

**What was compared.** Screen new model pools, dates, exact sequences and CDR3 relatives before selecting cases.

**Result.** Old nine:8 exact sequences and 1~95% CDR3 match in the screened pre-weight-commit pool. New five: no≥80% H3 match in screened structural pools.

**Boundary.** NbForge/Boltz exact training and distillation membership remain incomplete; call these exposure-screened, not leak-free. A different PDB ID is not independence.

**Model scene.** Use 9VWQ_A_reference; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Per-case × per-model exposure matrix: exact / close / none detected / unknown; do not collapse unknown into clean.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Run the frozen five-case sequence-only benchmark and retain uncertainty.

**Sources:** [REPORT.md](sources/analysis/vhh_model_benchmark_20261128/results/REPORT.md), [REPORT.md](sources/analysis/cdr3_method_review_20261128/REPORT.md)

## E18 — Five-case benchmark: no universal winner, large loop errors remain

**Origin:** project. **Status:** completed_benchmark. **Evidence:** experimental-reference prediction comparison.

**Question.** How well do NbForge, Boltz-2 and Protenix reproduce CDR3?

**Why.** Detailed contacts require more than a plausible whole-domain cartoon.

**What was compared.** 5 new cases, 255 predictions:5 NbForge, 125 Boltz, 125 Protenix. Sequence-only; no native templates, contacts, bond restraints or antigen. Primary: H3 N/CA/C/O RMSD after framework backbone fit.

**Result.** Median RMSD3.64/4.70/2.85 Å;≤2 Å0/5, 1/5, 2/5; median contact F1 .67/.58/.81 respectively. Protenix lowest median here; 9Y7F top models all~11.10–12.29 Å despite framework errors<1 Å.

**Boundary.** Only 5 targets, not 255 independent experiments. New metrics/cohort differ from the NBB2/IgFold panel; no combined league table. Bound experimental state versus monomer input does not prove induced fit.

**Model scene.** Use 9Y7F_A_reference, 9Y7F_A_nbforge, 9Y7F_A_boltz, 9Y7F_A_protenix; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Five-case dot plot with per-model symbols; toggle matched overlay, CDR3-only error and contacts. Keep invalid chemistry warnings visible.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Expand independent cases and calibrate reference-free ranking before designer scoring.

**Sources:** [REPORT.md](sources/analysis/vhh_model_benchmark_20261128/results/REPORT.md)

## E19 — Sampling a good loop is different from selecting it

**Origin:** project. **Status:** completed_benchmark. **Evidence:** ranking diagnostic.

**Question.** Does the model choose the most accurate structure it generates?

**Why.** Best-against-reference accuracy is not available when the true structure is unknown.

**What was compared.** Boltz-2 ranked ensemble for 9VWQ; ranking frozen before reference comparison.

**Result.** Rank 1 has 5.14 Å H3 backbone RMSD; a sampled rank 19 loop has 0.77 Å. Oracle-best figures describe potential sampling, not deployable prediction accuracy.

**Boundary.** Do not substitute the rank 19 result for the primary rank 1 output. The supplied molecular pack includes top-ranked models; rank 19 is a chart-only diagnostic unless its actual coordinates are explicitly imported.

**Model scene.** Use 9VWQ_A_reference, 9VWQ_A_boltz; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** All 25 sample errors by native rank, mark rank 1 and rank 19 from all_sample_metrics.csv.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Calibrate a reference-free ranking method on independent cases.

**Sources:** [REPORT.md](sources/analysis/vhh_model_benchmark_20261128/results/REPORT.md)

## E20 — Disulfides and valid chemistry need their own scorecard

**Origin:** project. **Status:** completed_benchmark. **Evidence:** bond/contact/geometry diagnostic.

**Question.** Can a model get loop RMSD partly right but miss a bond or distort chemistry?

**Why.** Mechanistic interpretation requires actual partner geometry, not a nice ribbon.

**What was compared.** Three benchmark targets with an extra disulfide; peptide distances, clashes and coverage assessed on all outputs.

**Result.** NbForge and Protenix recover 3/3 extra pairs, Boltz 2/3. Boltz 9YZ8 C55–C109 SG distance 8.35 Å vs 2.24 observed. NbForge 9VWQ has 16 out-of-range peptide C–N distances; Protenix 9Y7F has a severe nonlocal clash.

**Boundary.** Distance alone is not full bond chemistry. Preserve invalid primary outputs with flags; do not silently repair or omit them. Reference bond status and intended restraints are different concepts.

**Model scene.** Use 9YZ8_B_reference, 9YZ8_B_boltz, 9YZ8_B_nbforge, 9YZ8_B_protenix, 9VWQ_A_nbforge; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** S–S distances by case/model with an explicitly defined geometric band; a separate geometry-pass matrix.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Require acceptable chemistry before detailed contact-based hypotheses.

**Sources:** [REPORT.md](sources/analysis/vhh_model_benchmark_20261128/results/REPORT.md)

## E21 — Flexibility scores describe assumptions, not measured motion

**Origin:** project. **Status:** completed_descriptive. **Evidence:** ITsFlexible classifier evaluation.

**Question.** Could a difficult loop have several plausible conformations?

**Why.** Coordinate error and flexibility are different questions.

**What was compared.** 40 scores:5 cases × experimental/top 3 predicted structures ×2 definitions, internal loop and anchors.

**Result.** Scores are available for both definitions and change with the structural input; they are separate classification outputs, not new coordinate ensembles.

**Boundary.** Single experimental conformers do not validate flexibility. Scores are not calibrated VHH probabilities; model disagreement is not a measured ensemble or population.

**Model scene.** Use 9Y7F_A_reference, 9Y7F_A_protenix; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Two aligned score plots, loop vs anchors; show model input and label “classifier score”, not percent flexible.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Validate against alternate conformers or solution measurements; do not excuse prediction errors as flexibility.

**Sources:** [REPORT.md](sources/analysis/vhh_model_benchmark_20261128/results/REPORT.md), [REPORT.md](sources/analysis/cdr3_method_review_20261128/REPORT.md)

## E22 — Longer loops contact positions 57 and 66 more often after controls

**Origin:** both. **Status:** supported_observational. **Evidence:** experimental-coordinate adjusted association.

**Question.** Does the recurring surface still relate to length after ancestry, study and residue identity are considered?

**Why.** Earlier heatmaps could combine inherited preferences, study composition and more contact opportunities in long loops.

**What was compared.** Nov 30:262 informative experimental domains; within-publication adjustment for species, masked V/J ties, mismatch and tested-site amino acid.76/78 active publications for 57/66.

**Result.** Per+4 CDR3 residues:57 any-contact +26.57 pp [12.71, 40.44], 66 +20.56 pp [6.65, 34.47]. Partner counts +.682 and+.715. All 6 contact endpoints pass BH across 13 designated tests; 4 probability/count endpoints pass BY. Normalized partner fractions narrowly miss BY.

**Boundary.** Retrospective association, not folding requirement, contact energy or a universal contacts-per-residue law. Only solved/selected structures; no independent replication. Related studies/molecules may remain.

**Model scene.** Use 5IMM_B, 9EZU_B, 7ON5_A; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Primary forest plot in percentage points per+4 aa; switch to count/fraction with separate units. Show descriptive length bins only as a different view.

**Motion.** Highlight 57 and 66, then their observed CDR3 partners. Grow chart effects, not the protein loop; do not morph one measured structure into a hypothetical length series.

**Next decision.** Use observed atom partners to design the 57–110 cycle.

**Sources:** [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## E23 — A base kink is not the same as a folded-back midpoint

**Origin:** both. **Status:** completed_descriptive. **Evidence:** experimental geometric classification.

**Question.** Are two frequently used architecture labels actually equivalent?

**Why.** Conflating them can manufacture stronger sequence rules.

**What was compared.** 516 near-CDR3 representatives with known publication and measurable angles; base geometry separated from central-window framework contact.

**Result.** Kinked base 327:208 contacting, 37 detached, 82 mixed. Extended base 127:10 contacting, 88 detached, 29 mixed. Other 62:25/14/23. Exceptions are retained.

**Boundary.** Base alpha/tau windows and midpoint±2 window answer different questions. Midpoint is 5 residues for odd lengths, 4 for even. Neither measures solution flexibility or folding independence.

**Model scene.** Show one close-up of IMGT115–118 base geometry and a separate central-loop spotlight. Select geometry labels from the supplied measurements; do not assign categories by eye.

**Supporting chart.** 3×3 count matrix or linked alluvial with real counts; use selected cases from experimental_geometry.csv for exceptions, not assumed exemplars.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Analyze topology/shape separately; strict matched topology tests remain insufficient.

**Sources:** [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## E24 — G52 remains a conditional lead, not a confirmed independent rule

**Origin:** both. **Status:** insufficient_support. **Evidence:** stricter controlled follow-up.

**Question.** Does G52 predict longer CDR3 after ancestry and study effects are handled conservatively?

**Why.** The initial strong screen needed reassessment under better ancestry and clustered uncertainty.

**What was compared.** 47, 611 informative rows, 7 programmes; primary provider V/J study/species strata, near-CDR3 redundancy control; CR1, full jackknife and sign-flip conservative inference.

**Result.** G52−L52 +1.743 aa [−.134,+3.621], un-gated p=.0635. Effective programme support 3.53 fails planned≥4 gate. Exact otherwise-identical framework variation only 4 sequences; also fixing CDR1/2 leaves 0 in this sample.

**Boundary.** Not a confirmed causal or ancestry-independent length rule. Missing exact-context overlap is a sample limitation. A residue swap cannot change an encoded CDR3 length.

**Model scene.** Use 2P45_B, 7ON5_A, 7NP9_C, 7UTG_A; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Current forest plot with shaded zero; separate historical and same-row control panels. Show 7 actual vs 3.53 effective information support without calling 3.53 donors.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Improve donor ancestry and test G/L compatibility across controlled loop backgrounds.

**Sources:** [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## E25 — Original DNA helps audit ancestry but does not settle G52

**Origin:** project. **Status:** insufficient_support. **Evidence:** target-masked nucleotide reassignment.

**Question.** Would ancestry inferred without the entire target codon change the conclusion?

**Why.** Protein-level ancestry can hide synonymous evidence and depend on the tested amino acid.

**What was compared.** 65, 480 original observations; 65, 464 translate exactly; 65, 365 pass paired coverage filters.73 pinned functional alpaca V alleles; whole target codon masked; provider J retained; repeated observations not independent.

**Result.** On the SAME44, 400 overlap rows: masked-nucleotide G52 effect+2.303 aa [−.055,+4.662] vs provider+1.531 [−.122,+3.185]. Both intervals include zero; effective support still inadequate.

**Boundary.** Reference-distance reassignment, not donor genotyping, IgBLAST, IgDiscover or novel-allele inference. Not all species have equally complete references.

**Model scene.** Use 2P45_B; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Two estimates on identical rows, then originalDNA→translation→masked-reference schematic. Keep observations/proteins distinct.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Use suitable donor-labelled repertoires and independent germline validation.

**Sources:** [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## E26 — The dramatic pooled cysteine switch was substantially confounded

**Origin:** project. **Status:** revised_interpretation. **Evidence:** species/selection audit and conditional tests.

**Question.** Does a CDR1 cysteine replace C55 as the alternative anchor?

**Why.** A striking pooled percentage can combine species differences and selected amino-acid states.

**What was compared.** FERG with CDR3 cysteine; compare noCDR1C vsCDR1C, first pooled then species-matching alpaca, then A/C-only selection.

**Result.** Pooled C55:90.6% vs 3.9%. Strict alpaca:95.0% vs 78.8%. Strict alpaca A/C-only:99.8% vs 99.6%. No adjusted designated cysteine test passes the independent-support/inference requirements.

**Boundary.** These frequencies condition on CDR3 cysteine; do not reverse them into P(CDR3C|C55). A/C selection changes the denominator. No confirmed universal anchor switch; no proof that extra bonds are irrelevant.

**Model scene.** Use 5IVN_A; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Three clearly labeled paired-bar panels with counts: pooled, alpaca allstates, alpaca A/Conly. Animate composition/filter changes without reusing a denominator.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Separate species, exact cysteine position and observed bond topology.

**Sources:** [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## E27 — “A cysteine in CDR1” hides different positions

**Origin:** project. **Status:** completed_descriptive. **Evidence:** position-specific species audit.

**Question.** Is every extra CDR1 cysteine a plausible equivalent anchor?

**Why.** Position 38 and a cysteine elsewhere in CDR1 occupy different geometries.

**What was compared.** Broad FERG/CDR3C subgroup; locate CDR1 cysteine rather than merely count it.

**Result.** Bactrian CDR1C sequences:9, 928/9, 977 includeC38; alpaca 72/298. Alpaca C55 prevalence 54.2% withC38 vs 86.7% with otherCDR1C. Some groups have odd total cysteine counts.

**Boundary.** Small selected subgroups and possible unpaired cysteines. Sequence presence and a predicted line do not establish a disulfide partner. Broad and strict alpaca denominators differ.

**Model scene.** Use 5IVN_A; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Position lollipop track on CDR1 plus species-wise counts, not one “CDR1C” checkbox.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Verify actual S–S connectivity in selected perturbations.

**Sources:** [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## E28 — Engineering provenance changes what the structure pair proves

**Origin:** project. **Status:** revised_interpretation. **Evidence:** provenance and exclusion sensitivity.

**Question.** Are 5IMM and 9EZU independent natural solutions?

**Why.** A compelling overlay can misleadingly look like evolutionary convergence.

**What was compared.** Publication/deposit audit; exclude all EvolveX publication structures, in addition to previously excluded 9G13.

**Result.** 9EZU is engineered and related to Nb 119. Removing the publication leaves the six length/contact slopes unchanged because these structures had no within-publication length contrast.

**Boundary.** Unchanged slopes do not certify every remaining construct natural or remove all engineering selection. Keep the pair as an engineering illustration.

**Model scene.** Use 5IMM_B, 9EZU_B; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** One explicit lineage/provenance arrow, plus before/after contact estimates. No two-independent-study badge.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Use one fixed parent for the new cycle and independent backgrounds later.

**Sources:** [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md), [report.md](sources/analysis/independent_structure_validation/results/report.md)

## E29 — The 57–110 network also touches antigen

**Origin:** project. **Status:** completed_descriptive. **Evidence:** new original-coordinate audit.

**Question.** Would a binding change isolate an internal folding interaction?

**Why.** The same residues may contact both the protein and its target.

**What was compared.** Archived 5IMK/L/M/O: identical Nb 119 sequence, human or mouse antigen complexes; actual atom contacts checked.

**Result.** R57–D110 distances 2.641, 2.947, 2.810, 2.771 Å. W58–D1102.88–2.93 Å. Both R57 andD110 also contact antigen in all four structures; human and mouse partners differ.

**Boundary.** Four crystal forms, one parent and one publication, not four biological replications. Bound structure does not prove an apo salt bridge. Distance is not energy; R→G changes flexibility as well as charge.

**Model scene.** Start on 5IMM R57 NE–D110 OD1 at 2.810 Å. Add W58 NE1–D110 OD1. Toggle actual antigen chainA (mouse for 5IMM/5IMO, human for 5IMK/5IML), keeping it pale; display nearest actual atom pairs from antigen_contact_audit.csv.

**Supporting chart.** Internal contact distance across four forms, then toggle antigen contacts. Show antigen author numbering separately from VHH IMGT.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Primary proposed pilot should be antigen-free thermal behavior; binding later cannot alone validate folding.

**Sources:** [EXPERIMENT_PLAN.md](sources/analysis/contact_cycle_57_110_20261130/EXPERIMENT_PLAN.md)

## E30 — Numbering and predictor definitions needed correction

**Origin:** project. **Status:** completed_audit. **Evidence:** literature/artifact interpretation audit.

**Question.** Are published residue numbers and prediction claims describing the same variables?

**Why.** A hidden-CDR3 predictor must not accidentally contain a CDR3 residue under another numbering scheme.

**What was compared.** Independent AntPack Kabat/IMGT mapping on 12 examples; reviewed literature artifact and NbFrame inputs.

**Result.** Kabat 94 maps toIMGT106 in all checked examples; AHo 107 maps toIMGT105 in the NbFrame audit. Both are inside our CDR3. “Germline is the best predictor” was not established by the artifact ranking.

**Boundary.** Example-set crosswalk, not a universal mapping of every insertion. Removing classifier features requires retraining, not zeroing at inference. Prior length baselines are historical context, not a new run.

**Model scene.** Use 5IMM_B; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Three aligned numbering tracks with inside-CDR3 boundary highlighted; small known/untested method list.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Keep full-sequence architecture prediction separate from hidden-loop length prediction.

**Sources:** [ARTIFACT_REVIEW.md](sources/analysis/germline_cdr3_review/ARTIFACT_REVIEW.md), [COHESIVE_RESEARCH_PLAN.md](sources/analysis/germline_cdr3_review/COHESIVE_RESEARCH_PLAN.md)

## E31 — Method review separated prediction, reconstruction and flexibility

**Origin:** project. **Status:** completed_review. **Evidence:** tool and literature review, not all methods run.

**Question.** Which tool actually answers which question?

**Why.** H3-OPT, ITsFlexible, NbForge and template models do different jobs.

**What was compared.** Reviewed primary papers/official implementations for NbForge, Boltz, Protenix, ITsFlexible, H3-OPT, GenKIC, Ibex, AlphaFlow, DiffAb, BioEmu 2 and ABlooper.

**Result.** NbForge/Boltz/Protenix proceeded to the five-case sequence benchmark; ITsFlexible supplied scores. H3-OPT/GenKIC/Ibex/AlphaFlow/DiffAb/BioEmu 2/NbFold were not new project benchmark runs.

**Boundary.** Capability review is not an accuracy ranking. H3-OPT has proprietary dependencies and pass-through/template branches; GenKIC is a future fixed-loop sampling option, not what our bounded minimizer did.

**Model scene.** Use 9VWQ_A_reference; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Task × model matrix with “reviewed”, “run”, “not yet tested”, and input requirements. Keep NbFold, NbFrame and NbForge distinct.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Evaluate future methods only on a defined audited task and panel.

**Sources:** [REPORT.md](sources/analysis/cdr3_method_review_20261128/REPORT.md), [COHESIVE_RESEARCH_PLAN.md](sources/analysis/germline_cdr3_review/COHESIVE_RESEARCH_PLAN.md), [REPORT.md](sources/analysis/vhh_model_benchmark_20261128/results/REPORT.md)

## P01 — Prepared: four variants to test 57–110 thermal interaction

**Origin:** project. **Status:** planned_not_run. **Evidence:** proposed wet-lab pilot; no assay results.

**Question.** Do two position changes interact in antigen-free thermal behavior?

**Why.** A fixed parent removes the many linked differences in the engineered structure pair.

**What was compared.** Nb 119 parent R57/D110; R57G; D110N; double.125 aa, CDR3 length 18, canonical cysteines unchanged. Request 3 independent expression/purification blocks×4 variants, 2 technical scans/preparation.

**Result.** Preparation and sequence/coordinate checks complete. No quote requested, lab disclosure, order or measurements. All Tm fields are missing. Latest stored account snapshot reports wetLabAccess=false.

**Boundary.** Three blocks are a feasibility/variance pilot, not powered confirmation. Tm interaction=T(G, N)−T(G, D)−T(R, N)+T(R, D), not foldingΔG or isolated salt-bridge energy. Technical scans do not increase independent n.

**Model scene.** Show mutant positions on the measured parent with a permanent “parent coordinates; mutant structures unknown” label. Do not fabricate G/N sidechain coordinates or a mutant ribbon.

**Supporting chart.** Four-state square with actual supplied sequences; empty result slots labelled “not measured”, never zero-height bars. Future block-wise interaction plot only after data import.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** If useful thermal interaction: confirm and measure reversible unfolding/structure. If binding-only: investigate antigen contacts. If wide interval: improve precision. If QC failure: retain as outcome.

**Sources:** [EXPERIMENT_PLAN.md](sources/analysis/contact_cycle_57_110_20261130/EXPERIMENT_PLAN.md)

## P02 — Prepared candidates: remove the observedC55–C110 bond

**Origin:** both. **Status:** planned_not_run. **Evidence:** proposed wet-lab perturbation.

**Question.** How much does a real extra disulfide contribute in one fixed background?

**Why.** Sequence-based anchor rules remained confounded; an observed bond is a concrete starting point.

**What was compared.** 5IVN parent, C55A, C110A, double; observed parent SG separation 2.054 Å.

**Result.** Exact candidate sequences prepared. No mutant structures, expression, topology mapping or assays generated.

**Boundary.** Singles deliberately leave one extra cysteine unpaired: mechanistic controls, not recommended designs. Shape, monomer recovery, refolding and stability must be measured separately.

**Model scene.** Use 5IVN_A; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Four-state bond-removal diagram with parent-measured vs mutant-unknown badges. No inferred rescue bars.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Verify pairing by nonreducing peptide mapping; measure stability/refolding/aggregation and selected structures.

**Sources:** [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## P03 — Prepared candidates: testG52/L52 compatibility across backgrounds

**Origin:** both. **Status:** planned_not_run. **Evidence:** proposed context-dependent intervention.

**Question.** Does residue 52 change compatibility with different loops?

**Why.** The observational length association lacks exact-background overlap.

**What was compared.** Parents 2P45-B(G52, 14 aa), 7ON5-A(G52, 20 aa), 7NP9-C(L52, 14 aa), 7UTG-A(L52, 11 aa), each with reciprocal 52 swap; a future factorial loop series is still needed.

**Result.** Eight parent/variant candidate entries prepared; none experimentally tested here.

**Boundary.** Different parents confound sequence with length. Swapping 52 does not lengthen the encoded CDR3. A true length-dependence experiment must cross controlled loop variants with residue states.

**Model scene.** Use 2P45_B, 7ON5_A, 7NP9_C, 7UTG_A; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.

**Supporting chart.** Background ×52 state matrix; length tags, unknown outcome cells. Separate planned factorial experiment from the currently supplied single swaps.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Improve ancestry evidence and choose controlled short/long loop variants before a causal length claim.

**Sources:** [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## P04 — Next: resolve donor ancestry and missing contrasts

**Origin:** project. **Status:** planned_not_run. **Evidence:** proposed annotation/validation study.

**Question.** Can independent donor-specific evidence resolve inherited states?

**Why.** Millions of sequences cannot replace within-background variation and independently supported ancestry.

**What was compared.** Suitable donor-labelled low-mutation repertoires; individualized inference with independent validation; retain ties and exact overlap checks.

**Result.** Not performed. Original target-masked DNA audit is complete, but is not this donor-genotype study.

**Boundary.** Do not relabel provider calls or reference-distance assignments as verified genotypes or known clones.

**Model scene.** Use the sequence/domain schematic; no measured structure exists for this population summary. Do not invent a representative fold.

**Supporting chart.** Decision gate: suitable donor metadata? independent allele evidence? within-stratum state overlap? If no, retain uncertainty.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Only then retest conditional length/architecture and held-out donor/study transfer.

**Sources:** [RESEARCH_AND_METHODS.md](sources/analysis/compatibility_followup_20261130/RESEARCH_AND_METHODS.md)

## P05 — Next: architecture-specific prediction with honest holdouts

**Origin:** project. **Status:** planned_not_run. **Evidence:** proposed predictive validation.

**Question.** Can architecture/topology organization improve prediction beyond a direct model?

**Why.** Simple global residue rules have not explained exact length or reliable loop geometry.

**What was compared.** Keep outside-CDR3-only length prediction separate from full-sequence geometry. Architecture gates for hidden-length prediction must be trained out-of-fold using only permitted inputs.

**Result.** Not executed. No new calibrated folding probability or designer score has been added.

**Boundary.** A gate derived from the same inputs adds no information in principle; benefit must be demonstrated on held-out programmes. True test geometry or full-CDR3 predictions would leak the answer.

**Model scene.** Use the sequence/domain schematic; no measured structure exists for this population summary. Do not invent a representative fold.

**Supporting chart.** Two model paths with identical allowed inputs → held-out MAE/calibration comparison; empty result panel until run.

**Motion.** Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.

**Next decision.** Use a stronger independent structure panel, valid chemistry and prospective measurements before rules affect design.

**Sources:** [COHESIVE_RESEARCH_PLAN.md](sources/analysis/germline_cdr3_review/COHESIVE_RESEARCH_PLAN.md), [REPORT.md](sources/analysis/vhh_model_benchmark_20261128/results/REPORT.md)
