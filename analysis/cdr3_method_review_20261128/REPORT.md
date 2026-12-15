# Choosing tools for VHH CDR3 structure and flexibility

Research checked 28 November 2026. This is a method review and a proposed benchmark, not a new prediction run.

**Recommendation:** benchmark NbForge as the next VHH specialist; use Boltz-2 for the supplied-scaffold sampling experiment; add ITsFlexible as a separate flexibility assessment. If exact preservation of every outside-CDR3 coordinate is essential, use a carefully configured Rosetta GenKIC protocol. H3-OPT deserves a comparison, but its dependencies and limited direct evidence for rescuing difficult VHH loops make it a second-stage choice.

This recommendation concerns suitability for our questions. We have not established which new method is most accurate on our VHHs.

## What we actually need to predict

There are four different tasks:

| Task | Desired answer | Best candidates to test |
|---|---|---|
| Predict an existing VHH | Where does this unchanged sequence place CDR3? | NbForge; an audited Protenix checkpoint; Ibex for bound/unbound sensitivity |
| Reconstruct CDR3 on supplied surroundings | What loop conformations fit this framework plus CDR1/2? | Boltz-2 with a masked template; GenKIC for strictly fixed surroundings; DiffAb as an exploratory implementation |
| Assess flexibility | Is one dominant loop shape plausible, or should we expect several? | ITsFlexible |
| Generate an ensemble | Which substantially different, chemically plausible conformations can be sampled? | Boltz-2; AlphaFlow; GenKIC; later BioEmu2 if justified |

Designing a new CDR3 sequence is a fifth task. A design model's ability to invent a compatible sequence does not establish accuracy for the existing sequence we want to explain.

## Method comparison

| Method | Existing sequence preserved? | Supplied scaffold | Main reason to consider it | Main limitation for this project |
|---|---|---|---|---|
| **NbForge** | Yes | Sequence input in the checked interface | VHH-specific architecture and disulfide emphasis | Its framework priors can make association discovery circular |
| **Boltz-2** | Yes | Explicit templates and restraint potentials | Practical, controllable sampling with all-atom outputs | Templates restrain motion; they do not guarantee an exact freeze |
| **Rosetta GenKIC** | Yes, with design disabled | Explicit loop; outside coordinates can remain fixed | Loop closure and covalent topology; complementary assumptions | Requires protocol construction and substantial sampling; ranking is difficult |
| **H3-OPT** | Yes | Refines an initial AF2 model | Directly targets H3 improvement | Schrödinger-dependent pipeline; not a documented missing-loop-only interface |
| **ITsFlexible** | Reads a sequence/structure | Reads the surrounding structural context | Separates flexibility assessment from coordinate prediction | Returns a classification score, not new coordinates |
| **Ibex** | Yes | Full-domain sequence prediction | Explicit apo/holo conditioning; VHH support | An apo/holo switch is not antigen-specific docking or a measured ensemble |
| **Protenix** | Yes | Upstream templates; checked wrapper searches PDB | General all-atom comparator with an older-cutoff checkpoint available | Exact model and template provenance matter; no custom-scaffold upload found in that wrapper |
| **AlphaFlow** | Yes | Full-chain ensemble in the checked wrapper | Published evidence of sampling difficult antibody H3 conformations | Finding a good sample is different from selecting it without the answer |
| **DiffAb** | Yes in structure-only sampling mode | Masked loop with structural context | Its code explicitly supports unchanged-sequence sampling | VHH compatibility, side-chain completion and disulfides require validation |
| **BioEmu2** | Yes | Conditioning/steering; exact loop-only behavior unverified | New general ensemble and dynamics capabilities | VHH-specific accuracy remains unestablished in this review; Linux/NVIDIA setup |
| **ABlooper** | Yes | Existing antibody model | Fast loop reconstruction baseline | Published interface explicitly expects heavy and light chains |

The rows above are capability judgments, not a numeric accuracy ranking. Evidence and source links follow.

## H3-OPT: relevant, but inspect the evidence behind the headline

Its reported mean H3 Cα RMSD is 2.24 Å on 131 targets, including only 12 nanobodies. Three subsequently solved anti-VEGF nanobody structures share one 17-residue CDR3. All three passed the confidence gate and retained the original AF2 loop. They therefore do not directly demonstrate learned refinement rescuing three different difficult VHH loops. The paper's Results and Methods also describe different clustering thresholds; the released split needs inspection rather than assuming a clean H3-specific split. [Paper, including Methods and review history](https://pmc.ncbi.nlm.nih.gov/articles/PMC11208048/).

The published workflow can retain an AF2 prediction, graft an identical-sequence loop template, or apply learned refinement. Its README specifies Schrödinger for selection/refinement, and preprocessing also imports Schrödinger. The refinement code freezes atoms outside H3; the learned output first supplies H3 Cα coordinates. This is closer to our task than a generic whole-protein predictor, but it still needs an initial loop and all-atom reconstruction. [Repository](https://github.com/chenhd21/H3-OPT), [preprocessing](https://github.com/chenhd21/H3-OPT/blob/main/code/data_prep.py), [refinement code](https://github.com/chenhd21/H3-OPT/blob/main/code/module/utils.py).

**Our test should separate AF2 pass-through, template grafting and learned refinement.** Otherwise a good pipeline result could be incorrectly credited to loop optimization. Removing its template branch or replacing Schrödinger would create a modified method that must be labelled and validated separately. I would not make it our first deployment dependency.

## ITsFlexible: useful for a different question

ITsFlexible classifies structural loop motifs as rigid or flexible. It was trained on general protein loops and evaluated on antibody/TCR CDR3s with an 80% loop-sequence overlap filter. Two of three prospective antibody cryo-EM cases supported its predictions. Labels combine bound and unbound observations, so the output is not specifically an unbound VHH mobility measurement. [Paper](https://www.nature.com/articles/s42256-025-01131-6).

The software accepts experimental or predicted structures and supports macOS CPU inference. Its `loop` and `anchors` predictors use different alignment-based definitions of flexibility. Their recommended residue windows and score thresholds differ substantially; neither should be treated as a universally calibrated VHH probability. [Official implementation and thresholds](https://github.com/oxpig/ITsFlexible).

For our study, score several independently generated, chemically valid structures per sequence. Agreement would increase confidence in using the classification to prioritize experiments. Disagreement would identify dependence on the assumed input structure. Do not discard a poor prediction as “really flexible” simply because the classifier says flexible, and do not interpret model disagreement as a measured motion.

## NbForge: the most relevant new specialist candidate

The 2026 preprint targets VHH loop placement and noncanonical disulfides. On its 47-target benchmark, median framework-aligned H3 backbone RMSD was 2.95 Å, versus 3.45 for NBB2, 2.95 for AF3 and 3.39 for Boltz-1. It did not establish superiority over AF3 or Boltz-1. Its self-distillation filters favor agreement with framework-derived architecture priors. [Preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC13119344/), [official code](https://gitlab.doc.ic.ac.uk/sormanni-lab/nbforge).

**Our interpretation:** this is a strong reason to test prediction accuracy, but a reason to be cautious about biological inference. If a framework feature helps determine a model's expected architecture, rediscovering that association in its predictions is not independent confirmation. Use experimental structures to test the association; use predictions to select decisive cases. Its definition of “kinked” includes framework contact and must not be conflated with a local C-terminal base kink.

The checked Tamarind interface takes one VHH sequence, up to 150 residues, and optionally skips minimization. It returns coordinates, confidence and NbFrame scores. It does not expose a supplied-scaffold input or a diverse-loop sampling control. Local installation and checkpoint/data-file retrieval remain to be tested.

## Supplied-scaffold reconstruction: Boltz-2 versus GenKIC

Boltz-2 accepts structural templates and optional potentials that limit departure from a template by a specified distance. It also accepts contact and covalent-bond information. Those capabilities make it a practical candidate for masked-scaffold reconstruction, subject to verifying how missing-loop atoms and residue mappings are encoded. [Official template documentation](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md).

GenKIC changes a defined loop while leaving other residues in place, unless additional movers deliberately alter them. It supports closure through covalent links including disulfides. It needs a constructed loop and declared bonds; it does not automatically invent missing residues or bond topology. [GenKIC documentation](https://docs.rosettacommons.org/docs/latest/scripting_documentation/RosettaScripts/composite_protocols/generalized_kic/GeneralizedKIC), [disulfide tutorial](https://docs.rosettacommons.org/demos/latest/tutorials/GeneralizedKIC/generalized_kinematic_closure_4).

For us, these are complementary experiments. Boltz supplies a learned structural prior; GenKIC allows a strict geometrical constraint and a physics/statistics-based score. GenKIC still has empirical priors and sampling bias. It is not guaranteed to be more accurate, and it is not assumption-free.

The previous bounded energy-minimization experiment did not perform this kind of broad loop search. Repairing incomplete outside-loop geometry is necessary before either approach; forcing an imperfect scaffold to remain fixed can manufacture failures.

## Other approaches worth retaining

**Ibex:** the published model distinguishes apo and holo states, and the official implementation explicitly supports nanobodies without a light chain. This makes it an informative sensitivity comparison for antigen-bound experimental references. The repository provides an ensemble option and describes noncommercial research weights; ESM-C has separate terms. It remains a full-domain predictor rather than a fixed-scaffold reconstruction tool. [Paper](https://doi.org/10.1080/19420862.2025.2602217), [implementation](https://github.com/prescient-design/ibex).

**Protenix:** select the checkpoint explicitly. The official table lists a 2021-09-30 cutoff for `protenix_base_default_v1.0.0` and `protenix-v2`, but 2025-06-30 for `protenix_base_20250630_v1.0.0`. The README specifically marks v2 weights proprietary despite its general open-source wording. For reproducible comparison, I favor the older-cutoff open v1 checkpoint first. Improved antibody–antigen docking does not itself establish better VHH CDR3 coordinates. [Model table and release notes](https://github.com/bytedance/Protenix), [supported configurations](https://github.com/bytedance/Protenix/blob/main/docs/supported_models.md).

**AlphaFlow:** an antibody study generated 1,000 samples for each of 17 difficult cases and found a loop below 3 Å in every ensemble. These are best-against-reference results, not automatic top-ranked accuracy. The authors propose VHH extension rather than demonstrate a dedicated VHH benchmark. That study also found the then-current BioEmu unsuccessful on its difficult H3 subset. [Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12279294/).

**BioEmu2:** the newer release supports general biomolecular ensembles, contacts and steering. The current README requires Linux and NVIDIA GPUs. This is a later exploratory option; the negative result for older BioEmu is not a test of BioEmu2, and general ensemble performance is not VHH-specific validation. [Current implementation](https://github.com/microsoft/bioemu2).

**DiffAb:** inspected code has `sample_structure=true` and `sample_sequence=false`, and initializes the generated region independently during full sampling. This is a real fixed-sequence route, not merely a redesign label. Still, we must establish heavy-chain-only operation, correct context masking and final all-atom chemistry. Avoid its partial-noising optimization mode on a native reference loop: that would give away part of the answer. The official repository is archived. [Model interface](https://github.com/luost26/diffab/blob/main/diffab/models/diffab.py), [sampling implementation](https://github.com/luost26/diffab/blob/main/diffab/modules/diffusion/dpm_full.py), [repository](https://github.com/luost26/diffab).

**ABlooper:** the official class requires heavy and light chains. It is a useful historical loop-modeling reference, but would require adaptation for our VHHs. Do not add an artificial light chain to make a nanobody benchmark appear supported. [Implementation](https://github.com/oxpig/ABlooper/blob/master/ABlooper/ABlooper.py).

## Training overlap: what changes for our current panel

Our existing nine “no close hit detected” cases were screened against the IgFold/NBB2 resources available to us. That label does not transfer to any new model. They also represent only five exact framework groups.

Boltz-2 reports experimental PDB training before 2023-06-01, plus simulation and distilled training data. [Training description](https://jeremywohlwend.com/assets/boltz2.pdf).

Using the release dates already recorded locally:

| Model/checkpoint | Cases released after its stated PDB cutoff | Interpretation |
|---|---:|---|
| Protenix default v1 / listed v2 cutoff, 2021-09-30 | 9/9 | Pass a date screen only |
| Boltz-2, 2023-06-01 | 8/9 | 7TJC predates the cutoff and is potentially exposed |
| Protenix applied v1, 2025-06-30 | 6/9 | 7TJC, 8U3S and 9EN2 predate the cutoff |
| H3-OPT, NbForge, Ibex, ITsFlexible | Not assigned here | Need model-specific split/checkpoint inspection |

`training_date_screen.csv` contains each case. These are not claims of actual inclusion or exclusion from training. Homologous loops, alternative PDB entries, pretraining and distilled structures remain relevant.

A defensible audit should preserve separate fields for:

1. Exact PDB/sequence exposure, including aliases and alternative structures of the same antibody.
2. CDR3 similarity, with length-matched identity/edit distance and related clone membership.
3. Framework/germline familiarity. Familiar framework plus novel CDR3 is a useful practical test, not automatically leakage.
4. Study and antigen overlap.
5. Distillation teachers, sequence pretraining and accessible training manifests.
6. Inference-time template/MSA retrieval and their frozen versions.

Use a common eligible intersection for paired model comparisons, with each model's larger eligible panel reported separately. Call unavailable provenance “unknown,” not “clean.” Freeze the final benchmark before tuning methods; for the strongest evidence, freeze predictions before collecting new experimental structures.

## Proposed next benchmark

**First, confirm interfaces and provenance.** Obtain exact model/checkpoint identifiers and split lists. Repair supplied scaffolds without using the withheld target loop. Verify numbering, insertion codes, sequence integrity and masking of all CDR3 atoms. Preserve canonical-only and experimentally known extra-disulfide conditions separately. A supplied extra bond is a conditioning assumption, not a recovered prediction.

**Then run a small feasibility panel.** Use NbForge as the primary new specialist, Boltz-2 for conditional reconstruction, and the explicitly selected older-cutoff Protenix v1 as the general comparator. Score valid outputs with ITsFlexible. Preserve IgFold/NBB2 baselines. Do not submit a large campaign until the masked-template checks pass. Use GenKIC on the most informative constrained-loop cases if exact fixed surroundings are needed; H3-OPT, Ibex and AlphaFlow are conditional follow-ups.

**Separate three input questions.** Sequence-only tests prediction from scratch. Own scaffold with CDR3 removed tests reconstruction given unusually good surrounding coordinates. A different sequence's compatible scaffold tests the realistic grafting question. Report these separately; success in the second is not success in the first or third.

**Freeze sampling and selection rules.** For stochastic models, start with a prespecified modest budget such as 25 samples per case and retain all outputs. Report performance versus sample count and compute cost, not just one pooled number. Deterministic specialist models do not acquire 25 independent samples by repeating identical inference. Select top-ranked outputs without viewing the reference; best-of-all-samples is an explicitly labelled diagnostic ceiling.

**Measure the outcomes that matter.** Primary coordinate endpoint: H3 backbone RMSD after framework alignment, with Cα RMSD retained for comparison to older results. Also measure loop-only RMSD, contacts to framework/CDR1/CDR2, first/last-three-residue contacts, side-chain geometry, backbone hydrogen-bond geometry, disulfide pairing/geometry, clashes, chain continuity and outside-loop drift. Repeat distance-contact summaries at 4.0, 4.5 and 5.0 Å. Keep global loop reach/contact architecture separate from the local H3 base kink. Include invalid outputs in failure rates.

**Do not turn predicted ensembles directly into biological frequencies.** Twenty out of 25 generated structures in one class does not establish an 80% solution population. Distinct models share training ancestry, and sampling frequencies can reflect the algorithm. Reference-free ranking and valid chemistry must succeed before confidence scores become designer inputs.

**Increase the independent evidence.** Treat the current nine-case/five-framework panel as a pilot. Expand across independent studies, clone groups, loop lengths, germlines, scaffold families and cysteine arrangements. Report clustered uncertainty and leave-study/clone-group-out sensitivity rather than treating every structure or model sample as independent. Determine the final sample size from pilot paired differences and group structure, not an arbitrary number of PDB chains.

**Validate decisive hypotheses experimentally.** A contact or folded-back/extended claim needs structural evidence, preferably with more than one condition when flexibility is central. Solution NMR can be especially informative for motions; crystal/cryo-EM structures provide condition-specific geometry. Expression, melting temperature and binding assays test different outcomes and cannot by themselves prove a particular CDR3 contact. Choose matched variants where predictions disagree about a mechanistic feature, not only cases with visually appealing consensus.

## Practical availability checked this session

The live Tamarind catalog returned NbForge, ITsFlexible, Boltz-2, Protenix and AlphaFlow. No matching entries were returned for H3-OPT, Ibex or DiffAb. This is a catalog observation, not proof that custom deployment is impossible. Schemas were inspected; no jobs were submitted and no cost estimate was established.

The saved interface snapshot documents the controls available today. Local installation of the new methods has not been attempted. H3-OPT's proprietary dependency, BioEmu2's Linux/GPU requirements and unresolved model-specific overlap are concrete considerations before committing substantial computation.

Local baseline sources: `analysis/scaffold_conditioned_cdr3/results/summary.json` and `analysis/independent_structure_validation/results/calibration_audited.csv`. The existing scaffold-conditioned report remains unchanged.
