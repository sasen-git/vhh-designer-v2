# Scaffold-conditioned CDR3 reconstruction — protocol and amendments

Authorized follow-up to the 157-sequence independent predictor audit. No sequence catalogue expansion, designer changes, cloud jobs or wet-lab submissions.

## Scope and endpoints

Use the same 43 experimental reference sequences. Primary interpretation is restricted to the nine targets with no close hit detected in either audited structure-supervision pool, spanning five exact framework groups. The other 34 are diagnostic controls. The unresolved pretraining/provenance caveats still apply. Synthetic 9G13 remains excluded.

Primary endpoint: CDR3 Cα RMSD after fitting all shared framework Cα atoms. Secondary: loop-only fitted RMSD (internal shape versus placement), backbone/Cβ contact overlap, coarse midpoint contact class, and movement of supplied outside coordinates. Use the same reference-free native winner for each IgFold condition. Report all four members; any best-by-reference score is explicitly an oracle diagnostic, not deployable accuracy.

## Template experiment

1. Sequence-only IgFold and NBB2: reuse the frozen existing predictions.
2. Own surroundings: supply experimental outside-CDR3 coordinates from the target structure, with all IMGT 105–117 coordinates and all insertion codes in that range removed. This is an optimistic reconstruction test, not held-out prediction; surrounding geometry already reflects the original loop and experimental state.
3. Other matched VHH: choose a different full sequence with exactly the same four-part framework; rank by summed CDR1/CDR2 edit distance, then outside-loop length differences, then prefer a different known publication, resolution and identifier. Never use donor CDR3 identity, geometry or model accuracy in selection. Remove the donor's entire CDR3 before mapping by IMGT. Report publication relationship, loop differences and mapped coverage. This is template-assisted reconstruction, not proof of independent biological replication.

Each target receives four IgFold models per template condition. Template input atom order is N, CA, C, CB. Missing/virtual CB follows IgFold's geometry convention; no target CDR3 coordinates, O-placement across its boundary, bonds, experimental distances or score labels enter inference. Mask all CDR3 residues explicitly by IMGT instead of relying on Chothia boundary assumptions. Cross-template substitutions use backbone-derived CB when needed; record missing outside positions. The inference process reads only sanitized template arrays, not complete experimental reference coordinates.

## Fixed versus local-relaxation experiment

On the nine primary targets only, take the native-ranked template-guided IgFold loop and the native-ranked sequence-only NBB2 loop. Align to the supplied outside framework, graft the loop into own or matched surroundings, rebuild side chains, then perform a bounded OpenMM local energy minimization under identical settings.

- Fixed: freeze all outside-CDR3 backbone atoms N/CA/C/O. Side chains can relax. This freezes the supplied backbone, not every atom of the scaffold.
- Local flexibility: retain fixed distant backbone atoms; allow backbone atoms of outside residues within 6 Å of the grafted predicted loop (plus the two sequence anchors) to move under 10 kcal/mol/Å² positional restraints. The neighbourhood is computed without the target's experimental CDR3 coordinates.

Use Amber ff14SB with OBC2 implicit solvent, no target-specific experimental contact restraints. Prespecify the conserved IMGT23–104 disulfide from sequence. For four-cysteine sequences where exactly two remaining cysteines include a CDR3 partner, run separate no-extra-bond and paired-extra-bond hypotheses; do not use experimental CDR3 coordinates to choose topology. The no-extra-bond run is the primary uniform setting; the paired setting is a labeled topology sensitivity. Missing side chains and hydrogens are generated from the target sequence. Record whether all outside backbone coordinates could be supplied; missing portions cannot be called fixed experimental surroundings. Keep the same native model winner; do not select by agreement with experiment or compare raw energies across different sequences as folding scores.

Local minimization: CPU, two threads per worker, force tolerance 10 kJ/mol/nm, maximum 1,500 iterations, no dynamical sampling. Canonical bond assignment and any hypothesized extra bond are included in the topology before hydrogen addition. Nearby outside-backbone restraints are 10 kcal/mol/Å². All distant outside-backbone atoms have zero mass, fixing them during minimization. If outside coordinates are missing, native predicted coordinates fill those positions and the incomplete experimental coverage remains explicit.

This is constrained refinement of predicted loops, not a new trained predictor, exhaustive conformational sampling, molecular dynamics, or a demonstration of thermodynamic folding. Check peptide bond closure, chirality, clashes, finite energies and actual fixed-atom movement; flag failures rather than retaining visually appealing invalid structures. If setup makes a case ineligible, retain that reason in the denominator.

## Analysis and safeguards

Freeze all selections before viewing new model results. No optimization of template choice or physical parameters against target loop RMSD. Retain exact arrays, masks, hashes, versions, rankings and every failure. Compare paired errors within target and give exact framework groups equal weight; bootstrap intervals are descriptive, especially with five groups. Stratify own versus cross templates, observed training-overlap tier and donor relationship. Experimental structures can be antigen-bound; no antigen or crystal neighbours are supplied.

Verify masked-coordinate invariance and numerical reproduction of a sequence-only control. Verify exact outside freezing in memory, with file-rounding tolerance separately. Interpret conditional gains as evidence that supplied context helps this reconstruction task; no improvement does not prove the absence of biological context dependence.

## Setup validation amendment (before full refinement batch)

The two-case setup check identified that rebuilding all CB atoms could start some centers with incorrect stereochemistry, and that an unconstrained proline could invert during minimization. Preserve native loop CB atoms, construct outside CB from the supplied N/CA/C geometry with the IgFold convention, and impose an L-Cα signed-volume lower-bound restraint (1 Å³, flat-bottom quadratic; 1e8 kJ/mol/nm6) on all nonglycine residues. This is a sequence/chemical constraint, not an experimental loop restraint. Report absolute final chirality; retain failed setup outputs separately. Setup version 3 is used for the full batch. Four independent workers with two CPU threads each are used; the force-field settings and 1,500-step cap are unchanged.

## Geometry-screen clarification during the batch

Before accepting refined structures, apply the stated peptide-closure screen to **every consecutive peptide C–N pair**, not only CDR3 and its anchors: 1.15–1.55 Å throughout the chain. The early outputs exposed discontinuities where missing outside coordinates had been filled by the prediction and then fixed. Keep the separate loop/anchor screen and the complete-chain screen in the results. Do not rerank or retune predictions against reference error; retain failed whole-chain reconstructions in the denominator. This amendment tightens acceptance and does not alter running trajectories, input coordinates, model selection or force-field parameters. Passing these basic screens is not a full MolProbity/Ramachandran/rotamer validation.

A completed minimizer call is not automatically an accepted result. Report a separate residual-force screen: movable-atom RMS force ≤10 kJ/mol/nm, matching the intended force tolerance numerically. Acceptance requires both this screen and the basic geometry screens; force failure is retained separately from geometric failure. The fixed iteration cap and trajectories remain unchanged.

## Document provenance

The target set, template-selection rule and masking inputs were fixed before template inference. This working protocol was subsequently amended during refinement setup and quality review, as described above; it is not a registered protocol. `inputs/cases.json` retains the earlier protocol SHA-256, but a byte-identical snapshot of that first document was not retained. The current amended protocol has a separate checksum in the final manifest. Frozen case selections, coordinate arrays, masks and native model outputs have their own verifiable records; do not describe the amended document's current bytes as the original frozen text.
