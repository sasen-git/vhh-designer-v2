# Preregistered VHH structure pilot — 28 November 2026

Frozen before submitting predictions. This is a small diagnostic comparison on 15 experimental cases spanning 11 exact-framework groups: nine prior scaffold-conditioning cases plus six newer exposure-screened cases selected before inference. It is not a random or independent sample of VHH space. 9G13 is excluded. Pairs within a framework/study are not independent replicates.

## Audit first
Audit public PDB release dates (not deposition dates), Protenix's default-model training index, nearest domain/CDR3 sequences in public single-domain-heavy PDB pools, NbFrame's separate train/test splits, and ITsFlexible train/validation/test loop windows. Near match means normalized edit similarity >=0.80; full domain and CDR3 neighbors are searched independently. Record each match, source and hash. Unavailable folding manifests, distillation provenance and hosted weight hashes remain unresolved; no case is described as proven training-clean.

NbForge's 12 February 2026 public weight commit is a chronology bound, not a declared data cutoff. Its NbFrame prior has a public split, but that is not the folding training split. Boltz-2 PDB cutoff: 1 June 2023. Protenix base default v1.0.0: 30 September 2021. Keep exposed/uncertain cases visible as diagnostics and stratify comparisons; never infer generalization from pooled results alone.

## Inputs and models
All three predictors receive the same VHH sequence only. Experimental coordinates, native contacts, disulfide connectivity and antigens are withheld. No experimental template is used. This first comparison tests unconditioned prediction, not hard-fixed-scaffold loop rebuilding.

- NbForge: hosted available checkpoint; minimize enabled; one prediction per case.
- Boltz-2: code 2.2.1, public local-model route, MSA enabled, physical potentials enabled, 3 recycles, 5 seeds x 5 samples, initial seed 20261128, no affinity calculation.
- Protenix: explicit protenix_base_default_v1.0.0, 10 recycles, 5 seeds x 5 samples, initial seed 20261128, no template search or guidance, no interface scoring.

There are 45 prediction jobs and up to 765 structures. Samples are alternate predictions, not independent biological observations. Save original settings, normalized validation results, job names, logs and native confidence scores. The service estimates roughly 1 minute per NbForge case and 3 minutes per Boltz/Protenix case, excluding queue delays; estimates are not guarantees. No numeric cost estimate was supplied by the service. Each job has a two-hour runtime cap. Check outputs rather than assuming requested model/version/sample counts were honored.

## Endpoints
Primary: framework-aligned CDR3 backbone RMSD (N, CA, C, O), with CDR3 defined by IMGT 105–117 including insertion residues. Framework fit excludes all three CDRs. Also report CA RMSD, loop-only fitted RMSD and per-residue errors. A target's reference-blind top-confidence prediction is the primary model result. Best-of-samples by reference RMSD is explicitly an oracle diagnostic; it must never be presented as a deployable accuracy score.

Contacts: residue pairs between CDR3 and the remainder of the VHH, minimum common observed heavy-atom distance <=4.5 Å, excluding sequence neighbors separated by fewer than four residues. Report precision, recall, F1 and Jaccard, separately for framework/CDR1/CDR2 and first/last three CDR3 residues. Repeat at 4.0 and 5.0 Å for threshold sensitivity. Record atom coverage and use common observed atoms to avoid penalizing absent reference atoms as biological negatives. Score compatibility with the previous N/CA/C/O/CB-only metric separately if comparing old results.

Disulfides: canonical IMGT 23–104 and any additional experimentally observed cysteine SG pairs within 2.5 Å. Report predicted SG distance, CB–SG–SG angles and CB–SG–SG–CB torsion, native-pair recovery and nonnative close pairs. A short SG distance is a geometric proxy, not proof of a chemical bond. A distance-compatible prediction has SG separation 1.8–2.5 Å; angle/torsion remain continuous metrics. Missing atoms and ambiguous cysteine pairing must be explicit. Native connectivity is not supplied as an input restraint.

Geometry: exact query-sequence mapping, atom coverage, peptide C–N lengths (flag outside 1.15–1.55 Å), nonadjacent severe heavy-atom clashes (<1.5 Å), and complete H3 backbone. Retain failed models in denominators and report quality problems rather than silently excluding them.

## ITsFlexible
Run on the native reference and each model's top-ranked structure per case, using both loop and anchors predictors. Normalize chain H and sequential residue IDs with an explicit IMGT mapping. Loop window is IMGT 107–116; anchors window 105–118. Compare the resulting flexibility scores and sensitivity to input geometry. These scores do not provide new predicted structures, experimental flexibility measurements, or probabilities calibrated for VHHs. Single experimental conformers cannot validate flexibility.

## Analysis and visuals
Show exposure matrix, per-case RMSD, ranked versus oracle predictions, contact recovery matrices and disulfide geometry, plus flexibility scores in a separate panel. Group descriptively by the 11 framework families; report medians and paired differences with small-sample limitations. The six newer cases have <80% CDR3 edit similarity in the screened pools and NbFrame prior training and form the main generalization diagnostic. The original nine are a separate familiar-case panel. None has fully resolved exposure. No significance/winner claim from 15 partly related targets. Paired within-framework substitutions and the extra-disulfide pair are case studies, not causal mutation experiments. Contact agreement with an antigen-bound crystal is not necessarily apo-state accuracy. Display sequence/structure viewers if feasible without obscuring reproducibility.

## Change control
Save a SHA-256 hash of this protocol before inference. Amendments after prediction begins must be timestamped and justified, never silently replace the original selection or endpoints. A failed backend or incomplete output is reported with exact affected cases; any corrected rerun gets a distinct name and reason.

## Final pre-inference quota adjustment

The service rejected 15-job validation because the account has 10 total monthly cloud jobs. The user explicitly selected the five-case benchmark. Run only 9VWQ-A (H3 12), 9Y7F-A (14), 9YZ8-B (17), 9QTO-F (18), and 9QJR-F (23), all from the newer screened panel; three have extra disulfides. This supersedes the 15-case inference counts above. Audit results for all 15 remain available. Five Boltz-2 and five Protenix cloud jobs, with 25 samples each, plus five local NbForge predictions give up to 255 structures. ITsFlexible runs locally on top-ranked structures and native references (40 evaluations across two window definitions). Local code and weights are pinned and hashed. No predictions have been submitted at this point. Inference failures and local compatibility changes will be logged.
