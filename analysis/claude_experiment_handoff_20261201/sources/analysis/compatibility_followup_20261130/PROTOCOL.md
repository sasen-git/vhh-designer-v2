# Three-lead compatibility follow-up — 30 November 2026

Written before the new outcome fits. This is targeted, retrospective follow-up of already explored data, not preregistration or independent replication. No prediction-derived coordinates enter the biological tests. No wet-lab experiment is claimed or ordered.

## 1. The IMGT57/66 contact surface

Reconstruct residue contacts from saved experimental atom-distance records. Exclude every 9G13 instance and require known publication provenance for the primary set. Recompute near-CDR3 representatives after exclusions, using equal-length connected components with at most one substitution per edge; select best resolution, then instance ID. This reduces sequence redundancy, not verified clones.

Primary estimands: change per four CDR3 residues in any-contact probability, partner count, and partners/CDR3-length at each of 57 and 66 (six tests). The fraction explicitly tests the opportunity-denominator explanation. Publication fixed effects; species, complete V/J nearest-reference tie sets with 57/66 withheld, reference mismatch counts, and the tested site's amino-acid identity as covariates. These are ancestry proxies, not genuine germline genotypes. Omit unavailable coordinates rather than treating them as absent contacts.

Sensitivity: all unique domains (known publications, no 9G13); no observed extra disulfide; confirmed canonical bond and complete sulfur coordinates with no extra/ambiguous bond; distance cutoffs 4 and 5 Å; exact publication × species × masked V/J strata; publication × exact framework strata. Report failure of overlap explicitly. Positive length slopes are not folding requirements or evidence that contacts cause stability. Preserve and describe the endpoint/interior split and contact chemistry. Reconstruct observed disulfide pairs separately.

Enumerate experimental pairs differing at 57 or 66, matched on length and increasingly strict surroundings; report sequence distances, study relationship, backbone differences, and contact identities. No pair is called a mutation experiment without experimental provenance. Select concrete structural hypotheses by observed contacts and diversity, not by small p values.

## 2. G52 versus L52

Use the existing deterministic sequence cohort and near-CDR3 representatives, exclude known CeVICA, and recover full sequences. Primary comparison uses consistent species-matching provider V/J calls, exact original study × species × V × J strata and candidate-masked framework mismatch covariates. Outcome is encoded CDR3 length. Provider labels are target-containing inferred calls, not independently validated ancestry.

Sensitivity: target-masked protein ancestry on the same provider-eligible cohort; provider/masked agreement; no equal-support alternate call; nucleotide V identity ≥90%; donor matching; exact framework except 52, then exact other CDRs; min-five-per-state overlap cells. Audit per-gene and per-programme effects, the contrary PRJDB13473 programme, reference residue at 52, and observed/reference discordance. A reference mismatch is not proven somatic mutation. Include available consistent D calls as a separately labelled sensitivity; do not imply D/J usage removes junctional trimming/insertion effects. Complete this without reusing the tested site as a masked ancestry feature.

## 3. Alternative cysteine arrangements

Use all target states in the broad sequence cohort, not the earlier A/C-selected sample. Focus on previously nominated FERG, FARG and FGRG (not a new exhaustive search). Binary outcome is C55 vs every other observed residue. Primary comparisons: CDR3 cysteine conditional on CDR1 cysteine, and CDR1 cysteine conditional on CDR3 cysteine, within exact study × species × provider V/J × CDR3 length. Require consistent species-matching provider calls and near-CDR3 representatives. Six tests. Report joint cell counts and informative studies; repeat with broader consistent provider calls and explicit A/C selection to expose ascertainment effects. Evaluate simultaneous versus alternative anchor presence without treating cysteine count as observed connectivity.

Use experimental sulfur geometry to enumerate actual CDR1–CDR3, C55–CDR3 and intra-CDR3 bonds, with complete-coordinate/ambiguity flags. Tabulate cysteine partner positions and contact surface by topology. Adjusted topology–architecture contrasts are secondary and require publication/ancestry/length overlap; lack of support is not equivalence.

## Inference and multiplicity

Fit within-stratum linear associations with numeric/categorical nuisance adjustment via Frisch–Waugh–Lovell residualization. For binary exposures retain strata containing both states; for continuous exposure require within-stratum variation. Report CR1 clustered uncertainty and a full delete-one-programme/publication jackknife, refitting nuisance adjustment. Use the larger standard error for t intervals and the larger of CR1 t, jackknife t, and null cluster-score sign-flip p values. Score sign flips assume independent symmetric programme errors and are not an exact randomized test. Jackknife sensitivities are not a substitute for real independent cohorts.

Require at least five exposure-informative clusters, effective cluster support ≥4, and at least eight residual degrees of freedom for inferential status. Failed support/identifiability tests enter corrections as p=1, not biological nulls. Correct all 13 designated tests jointly with BH and BY; separately show six-contact and six-cysteine families. No correction here erases the extensive prior selection/search. Sensitivity results cannot rescue a failed designated test.

For every result show study/stratum support, overlap retention, largest study weight, sign consistency and leave-one-study-out range. Keep all null/unsupported outputs. No causal inference from observational associations, no universal stability or exact-length prediction, no automatic designer updates.

## Tools and verification

Use existing version-recorded Python, NumPy/SciPy/Pandas/PyArrow, AntPack numbering and saved experimental coordinates; DuckDB only for joining existing inventory as needed. Independent explicit-dummy regression and statsmodels clustered covariance validate the new estimator on real and simulated inputs. Verify target masking, coordinate/sequence mapping, contact-distance reaggregation, deduplication, multiplicity and retained sample identities. Scientific figures exported as SVG/PNG; self-contained HTML report. The literal V/J allele sequences, raw nucleotide reassignment and donor genotypes are unavailable for some cohorts; record that rather than infer certainty.

Research comparisons: sequence-aware numbering; experimentally measured conformation/stability versus MD/inverse-folding predictions; joint mutation experiments and disulfide mapping; overlap/ancestry controls versus large flexible models. A method is selected for this dataset's identification and validation needs, not recency alone.
