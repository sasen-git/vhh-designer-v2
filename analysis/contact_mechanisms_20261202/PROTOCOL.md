# Which contacts drive the 57/66 length association?

Frozen 2 December 2026 before fitting this extension. This is a retrospective, exploratory decomposition of E22, not an independent replication or a preregistration. Prior composition counts were already inspected.

## Cohort and controls

Reuse the original observed-site cohort, publication IDs, near-CDR3 representative selection, masked V/J assignment proxies, species, site identity, masked V mismatch and J mismatch controls. Publication fixed effects and publication-clustered uncertainty remain unchanged. Only publications with within-publication CDR3 length variation identify the slope. Expected informative cohort: 262 domains / 96 publications at either site. No contact-based exclusions; observed noncontacts remain zero. Missing site coordinates were excluded by the original extraction; incomplete loop/sidechain coordinates are audited and a complete-heavy-atom sensitivity is reported separately. Germline proxies and near-clone filtering are imperfect controls, not proven elimination of lineage effects.

## Outcomes and primary family (36 tests)

At 4.5 Å minimum heavy-atom distance, split each site–CDR3-residue edge into the original mutually exclusive classes: neither charged, one charged, histidine involved, opposite charge, like charge. D/E negative, K/R positive, H separate; neither charged includes polar residues. For each class and site estimate (1) any class contact in percentage points, (2) distinct CDR3 partner count, (3) partners / full sequence CDR3 length ×100. Five classes × two sites × three outcomes = 30 tests. Add six direct neither-charged minus opposite-charge slope contrasts, on identical rows. Total 36 tests, BH and BY correction. Baseline all-contact fits reproduce E22 and are not new tests. Count and fraction slopes must sum to the baseline exactly; any-contact slopes need not sum.

## Inference and support

Use the existing linear within-publication estimator, full leave-publication-out jackknife, CR1 t-test and fixed-seed cluster-score sign flips. Conservative p is the maximum of the three; interval uses the larger CR1/jackknife SE. Retain existing gates: ≥5 exposure-active publications, effective exposure support ≥4, residual df ≥8, all deletion fits estimable. Add outcome support: at least five exposure-active publications with a positive event and five with within-publication outcome variation. For direct contrasts use nonzero events and contrast-outcome variation. Report raw ungated p and all gates, including when a coefficient exists but support is sparse. A gate failure receives p=1 for multiplicity accounting; this is not evidence of no effect. No outcome-support gate is used for baseline reproduction.

## Secondary analyses (separate disclosed families)

1. Directed closest-atom classes: outside backbone/CDR3 backbone; outside backbone/CDR3 sidechain; outside sidechain/CDR3 backbone; outside sidechain/CDR3 sidechain. 24 tests (4 × 2 × 3 outcomes). Nearest atoms do not measure total pair energy.
2. Putative ionic geometry: opposite-charge atoms ≤4 Å, two sites × three outcomes = six tests. Repeat at 3 and 3.5 Å as sensitivities only. Require charge-bearing atoms to be observable for eligible opposite-charge pairs; unavailable atoms are not zero.
3. Eligible-partner opportunity: primary count outcomes adjusted for the number of observed CDR3 residues eligible for that chemistry class, separated into first three / interior / last three positions. Ten tests. This conditions on loop composition and addresses a different estimand; length and opportunity may be collinear. Zeros in opportunity are retained. Counts are based on observed residues, and missing-residue counts are an additional covariate. No binary/fraction reruns are selected for better p values.
4. Site-state groups selected from prior composition: S57, R57, Y66, N66; all-contact and neither-charged partner counts (eight tests), plus four direct sequence-state × length interaction tests (two outcomes × two sites) comparing the selected identities. Never stratify on presence of a contact. Exact within-publication and control support may make these unidentifiable; report that rather than relax controls.

## Sensitivities and descriptive follow-up

Repeat chemistry count decomposition at 4 and 5 Å, without extra disulfides, with complete standard heavy atoms at the site and throughout CDR3, and with exact publication × species × masked-V × masked-J strata. These 50 tests form one sensitivity family, cannot rescue primary failures, and receive BH/BY adjustments. Describe first-three/interior/last-three contact locations and specific residue-pair recurrence without selecting additional inferential tests after seeing results.

## Experimental decision

Assess effect support, representativeness, independently resolved publication recurrence, actual atomic geometry, antigen contacts, experimental interpretability and ability to test length dependence. P01 is a fixed-length Nb119 contact-network cycle; it cannot by itself validate a length-dependent association. A common Y66 or S57 contact is not automatically an experimentally cleaner target. Recommend the best supported next intervention class and concrete candidate backgrounds, state what remains to select/test, and do not order assays or generate additional predictions.

## Deliverables and verification

Save per-domain outcomes (including zeros), coordinate audit, full estimates and support counts, multiplicity families, input hashes, reusable figures and an offline visual report. Verify original E22 reproduction, edge partition/count sums, 9G13 exclusion, noncontact retention, sequence/coordinate identity, and equivalent regression calculation for selected fits. All estimates remain observational structural associations, not folding energies or causal effects.
