# Ancestry-controlled prioritization — 2026-11-22

Retrospective follow-up; all existing seven studies were inspected before this protocol. No fresh validation/FDR or functional mutation claim. Keep the active designer unchanged. Do not use future external validation studies for threshold tuning.

Partition the 174 supported rules into junction-linked outcomes (CDR3-end/FR4 rules, with exact reference matches explicitly distinguished from plausible inheritance) and framework outcomes. Analyze all framework rules and all 13 initial pair/CDR screens that passed their original two-study criteria. Retain the six previously examined charge-neighborhood interactions and other model-diagnostic higher-order leads as exploratory evidence; they never passed every original promotion criterion.

Recover full CDR3 and run provenance for the existing final seven-study representatives by joining original full-domain sequence hashes to the original CSVs. Exact hashes ensure that recorded region lengths reconstruct the complete sequence without re-numbering. Verify full-loop length, terminal motif and domain reconstruction. Record missing/ambiguous run recovery, and use recovered-only baselines for clone comparisons.

For each association, assign nearest functional alpaca V-reference groups on the same occupied framework columns, excluding all tested positions and any hallmark positions used in its condition. Never assign germline using the tested residue itself. CDRs are excluded. Retain tied reference sets. Assign J-reference groups from observed FR4 only (no CDR3 condition leakage); identical reference FR4s remain tied. These are amino-acid similarity proxies, not validated germline alleles or biological clones.

Estimate binary associations separately in each study. Display raw and within run × masked V × J-proxy effects, then additionally background-mismatch bins. For initial within-hallmark hypotheses include hallmark strata; do not condition on a hallmark state when it is the exposure/outcome. Require every 2×2 cell >=10, record coverage, and report inverse-variance weighted log odds ratios and subgroup heterogeneity. Different controls can change the population being compared.

Use one representative per connected component of equal-length CDR3 sequences differing by <=1 substitution within run × J-proxy groups, selecting minimum sequence hash without inspecting target states. This deliberately broad redundancy sensitivity merges across possible V labels; it can over-collapse convergent sequences. It is not biological clonotyping. No parallel sequence count is treated as independent donor count.

Rank potentially new binary associations by survival of the locked original effect direction under strict controls and near-CDR3 collapse: >=3 eligible studies, >=80% same direction, median directional OR >=1.5, >=1000 covered groups and >=5% coverage for each counted study. Show weak, reversed and underpowered tests rather than silently excluding them. Rank within surviving tier by minimum of the strict and clone-adjusted median directional log effects, then recurrence and support. No post-hoc power or probability-of-truth score. Compare higher-order effects separately in their own odds-modulation scale.

The UI should default to residual candidates, move direct/reference-compatible junction patterns to a separate inventory, show which controls were actually run, and never infer adjusted survival from an unadjusted rule's frequency or lift.

Terminology clarification, 22 November: “covered groups” above means covered representative rows at the relevant stage, not the number of adjustment strata. The numerical threshold remains 1,000. Study medians are computed on the log-OR scale.

Search current primary database sources. Prioritize OAS-nano/ENA with new studies and nucleotide/subject metadata; audit overlap before ingestion. Also evaluate curated sequence, structural and functional resources. Download only small public metadata/catalog files during this task; do not start bulk downloads, paid jobs or private-data uploads.
