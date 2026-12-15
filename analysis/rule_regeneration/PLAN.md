# Rule regeneration and general interaction discovery

2026-11-21. Review-only outputs; do not change the designer's active bundles.

## Controlled regeneration

Re-read all eight archived shards and re-number full amino-acid sequences with the same pinned AntPack version. Count four arms: original legacy inputs; the subset of legacy inputs meeting corrected QC; that identical subset with only the CDR3 conditions replaced; and the full corrected-QC population with updated numbering/family inference. The matched comparison isolates CDR3 annotation effects. Differences between full pipelines additionally include QC and numbering changes and will be labeled accordingly.

Use the historical single-position thresholds (5,000 valid condition observations, 250 residue support, 70% conditional frequency, 1.1 lift). Emit both all-framework and vernier subsets with a separate manifest. Reproduce the old permissive junction-triplet threshold for auditing; use the corrected requirement of at least 250 supporting triplets for candidate bundles. Do not confuse threshold changes with annotation changes. Preserve the seven-family schema and the designer's histidine-inclusive charge convention; document that this differs from the previous research matrix charge proxy.

Validate candidate rules in each known study using one exact-CDR3/tetrad/loop-length representative per study. These are not established biological lineages. Report support, contrasting states, frequency, baseline and effect separately; flag definitional cysteine and hallmark relationships. Use the original discovery/validation split for continuity, but explicitly acknowledge that these studies were inspected in the previous analysis. This is retrospective cross-study replication, not fresh external confirmation.

## New mathematical search

Review general statistical and information-theoretic methods, not only antibody methods: synergy/connected information, categorical log-linear interactions and Möbius contrasts, sparse interaction learning, model-X/conditional randomization, multi-environment replicability and sequential error control.

Search three- and four-variable interactions directly, including candidates without strong constituent pairs. Use a fixed discovery-only entropy/support selection of binary variables, retain separate study/tetrad contexts, and compare each candidate against a model containing all lower-order margins. Discovery selection is not evidence of replication. Test pure XOR/parity positive controls, independent null controls, and pairwise-only counterexamples. Separate distributional interactions from phenotype epistasis.

Use source-separated transfer and contrast signs as primary robustness evidence. Any post-inspection refinements are exploratory. No method guarantees valid biological error control without appropriate sampling/lineage assumptions, and no sequence association is a folding probability.

## Execution decisions and amendments

- Before the first rule-level study audit, implemented eligibility of 100 condition and 100 complement representatives, with at least 20 target observations; support tier requires ≥4 eligible studies, ≥80% positive directions, ≥3 nominal intervals above one, positive direction in both previously reserved studies, median frequency ≥0.7 and median lift ≥1.1. These are descriptive operational cutoffs, not a formal preregistration.
- The direct higher-order screen used 6,861 complete-case discovery representatives in FERG, 45 selected binary indicators for triples and the top 24 for quadruples. Shortlisted 80 of each order. Fixing the discovery alternatives preceded the new validation calculations, but the validation studies had been seen in earlier work.
- After inspecting capped results, expanded source checks to all available exact-proxy groups and removed proxies shared across studies symmetrically. Kept the same rule criteria and the same 160 mathematical hypotheses/alternatives. This increases coverage, not independence from earlier analysis.
- Follow-up of new rule gains conditions on hallmark tetrads. The strongest seven-study triple was further examined within FR2 53–55 motifs, then within those motifs plus exact CDR1 lengths. These refinements are explicitly post-inspection exploration.
- Final QC found 1,296 corrected-completeness records with empty annotated CDR3, including 26 records in the initially matched comparison. Excluded these in the final regeneration and source audit, preserving the initial caches separately. This is a measurement/QC correction, not a threshold relaxation to obtain discoveries.
