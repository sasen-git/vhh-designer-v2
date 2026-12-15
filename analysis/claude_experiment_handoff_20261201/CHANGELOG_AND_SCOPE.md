# Scope and corrections since the previous handoff

The latest identifiable prior handoff is **`germline_tab_handoff/CLAUDE_GERMLINE_TAB_HANDOFF.md`, prepared27November2026**. The larger structure-explorer handoff is dated25November. This package includes the new work after the germline handoff, through the November30 experimental preparation, assembled on1December. It does not claim to discover a newer Claude-side revision that has not been supplied locally.

## Covered work

| Analysis | New content represented here |
|---|---|
| Germline/CDR3 literature and artifact review | Numbering corrections, distinction between inherited patterns and independent residue effects, architecture/subclass proposals and model-method review. |
| Germline batch1 | Assignment ambiguity audit;42/52/55/62/66/80 length tests; strict architecture overlap failures. |
| Fixed-length CDR3 neighbourhoods | Full-catalogue neighbour graph, within/cross-programme sequence-context similarity, negative substitution searches. |
| CDR3 coupling drivers | Framework-burden attenuation, held-out prediction, site conservation, position38 backbone contacts, length compensation and known metal-switch example. |
| Identical-framework analysis | Both requested matching hierarchies, exact-outside-CDR3 diversity, chemistry nulls, deduplication sensitivity, measured structural pairs. |
| Independent predictor validation | Synthetic9G13 exclusion, NBB2/IgFold supervision screening, accuracy/shape-bucket limitations and earlier proposed panel. |
| Scaffold-conditioned CDR3 | Own/cross templates, sequence controls, fixed/local minimization, missing-geometry failures and imposed-bond sensitivity. |
| New method review | Which tasks H3-OPT/ITsFlexible/NbForge and alternatives actually solve; reviewed versus executed methods. |
| Five-case benchmark | New model-specific exposure screen;255predictions;40ITsFlexible scores; RMSD, contact, bond, chemistry and ranking diagnostics. |
| Three-lead follow-up | Stronger57/66 contact inference; conservative G52 assessment; original-DNA controls; species/location correction to cysteine switch; base/midpoint distinction; engineering provenance. |
| First57–110 experiment preparation | Four exact variants, four-crystal contact audit, antigen confounding, independent-preparation plan, missing assay outcomes and pending status. |

Full original aggregate reports/tables accompany the cards. Very large tables are not duplicated. The dated sources contain more sensitivity tests than the guided path; preserve access through the evidence section rather than attempting to show every coefficient at once.

## Explicit revisions to old wording

| Older impression | Current interpretation |
|---|---|
| G52 is a strong independent rule. | G52 was the strongest initial screen but remains ancestry-sensitive with insufficient effective programme support under the latest test. |
| CDR1 cysteine switches off C55. | The pooled contrast mixes species, cysteine position and target-state selection. No adjusted universal switch is confirmed. |
| 5IMM and9EZU show independent natural convergence. |9EZU is engineered and related to Nb119; the geometry is real, but that independence claim is incorrect. |
| A stable contact implies a fixed amino acid. | Backbone participation permits shared contact locations with variable chemistry; it does not prove all substitutions are tolerated. |
| Closely matched CDR3 implies deterministic CDR1/2 compensation. | Shared context explains part of the association; controlled chemical/position searches did not yield a universal rule. |
| A loop structure bucket is sufficiently reliable for broad association mining. | Predictor disagreement, exposure and error remain too substantial to treat those buckets as measured truth. |
| Supplying the scaffold solves hard CDR3s. | The tested IgFold/template and bounded minimization workflows did not establish reliable rescue. This is not a verdict on every future loop-only method. |
| “No close training hit” from IgFold/NBB2 transfers to NbForge. | It does not. New models required a new audit and a new five-case panel. |
| Coarse midpoint classification is the same as a base kink. | These are separate measurements with substantial observed exceptions. |
| The first assay has started. | Only local preparation and structural audits are complete. No assay was ordered or measured. |

## Historical references versus new experiments

Literature nodes and historical model baselines are included to explain **why** the new tests were selected. They are not claimed as newly performed work. Published wet-lab studies remain labeled as other researchers' experiments. The17-reference germline alignment and older128hallmark/vernier analyses remain in the existing artifact; this delta does not replace their files or inflate their scope.

## Novelty and evidence

The broad length/contact, inherited-conformation and noncanonical-disulfide concepts have prior literature. The project's useful additions are controlled estimates, matching audits, specific contact/provenance checks and sharper perturbation candidates. None is currently certified as a completely novel causal mechanism. No new wet-lab results, no causal compensation rule and no calibrated designer folding score should appear in the updated artifact.

## Operational snapshots

The saved assay status is dated30November: no lab access, quote, sequence disclosure or order. The public$99/protein starting figure and four-protein$396 arithmetic floor are historical planning information, not a quote or accepted spend. No current service pricing or access check was performed while packaging this handoff. Keep costs out of the scientific result charts.
