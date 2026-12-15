# Claude handoff — new experiments and the decision tree

Prepared **1 December 2026**. This extends the **27 November germline handoff** and the **25 November structure-explorer handoff**. It includes the subsequent literature/artifact review, sequence analyses, predictor audits, reconstruction tests, five-case model benchmark, November 30 compatibility follow-up, and first experimental-panel preparation.

The deliverable is an implementation brief and verified data/structure pack for Claude. It is **not an already implemented new artifact**. The supplied results are completed analyses unless explicitly labeled proposed. **No new wet-lab measurements have been performed.**

## Give Claude these files

Upload the ZIP together with your **current artifact source**. If Claude cannot extract a ZIP, upload these individually:

1. `CLAUDE_HANDOFF.md` — the exact visual and interaction instructions.
2. `FINDINGS_AND_STORYBOARDS.md` — every finding, test, limitation and visual scene.
3. `data/experiments.json` — structured experiment cards.
4. `data/evidence_graph.json` — clickable nodes, connections, conditional decisions and status colors.
5. `data/molecular_assets.json` — actual coordinates, IMGT maps, paired-overlay transformations and model benchmark outputs, embedded for portable use.
6. `data/chart_tables.json` — compact original result tables for charts.
7. `data/literature.json` and `data/proposed_variants.json` — source claims and exact untested candidates.

The full ZIP additionally contains original aggregate tables, SVG figures, reports and individual PDBs. The bulk sequence database, model weights, credentials and cloud job payloads are not included. `data/source_index.json` tells Claude where each source file belongs. If a referenced source is absent from the compact upload, use the supplied card summary and explicitly mark the detailed table as not loaded; never manufacture missing rows.

## Prompt to paste into Claude

Please extend my existing VHH artifact using this handoff. Read `CLAUDE_HANDOFF.md` first, then the findings and supplied JSON. Build two linked tabs: **Experiments** and **Why this experiment?**

The experiment view should be immediately understandable: an annotated real sequence at the top; a large rotatable molecular model with the tested regions highlighted; a short explanation of the question and why it mattered; a small chart showing what we compared and the result. Put detailed statistics and caveats in an expandable section, while retaining the key limitation beside the result.

The decision-tree tab should tell the scientific story. Color and label literature findings, project findings, findings supported by both, negative or revised hypotheses, insufficient evidence, and future experiments distinctly. Clicking any node should open its experiment in a **right-hand slide-in panel**, with the same molecular viewer, sequence and chart. Preserve my position in the tree when I close it. Keep real evidence edges separate from hypothetical future outcomes.

Use the supplied experimental and predicted coordinates, residue maps, chart tables and source links. Do not invent structures, assay results, confidence percentages, novelty claims or missing data. Start with the 57/66 contact finding, explain the G52 uncertainty and corrected cysteine interpretation, then expose the rest through the tree and experiment library. Include every card, including negative results and tests that could not be estimated. Build and test the artifact, including molecular loading and all tab/node interactions; do not stop at a design proposal. Do not launch analyses, paid predictions, lab requests or orders.

## What changed most

- **57/66 contact evidence strengthened**, while remaining observational.
- **G52 is an ancestry-sensitive lead**, not a confirmed independent length rule.
- **The pooled cysteine switch was substantially confounded** by species, position and selection.
- **Shared framework context explains part of the CDR3–CDR1/2 similarity**; no universal substitution or length-compensation rule emerged.
- **Predicted loop accuracy remains uneven**, including ranking, geometry and disulfide failures.
- **The first four-variant 57–110 panel is prepared only.** A new audit shows both sites also contact antigen, motivating antigen-free stability as the first proposed readout.

Use `CHANGELOG_AND_SCOPE.md` for precedence when an old artifact says something stronger. Use `VERIFICATION.json` for package checks; those checks do not establish that Claude's future app works.
