# Germline tab handoff for Claude

This package specifies a new **Germline & ancestry** tab for the existing VHH artifact. It contains a detailed storyboard and real, verified data. Claude should build the visuals; no new visual implementation is supplied here.

## Give Claude these inputs

1. The current Claude artifact, or its current source.
2. `CLAUDE_GERMLINE_TAB_HANDOFF.md` — the complete scientific and implementation specification.
3. `germline_tab_data.json` — the portable, self-contained data for the required scenes.

Alternatively, provide `VHH_Germline_Tab_Handoff.zip` and ask Claude to extract it. If the interface cannot read ZIP files, attach the Markdown and JSON directly. Claude Code can read this folder locally. A hosted artifact cannot read your local paths; its implementation must embed or import the data.

## Short prompt to paste

Add a **Germline & ancestry** tab to my existing VHH artifact using the attached `CLAUDE_GERMLINE_TAB_HANDOFF.md` and `germline_tab_data.json`. Read the entire handoff before implementing. Build its twelve scenes, preserving the existing artifact's design and navigation. Keep the real representative sequence at the top, and use linked highlights, alignments, DNA-codon zooms and restrained animation to distinguish species, inherited V/D/J templates, FR/CDR regions, tetrad and vernier signatures.

Use the supplied exact seventeen-reference alignment and real sequence examples. Make the S61/S62 one-base ambiguity a central demonstration, with separate explanations of genomic-reference evidence and uncertain ancestry assignment. Explicitly distinguish the older twelve-position vernier set from the current seventeen-position set. Label inherited-reference facts, observed data, inferred calls and unresolved questions separately. Do not invent confidence percentages, structures, gene relationships or folding limits. Implement the tab and run the handoff's acceptance checks; do not stop at a mockup or plan.

## What is included

- A detailed twelve-scene brief, with specific visuals, controls, animation behavior, explanatory copy and twenty acceptance checks.
- The seventeen reference alignments, all 136 pairwise comparisons, exact tetrad/vernier/CDR annotations and source hashes.
- A real 123-aa worked example with nucleotide-level CDR3 alignment, including its uncertain D call and mixed D/J codon.
- Real examples of multiple tetrads under one inferred V call, multiple CDR3 lengths on identical outside-CDR3 amino acids, and source/reference species mismatch.
- The exact S61/S62 nucleotide comparison and original genomic record annotations.
- The selected-cohort assignment audit and methods explaining its limits.
- Preserved raw reference DNA, the two ENA records, a source registry and a manifest of file hashes.

The large sequence databases, raw sequencing reads, model weights and molecular structure collection are not duplicated. Existing structures can be reused if already available in the target artifact, but no molecular model is required for the core germline explanation.

## Scope

Prepared 27 November 2026. Reference alignment snapshot: 21 November 2026. Scientific source and cohort dates are recorded separately. No existing designer rules, prediction scores, association estimates or live Claude artifact were modified by preparing this package.
