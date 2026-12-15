# VHH structure explorer — Claude handoff

This package prepares the material for Claude to build the requested interactive artifact. It already contains real molecular structures and desktop PyMOL scenes. It does **not** claim that the future Claude browser artifact has been built or browser-tested.

## Easiest way to hand it to Claude

1. Give Claude **`CLAUDE_HANDOFF.md`**. It is the detailed implementation brief, including scientific interpretation, visual design, interactions and acceptance tests.
2. Give it the **starter ZIP** (`VHH_Claude_structure_starter.zip`). Extract it first if your Claude interface cannot inspect an archive. With Claude Code, point it to the extracted folder instead of uploading individual files.
3. For a file-by-file start, attach `CLAUDE_HANDOFF.md`, `data/structure_bootstrap.json`, `data/analysis_core.json`, `data/sequence_only_gaps.json` and `STRUCTURE_CATALOG.md`. The two main JSON files contain real coordinates and analysis data, so the first working artifact does not depend on a live PDB download or local filesystem access.
4. Add the optional analysis packs as Claude implements the corresponding tabs. The full handoff ZIP contains these too. If an upload limit prevents the full ZIP, use the smaller starter and the separate packs.
5. Paste the prompt below. The attached specification is the detailed instruction, not an optional reference.

## Prompt to paste

Build the interactive VHH Structure and Evidence Explorer specified in the attached `CLAUDE_HANDOFF.md`. Read the complete specification, structure catalog, data schemas and current scientific README files before implementing. Use the supplied real coordinates, sequence mappings and statistics; do not invent a molecular model, an association or a confidence score.

Start with FERG C55 in 5IVN chain A. I want a rotatable PyMOL-style molecular view with its annotated sequence beside it, bidirectional residue selection, clearly colored CDRs/framework/tetrad, labeled important residues, and visible disulfide/contact partners. Give the notable families separate scenes and provide synchronized comparisons, including C55 versus alternative C38 anchors and FQRL T57 versus S57.

Implement the eight tabs in the specification, with the actual datasets accessible through them. Keep direct structural observations, statistically supported findings, exploratory leads, literature context and unknowns visibly distinct. Let me save hypotheses with selected residues, contacts, screenshots and evidence. Missing LERG and FQRG state-specific structures must remain explicit gaps unless a real, separately labeled prediction is subsequently supplied.

Use a real browser molecular renderer and confirm that it works in the current artifact runtime before building around it. Native desktop PyMOL scenes are supplied separately. If the artifact runtime cannot support molecular WebGL, deliver a working standalone version and explain that specific limitation. Follow through to a working implementation and run the acceptance checks; do not stop at a design proposal or static illustration.

## What is actually included

- **22 experimental structure chains across nine tetrads**, plus five real sequence-only examples for structural gaps.
- Original RCSB mmCIFs; rigidly aligned browser and IMGT-numbered PDBs; sequence-to-atom maps; missing-atom metadata; disulfide evidence; and 1,051 precomputed CDR3-to-outside contact edges within the stated 5 Å rule.
- **22 actual PyMOL renders and a ready-to-open `.pse` session.** These are renders of the supplied coordinates, not AI-drawn molecular images.
- An approximately **8,100-word implementation specification**, exact structure catalog and scientific interpretation notes.
- Core current analysis data and a registry of **350 aggregate result/method datasets**, with optional archives organized by analysis topic.
- A local data catalog for the larger sequence library. The tens of millions of raw sequences, source observations, raw reads, model weights and individual stored model predictions are not duplicated in this handoff.

The figures retained in optional analysis packs prioritize SVG and existing interactive reports; not every duplicate PNG/PDF export is included. Original project files remain untouched.

## Use the molecular structures now, before Claude builds anything

Open `pymol/VHH_structure_explorer.pse` in desktop PyMOL. Select a saved scene named `5IVN_A`, `1XFP_A`, `8TNG_H`, `7F5G_B`, etc. Rotate with the mouse; use PyMOL's native sequence panel and residue selection tools. Essential sidechains and labels are already present.

To regenerate scenes, run `pymol/load_explorer.py` **inside PyMOL**, keeping the extracted folder together. This registers `vhh_view` and `vhh_compare` in that running PyMOL process. For example, `vhh_compare 5IVN_A, 1XFP_A` selects two aligned examples. The custom commands are created by the Python loader; opening only the saved session does not promise they are registered.

The browser artifact should reproduce the same structural meaning, but it will use a browser molecular library rather than running native PyMOL in an iframe.

## Optional analysis packs

| File | What it adds |
|---|---|
| `analysis_bundles/cdr3_support.zip` | Contact, endpoint, disulfide, length-bin, tetrad and residue-switch results; current interpretation and methods |
| `analysis_bundles/hallmark_diversity.zip` | Historical 128-panel hallmarks, CDR variability and vernier summaries |
| `analysis_bundles/vernier_all_supported_groups.csv.gz` | Larger detailed vernier-group table; import lazily or query locally |
| `analysis_bundles/library_diversity.zip` | Cross-database deduplication, source overlap, framework clustering and coverage |
| `analysis_bundles/cdr3_prediction.zip` | Earlier CDR3-length prediction work |
| `analysis_bundles/structure_benchmarks.zip` | Existing NanoBodyBuilder2/IgFold benchmark summaries and available per-case data |
| `analysis_bundles/association_atlas.zip` | Earlier associations, evidence classifications and literature checks |
| `analysis_bundles/ancestry_controls.zip` | Earlier ancestry-control analyses |
| `analysis_bundles/pattern_discovery.zip` | Historical exploratory pattern discovery |
| `analysis_bundles/rule_regeneration.zip` | Corrected-versus-legacy rule comparisons and historical bundles; not designer updates |

An archive includes its original project-relative paths. Place optional packs in `analysis_bundles/` next to the starter's data folder, or use the artifact's eventual import control. A hosted Claude artifact cannot directly read the user's local project paths.

## Important boundaries

The supplied experimental examples are not matched mutations or family consensus structures. They differ in CDR sequence/length, species, engineering, antigen and experimental quality. Their purpose is to make hypotheses concrete, not establish causation by visual comparison.

No exact LERG experimental example was found in the searched snapshot. The supplied FQRG structure has F55, outside the A/C/T55 states modeled in the switch analysis. These limitations are explicitly recorded in the data and specification.

The latest residue-switch study has promising cysteine-related leads, but no beneficial gene-adjusted model gain passed its expanded 576-comparison correction. Separate structural contact analyses do retain supported findings at 52/57/66 in specified cohorts. The artifact must preserve that distinction.

## Verification

`source_metadata/asset_verification.json` records checks of all 22 structures, 20,469 observed domain atoms, 2,728 domain residues, 1,051 contact edges and 350 dataset hashes. Derived coordinates were independently checked against the originals after reversing the rigid alignment; contact distances, insertion-coded selections, missing residues and disulfide geometry were checked. All actual PyMOL previews were checked to be nonblank, with selected examples visually inspected. `source_metadata/pymol_verification.json` records the actual PyMOL version and per-structure atom checks.

These checks validate the handoff's geometry, mapping and data integrity. They do not validate biological causality, establish novelty, or constitute browser testing of Claude's future implementation.
