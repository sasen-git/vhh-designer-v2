# Build a VHH Structure and Evidence Explorer

Prepared for Claude on 25 November 2026. Read this entire specification and the supplied data before building. The deliverable is a working interactive artifact, with a portable standalone version if the artifact runtime cannot support molecular WebGL. This is a research exploration tool, not a decorative illustration or a folding predictor.

## 1. What I want to be able to do

I want to look at real folded VHH structures, rotate them, click their sequences, inspect the residues that support CDR3, and formulate better hypotheses. Start with FERG C55 and compare it with A55 and alternative cysteine arrangements. Give each notable tetrad its own clearly identified molecular scene. Bring the statistical findings and their uncertainty into the same interface, without confusing a single structure with a population-level association.

The default screen should immediately answer:

1. Which molecule am I looking at, and what are its tetrad, CDR lengths, experimental method and resolution?
2. Where are CDR1, CDR2, CDR3, the tetrad, and positions 55/57/66?
3. What does the selected residue actually contact in this structure?
4. Is the displayed connection a geometrically supported disulfide, a proximity contact, or an uncertain deposited annotation?
5. Which observations are well supported across our analyses, which are already in the literature, and which remain hypotheses?
6. What comparison would help resolve the next question?

Make the interface visually clear enough to use without reading a manual. Keep the real sequence beside the molecule, and an overview sequence strip above the main workspace. The structure and sequence are the main visual anchors; charts and explanations support them.

Do the implementation, do not stop at a proposed design. Do not replace the molecule with a hand-drawn protein, generic ribbon, fake coordinates, decorative animation, or an unlabeled prediction.

## 2. Read these files first

The root of the extracted package is this directory.

| File | Purpose |
|---|---|
| `START_HERE.md` | Upload/use instructions and package boundaries |
| `STRUCTURE_CATALOG.md` | All 22 selected experimental chains, their exact states, limitations and source links |
| `data/structure_bootstrap.json` | Browser-ready real coordinates, full sequence maps, atom coordinates, contact edges and metadata, all in one importable JSON |
| `data/structure_manifest.json` | Lightweight structure selection and color palette |
| `data/analysis_core.json` | Immediate residue-switch/tetrad reports, cohort information, database snapshot and prediction benchmark summaries |
| `data/sequence_only_gaps.json` | Five real observed sequences for LERG A/C55 and FQRG A/C/T55, with no structure coordinates |
| `data/dataset_registry.json` | Analysis archive locations, dataset schemas, checksums and interpretation notes |
| `data/local_data_catalog.json` | References to the much larger local sequence library, which is not embedded |
| `analysis_readmes/…` | Current scientific interpretation, denominators, methods and limitations |
| `source_metadata/asset_verification.json` | Independent checks of the supplied molecular assets |
| `source_metadata/pymol_verification.json` | Actual PyMOL load/render checks |
| `pymol/VHH_structure_explorer.pse` | Ready-to-open desktop PyMOL session |
| `pymol/load_explorer.py` | Reproducible scene loader; uses the supplied IMGT-numbered coordinates |

The other archives under `analysis_bundles/` expand the data tabs. They are real project outputs, not invented demonstration data. Their paths inside each archive preserve the original project namespace. The optional large vernier CSV is a separate compressed file. The starter package can work before those archives are imported.

Distinguish **data not loaded**, **no observations**, **insufficient support**, **not tested**, **not statistically supported**, and **missing coordinates**. These are different states. Never convert any of them to a zero or a negative biological result.

## 3. Molecular technology and deployment

Use a real molecular WebGL viewer. Preferred implementation: React/TypeScript for application state and 3Dmol.js for molecular rendering; use a compatible equivalent only if it provides the same residue-level interaction and coordinate fidelity. Confirm the actual runtime can load the library, create WebGL, parse a supplied PDB string, and respond to a residue click before building the full interface.

“PyMOL-style” describes the browser's ribbon/stick appearance and interactions. Do not claim native PyMOL is running inside the browser. The separate `.pse` file is a real PyMOL session for desktop use. Both views must use the same supplied experimental coordinates and residue mappings.

Pin and record the actual molecular-library version used. Use official documented APIs and bundle the dependency for the standalone version if practical. Do not assume that an arbitrary CDN, browser filesystem URL, local absolute path, embedded iframe, network request, upload size or persistent-storage API will work in the current artifact runtime. Test its supported mechanisms.

Prefer uploading/importing `structure_bootstrap.json` and `analysis_core.json` rather than requiring live PDB downloads. Every starter structure is already present. If the hosted artifact cannot load WebGL or its dependency, preserve the data and supply a working standalone build; clearly show the actual PyMOL preview as a static preview until the interactive renderer is available. Do not label a static image “rotatable.” Never substitute a fabricated protein to conceal a renderer failure.

Do not automatically publish or transmit the local database. This request is to create an artifact and a local handoff. Normal public source links are fine. A local-data adapter, if later needed, should be read-only and query bounded subsets.

## 4. Visual system and layout

Use a warm near-white research workspace with dark ink text, generous spacing, restrained borders and a legible monospace sequence font. Avoid a dark wall of tiny panels. Give the molecule substantial screen area. On a desktop, the active viewer should be approximately 55–60% of the main row, the sequence/details panel 40–45%. Aim for a viewer height of at least 520 px, responsive to smaller windows.

Keep the initial view simple: molecule, annotated sequence, one selected observation, and a short “what this does / does not show” pair of sentences. Put secondary controls in drawers, not a permanent wall of switches. Never hide the experimental/predicted status, molecule ID, numbering scheme, or current contact cutoff.

Use these colors consistently across ribbons, sequence underlines, chart legends and contact maps:

| Meaning | Hex | Usage |
|---|---|---|
| Framework, FR1–FR4 | `#8793A4` | Slate ribbon and light sequence background |
| CDR1 | `#009E8E` | Teal |
| CDR2 | `#3264D9` | Royal blue; visibly distinct from CDR1 |
| CDR3 | `#D43B8B` | Magenta |
| Tetrad 42/49/50/52 | `#E87519` | Orange sidechains and sequence border, not a replacement for region identity |
| Cysteine sulfur / supported disulfide | `#E6BD26` | Gold sulfur atoms and bridge |
| Selected residue | `#111827` | Dark outline/halo; retain the region's base color |
| Antigen context | `#C7CDD5` | Pale gray, optional and transparent |

Color encodes molecular region by default. Evidence status is a separate channel: labeled pills and icons, not another conflicting recoloring of the ribbon. Use readable text labels and shapes as well as color. “Framework” includes the tetrad positions; tetrad is a special subset, not a fifth structural region. Position 55 is FR2; 57 is CDR2; 66 is FR3 in this IMGT convention.

Draw tetrad sidechains in orange while keeping their ribbon segments framework gray. Show Cys sulfur gold without painting an entire CDR gold. If chemistry coloring is enabled, make it an explicit alternative mode and keep region information visible as sequence underlines and labels. Histidine must have its own “context-dependent protonation” label.

Provide controls for labels: Essential / Selected / All highlighted / Off. Default to a few readable labels with leader lines. Do not bury the molecule under 128 floating numbers. A selected residue label should read, for example, `C55 · FR2`, not just `55`.

## 5. Navigation and information architecture

Use these eight top-level tabs. Put the finer analyses in subtabs rather than twelve equally prominent tabs.

1. **Structure atlas** — family gallery, active molecular scene, annotated sequence and observation cards.
2. **Compare** — two synchronized structures, sequence differences, contacts and cysteine arrangements.
3. **Contacts & anchors** — CDR3 position × scaffold position contact matrices, endpoint/middle windows, charges and disulfide evidence.
4. **Residue switches** — within-tetrad 55/57/66 frequencies, length bins, pair/triple candidates and predictors after controls.
5. **Evidence & open questions** — literature context, supported statistical findings, exploratory leads, failures to replicate, and unidentifiable questions.
6. **Diversity & coverage** — source overlap, 128-panel hallmarks, verniers, CDR variability, and coverage limitations.
7. **Prediction benchmarks** — NanoBodyBuilder2/IgFold results, per-case errors where available, and what those metrics do not measure.
8. **Notebook & data** — saved hypotheses, imported datasets, provenance, downloads, data dictionary and methods.

Maintain family, active structure, residue selection and current question across tabs. Changing a family must update sequence, structure, contact matrix, available comparisons and relevant evidence cards together. A structure-only filter must not silently rewrite a repertoire statistic.

The data-import control belongs in the header and the Notebook & data tab. Show which packs are loaded and how many datasets they add. Missing optional packs should leave the molecular explorer fully usable with an honest “load this pack to explore these results” state.

## 6. Structure gallery and exact starting examples

The default scene is **FERG · C55 · 5IVN author chain A**, a 1.00 Å X-ray structure with a measured C55–C110 sulfur distance of approximately 2.054 Å. It is a specific BC2 nanobody, not a consensus FERG structure. Its CDR3 is 15 residues long in the supplied IMGT definition. Show the extra bridge and allow the canonical C23–C104 bridge to be toggled separately.

Create a card/scene for each primary family below. Each card has its own actual structure or explicit structural gap. Offer all supplied alternatives in its dropdown; do not recycle one molecular geometry and change the family name.

| Family | Default example | Alternatives / reason |
|---|---|---|
| FERG | `5IVN_A` C55, L15 | `1XFP_A` A55 with C38–CDR3 bridge; `2P45_B` A55 L14; `4QGY_A` C55 L22; `8HR2_B` A55 L21; `5U4L_B` S55 L17 |
| FARG | `8TNG_H` C55, L17 | `6JB2_A` A55 L20. C55 example is cryo-EM 3.58 Å and outside the earlier ≤3 Å analysis filter |
| FQRL | `7F5G_B` T57, L11 | `8V62_D` S57 L9, cryo-EM 3.4 Å and outside the earlier filter |
| FGRG | `9YC3_A` C55, L22 | `8EW6_V` C55 L17; `5U65_A` S55 L21 with alternative C38 anchor; `5FOJ_A` A55 L24 |
| FERA | `5TP3_A` C55, L18 | `3DWT_A` A55 L18 with unresolved CDR1 residues; `1ZMY_A` A55 L26 with an uncertain extra bond geometry |
| FQRG | `9ATO_D` F55, L9 | **Family context only**: F55 is outside the A/C/T55 states modeled in our switch analysis; those states have real sequence-only cards |
| LERG | Real observed A55 / C55 sequences | No exact experimental example found in the searched SAbDab2 snapshot. Show a visible structural gap, not a fabricated ribbon |
| YQRV | `9R09_J000` T57, L12 | `7R20_B` S57 L12; its deposited canonical bond has out-of-window sulfur geometry |
| YQRL, secondary | `4B50_A` | Additional family context |
| FERL, secondary | `6U55_A` | Published short-loop example, for contextual comparison with FERG `5U4L_B` |

Every card must say “Experimental example,” “Sequence only,” or, for any future separately imported model, “Predicted.” Predicted models are not included in this structure pack. A future predicted LERG scene requires a real completed model, its input sequence hash, model/version and confidence metadata, plus separate styling. Do not invent it to complete the gallery.

The search inventory is a SAbDab2 snapshot dated 22 November 2026; the 22 selected original coordinate files and RCSB metadata were fetched on 25 November. “Not found in this searched snapshot” does not mean “no structure exists anywhere.” This gallery is a curated hypothesis set, not an unbiased structural sample or an estimate of state prevalence.

Use actual PyMOL thumbnails in `previews/` until a card's live viewer is activated. Each family has a distinct saved scene, but do not keep ten or twenty WebGL contexts running. Keep one main viewer and, when needed, two comparison viewers alive. Lazily mount/unmount other viewers and preserve their cameras. A thumbnail should say “Open interactive structure.”

## 7. Numbering and sequence interaction — mandatory correctness

All biological position labels in this interface are **IMGT**. Tetrad order is **42, 49, 50, 52**. An IMGT residue number is not a raw sequence index and is not necessarily the author's PDB residue number.

Region definitions, using the numeric prefix of the IMGT label:

| Region | IMGT range |
|---|---|
| FR1 | 1–26 |
| CDR1 | 27–38 |
| FR2 | 39–55 |
| CDR2 | 56–65 |
| FR3 | 66–104 |
| CDR3 | 105–117, including insertion-coded residues |
| FR4 | 118–128 |

Never infer CDR3 length by subtracting 105 from 117. It is the count of CDR3 residues in the supplied sequence mapping. The conserved C104 and framework W118 are not part of the supplied CDR3 strings.

Use each residue's stable `uid` and zero-based `seq_index` as application keys. For the supplied browser PDBs, select `chain: 'V'` and `resi: residue.viewer_resi`. That number is sequence index + 1. Do not use `resi: 55` to select biological C55 in these browser files. For desktop `.imgt.pdb` files, use the true IMGT label, including insertion codes.

For example, in `5IVN_A`, biological IMGT55 is sequence index 49 / browser residue 50, and the original author residue label is 50. Use the actual mapping to obtain this; do not generalize that offset to other molecules. The `9R09_J000` original author chain is `J000`, while the source SAbDab/label chain is `C`. The normalized viewer chain is `V`. Keep all three namespaces distinct.

Insertion labels such as `111C`, `111F`, `112B` are strings. Preserve supplied sequence order; lexicographic sorting or numeric sorting will corrupt parts of the CDR3 insertion order. Do not collapse insertions into the base residue or select all insertions by accident.

Sequence panel requirements:

- Full real sequence, wrapped into stable readable rows, with region headings and region-colored backgrounds/underlines.
- A compact overview strip above it, preserving FR1 → CDR1 → FR2 → CDR2 → FR3 → CDR3 → FR4 order.
- Orange borders on the four tetrad residues; a visible `F42 · E49 · R50 · G52` readout for FERG.
- Pins for 38/55/57/66, and the CDR3 first three / middle / last three as optional overlays.
- Hover a residue: show one-letter and full amino-acid name, IMGT label, region, raw sequence position, original chain/residue label, observed-atom status, and biochemical class.
- Click a sequence residue: select the same residue in 3D, show sticks/halo, update details and contact neighbors. Do not rotate the camera on every hover. “Focus” is an explicit action.
- Click an atom in 3D: select its residue in the sequence and scroll it into view; update the same details panel. Do not select by amino-acid letter alone.
- Shift-click or a clear multiselect control allows a set of residues. Include “clear selection” and “select CDR3 / tetrad / C55 partners.”
- Missing coordinates: keep the amino acid in the sequence, hatch it, label “not resolved,” and explain that there is no atom to select. A residue with some atoms but no CA/SG needs a partial-coordinate label, not “fully resolved.”
- Show the whole CDR3 string with N→C orientation. Do not silently reverse it in a contact matrix.
- Make residue buttons keyboard-focusable, and support arrow-key movement and Enter selection. Tooltips cannot be the only place important information exists.

Test at least C55 in 5IVN, the 111C partner in 4QGY, the 112B partner in 9YC3/5TP3, missing CDR1 residues 30/31 in 3DWT, and the chain namespaces in 9R09.

## 8. Main molecular controls and residue detail panel

Always provide rotate, zoom, pan, reset, fit whole domain, focus selection, label toggle and screenshot export. Drag should rotate naturally; scroll/pinch should zoom; document pan affordances. Use an orthographic default, with perspective as an optional control. Restore a sensible default camera without discarding the current selection.

Representation toggles:

- Ribbons, always available.
- Selected sidechains and tetrad sidechains.
- Cysteines / sulfur atoms.
- Canonical and noncanonical disulfides separately.
- Selected residue's contact neighbors.
- Optional transparent molecular surface; label it as the selected surface type, not electrostatic potential.
- Antigen context where supplied; all context must transform with its VHH.
- First-three / middle / last-three CDR3 overlays.

The detail panel should include an understandable sentence, for example:

> C55 is in FR2. In this coordinate model, its sulfur is 2.05 Å from C110 in CDR3, consistent with the deposited extra disulfide. This demonstrates a bridge in this molecule; it does not establish that all FERG C55 sequences form this bridge or that it causes better folding.

Then show exact identifiers, nearest partners and distances, regions, contact atom names, and the evidence source. When the user selects S57 in FQRL, emphasize that the model is a single observed geometry and that our controlled sequence analysis did not find a reliable general T/S switch.

B-factors and occupancy may be exposed as coordinate-model metadata, but do not call them folding confidence or compare them directly to prediction pLDDT. Experimental resolution is a global descriptor; it is not a per-residue confidence interval. Cryo-EM and X-ray values need method labels, not a common “quality percentage.”

Some examples are engineered, ligand-bound or antigen-bound. Display the deposited title and antigen/source metadata. In particular, 1XFP is a CDR2 germline-reversion mutant and 2P45 is a selenomethionine-engineered structure. Do not call every example a natural unmodified sequence. Antigen context contains selected source-annotated polymer chains, not a fully reconstructed biological assembly or all crystal contacts. Absence of an exported context object does not establish an unbound state.

## 9. Contacts, cysteines and chemistry

The provided contact graph covers **CDR3-to-non-CDR3 residue pairs** within 5.0 Å minimum heavy-atom distance, excluding pairs separated by fewer than four sequence positions. It is a geometrical neighbor graph, not a list of energetic bonds. Default display cutoff: 4.5 Å. A cutoff control may filter below 5.0 Å. To go above 5.0 Å, recompute from the atom arrays and show that a different analysis is being performed; do not pretend absent precomputed edges mean no contact.

Each edge contains closest atom names and coordinates, amino-acid identities, the outside region, a chemistry label and, where applicable, a charged-sidechain atom distance. Draw the line between the recorded nearest atoms, not between arbitrary CA positions while claiming the displayed number is a CA distance.

Use separate representations:

- **Disulfide with consistent deposited annotation and geometry:** gold bridge, solid evidence label.
- **Geometry consistent, no deposited annotation:** gold bridge with an explicit “geometry-based assignment” label.
- **Deposited disulfide but missing SG:** dotted/uncertain annotation; no invented endpoints.
- **Deposited disulfide outside the 1.8–2.3 Å geometry window:** gray dashed connection with measured distance and warning; do not render as a trusted intact bridge.
- **Ordinary proximity contact:** thin neutral dashed line, visible mainly for a selected residue or selected matrix cell.

Canonical bond = IMGT23–104. Noncanonical examples in the pack include C55–CDR3 and C38–CDR3. Preserve insertion labels when displaying their partners. Do not infer a bond merely because two cysteines exist in a sequence. “No additional geometric bond observed” is not equivalent to “confirmed one-disulfide protein.”

Explicit quality examples:

- 1ZMY has a deposited C38–C111F annotation, but the supplied model's SG–SG distance is about 2.86 Å.
- 7R20 has a deposited canonical C23–C104 annotation, but its modeled SG–SG distance is about 3.50 Å.
- 5FOJ has no bond passing the supplied assignment rules; inspect its sulfur geometry rather than inventing a canonical bond.

Charge mode:

- The supplied simple sequence charge proxy is K/R = +1, D/E = −1; histidine is explicitly context-dependent.
- A charged-residue pair within a distance cutoff is a candidate electrostatic contact, not automatically a salt bridge. Distinguish backbone contact from sidechain contact; display the charged-atom distance when available.
- A hydrophobic pair in proximity is not a measured stabilizing interaction.
- Do not label a hydrogen bond without suitable donor/acceptor and angular checks. Hydrogen coordinates and protonation are not supplied as validated measurements.
- Do not generate an electrostatic potential surface from letter colors and call it physics. That would require a separate calculation with recorded parameters.

Add a contact matrix: CDR3 residues in sequence order along one axis, outside IMGT residues grouped by FR/CDR along the other. Clicking a cell selects both partners in 3D and sequence. Give each cell its distance, identities, region, atom-contact type and source structure. Offer “contacts only” and “all observed pairs” with different missing-value treatment. Population frequency matrices must be a separate mode, with a denominator and study count in every tooltip.

## 10. CDR3 endpoints, center and loop geometry

Provide a first-three / middle / last-three view, because the prior questions centered on CDR3 anchors. For a loop of length L, first and last three are based on sequence index within CDR3. The interior excludes those six positions. If a very short loop is ever imported, avoid overlap and explicitly show when no interior remains.

Also provide a center-window slider, “midpoint ± x residues.” Define it precisely: residue i is included when its zero-based CDR3 index satisfies `abs(i - (L - 1)/2) <= x`; a separate option may include both central residues for even lengths. Display the actual selected indices and count, so an even-length loop is not silently treated as odd. A center-five window from an older feature analysis uses that analysis's stored definition, which may differ; do not relabel it as the new symmetric interactive window.

For any selected window show observed residues, contact partners in CDR1/CDR2/FRs, unique partner counts, minimum distances and chemistry. Do not calculate a contact fraction with unresolved residues treated as observed noncontacts. Show the observed denominator and the missing count.

The starter geometry label `internal_FR2_contact_class` is an operational proxy: count interior CDR3 residues contacting FR2 at ≤4.5 Å, with ≥2 = contacting, 1 = mixed, 0 = detached. Display those words and the definition. It is **not** a proven folded-back/extended classification, a free-energy state or a measure of successful folding.

For future richer geometry descriptors, offer a clearly labeled analysis module rather than silently adding invented values. Useful candidates include loop-tip height relative to a defined framework plane, contact fraction along normalized CDR3 position, endpoint separation, radius of gyration and internal contacts. Their reference frame, missingness handling and exact formula must be displayed. A loop with zero observed FR2 contacts may contact other regions or antigen.

Do not animate one experimental loop morphing into another as though that demonstrates a folding pathway. Camera rotations, toggling visibility, highlighting a contact and stepping through real independent structures are appropriate. Label any illustrative interpolation as nonphysical; preferably omit it.

## 11. Comparisons that should be one click away

Use supplied framework-aligned coordinates. No CDR3 residues were used for the alignment. The transform is rigid, preserving intramolecular geometry; each record reports framework alignment positions, count and RMSD to 5IVN_A. Do not realign on CDR3 and erase the very shape differences the user wants to inspect.

Default two-pane mode: synchronized camera, identical scale and colors, clear molecule labels, and independent selection. Offer “link corresponding IMGT positions,” “unlock cameras,” and “overlay.” Only match a position when present in the other sequence; never align insertions merely because their string labels look similar without checking the maps. Overlay needs translucent/outlined structure identity while preserving the CDR legend. Show fit RMSD and the positions used; this is framework-fit RMSD, not a CDR3 prediction error.

Comparison presets:

1. **FERG, C55 versus alternate C38 anchor:** 5IVN_A ↔ 1XFP_A. Show both disulfide topologies; flag different CDR3 lengths and engineered context.
2. **FERG, closer CDR3 lengths:** 4QGY_A C55 L22 ↔ 8HR2_B A55 L21. Helpful visual comparison, still not matched mutants.
3. **FERG, near-length C55/A55 examples:** 5IVN_A L15 ↔ 2P45_B L14. Different sequences, antigens and engineering; do not assign their differences to C55 alone.
4. **FARG C55/A55:** 8TNG_H ↔ 6JB2_A. Keep cryo-EM 3.58 Å versus X-ray 1.5 Å visible.
5. **FQRL T57/S57:** 7F5G_B ↔ 8V62_D. Show hydroxyl-containing sidechains and the extra methyl group of threonine; do not infer a T/S mechanism from two unmatched cases.
6. **FGRG A/C/S55:** use three selectable examples 5FOJ_A / 9YC3_A / 5U65_A, with pairwise viewing and alternate cysteine anchors.
7. **FERA, same CDR3 length:** 5TP3_A ↔ 3DWT_A, both L18. Show the unresolved CDR1 residues in 3DWT, especially when discussing IMGT30.
8. **YQRV T57/S57, same CDR3 length:** 9R09_J000 ↔ 7R20_B, both L12. Show the chain mapping and anomalous canonical-bond geometry in 7R20.
9. **Published loop-geometry context:** FERL 6U55_A ↔ FERG 5U4L_B. The latter has S55, not C55; do not use it as a C55-bridge demonstration.

Each comparison needs a compact differences table: tetrad, 55/57/66 identities, CDR sequences/lengths, species, experimental method/resolution, context, missing coordinates and bond status. Display “Different molecules; observational comparison” prominently but without a repetitive warning wall.

## 12. Evidence hierarchy and the findings to visualize

Evidence has two independent axes. Do not collapse them into one “confidence” number:

- **Origin:** literature + our data / literature context / data-led analysis / exact literature overlap not assessed.
- **Strength:** direct observation in this structure / statistically supported within the declared analysis / exploratory association / unresolved or insufficient overlap / failed to retain support after controls / not tested.

Do not label data-led results “completely novel.” The absence of an exact literature match in a bounded review is not proof that no one has reported it. The broad existence of CDR1/FR2-to-CDR3 disulfides is already known. Our conditional, tetrad-specific analyses are a finer quantification, not a newly discovered disulfide mechanism.

For a statistical finding, always show: outcome, effect size and units, pointwise interval if available, correction-family q-value, number of informative sequences/structures and studies, controls, cohort, and whether validation is internal or independent. Report held-out-study direction counts with the model/feature group they belong to. Do not borrow the best number from a different cohort or baseline.

### A. Strong-looking raw cysteine associations, with important limits

Within pair-selected FERG A/C55 sequences containing a CDR3 cysteine, C55 frequency is **97.3%** if CDR1 lacks cysteine, versus **11.0%** if CDR1 contains cysteine. For FARG the corresponding descriptive values are **98.5%** and **12.5%**. These are pooled conditional frequencies, not germline-adjusted probabilities and not all-state frequencies.

Visual: a simple two-by-two cysteine-arrangement diagram, count/proportion bars with the exact denominators read from the report tables, linked to the real C55 and C38 structural examples. Add an adjacent control ladder: pooled → equal-study where available → target-masked ancestry → provider V/J + study + length → stricter reference-species subset. Do not imply every rung uses the same cohort or estimates the same quantity.

FERG's exact study × provider V/J × organism × CDR3-length comparison, additionally controlling CDR1 cysteine, gives an exploratory CDR3-cysteine association of approximately **+5.0 percentage points**, with a pointwise clustered interval of **+2.0 to +7.9**. It does not survive correction across the broad feature search. FARG's corresponding estimate is **+8.0 points**, interval **−8.9 to +24.9**; only eight A55 examples remain in its strict reference-species subset.

### B. Most useful exploratory extensions

- **FGRG55 A/C/S:** all-CDR3 features reduce held-out error by **9.1%**, direction favorable in **11/11** provider-call studies; cysteine features alone reduce error by **11.3%**. Conditional localization suggests **+15.9 points** for CDR3 cysteine after CDR1-cysteine adjustment. Still exploratory after global correction.
- **LERG55:** the two-cysteine model reduces error by **24.0%**, favorable in **9/10** studies; limited within-gene state overlap. The missing structure is an explicit research opportunity.
- **FERA55:** the full feature set improves **29.6%** over the smaller cysteine model, favorable in **8/11** studies, with substantial heterogeneity. IMGT30=L is an exploratory localization clue; the supplied A55 same-length structure has unresolved IMGT30/31, so it cannot directly settle this question.
- **YQRV57:** all-CDR3 features reduce error by **23.0%**, favorable in **6/8** studies; unconfirmed after expanded correction.
- **FQRG55:** apparent extra framework prediction largely disappears with provider gene controls. The smaller two-cysteine model performs better than adding all remaining features. Do not call this an established new independent framework rule.

Use the actual report to label error as log loss, the exact baseline, and which states were selected. Percent error reduction is not percent accuracy and not percent of folding explained.

### C. The negative/uncertain FQRL result is important

No stable, high-determination T/S57 switch was found for FQRL from CDR3 length, charge, motifs or local divergence. Full-model within-study AUROC is **0.685** in the provider-call cohort but **0.533** in the stricter reference-species subset. Show these as two cohorts, not a before/after intervention. Keep the frequency-only baseline visible. A pretty S57/T57 structure comparison must not override this statistical result.

The residue-switch search selected 34 candidates, with 28 sufficiently supported cases and 50,414 selected-state representatives. Provider calls supported 27 cases, and five cases retained adequate support with the reference-species restriction. The expanded gene sensitivity includes **576 comparisons; zero beneficial gains pass its BH FDR threshold of 0.05**. The localization scan produced 62,910 estimates, of which 10,108 met the final overlap gate; none passes that scan's joint correction. This is a limit on claims of confirmed new rules, not proof that all biological associations are absent.

### D. Structural contact-length findings have a different evidence status

Do not turn the preceding null correction result into “nothing in the project is supported.” The controlled structural contact analysis uses a different cohort and correction family. Its 674-domain cohort supports length-associated contact behavior at positions 57 and 66; position 52 also retains broad corrected support in the no-extra-disulfide sensitivity.

In the restriction of 560 domains with no observed extra geometric disulfide, the following are reported per **+4 CDR3 residues** (not per +3-bin step):

| Position | Outcome | Effect | Pointwise 95% interval | BH q across 642 tests | BY q |
|---|---|---:|---|---:|---:|
| 52 | Contact probability | +25.50 pp | +14.09 to +36.91 | 0.001924 | 0.01355 |
| 52 | Number of partners | +0.66 | +0.38 to +0.93 | 0.0008617 | 0.006069 |
| 57 | Contact probability | +30.15 pp | +16.53 to +43.78 | 0.001924 | 0.01355 |
| 57 | Number of partners | +0.73 | +0.34 to +1.11 | 0.01253 | 0.08824 |
| 66 | Contact probability | +25.89 pp | +14.15 to +37.64 | 0.001924 | 0.01355 |
| 66 | Number of partners | +0.73 | +0.38 to +1.07 | 0.003096 | 0.0218 |

Position 42 partner count does not pass that correction (q≈0.194); position 55 partner count does not either (q≈0.513). Do not highlight every blue position as an independently established length signal. The 57/66 surface persists without an additional observed bridge; this does not prove energetic stabilization or remove every residual lineage effect.

The stricter 471-domain quality restriction requires a canonical geometric bond, complete cysteine sulfur coordinates and unambiguous assignments. Read its own estimates from the included table. These restrictions reuse the same cohort and are not independent replications.

### E. C55 and loop placement remain unresolved

The adjusted C55 profile analysis uses 194 repeated-publication rows and 21 publications containing both topologies. None of its 30 profile tests survives correction. Some unadjusted/equal-length-weighted contrasts are present, but they are different estimands and do not establish a causal effect of the bond. Wide adjusted intervals allow substantial effects in either direction.

Use this wording: **“The 57/66 length-associated contact surface persists without an extra disulfide. C55-related placement differences remain unresolved after study/ancestry adjustment.”**

Do not say “C55 is only a local fixative,” “the bond does not change placement,” “three independent nulls,” or “a new folding rule.” These are stronger than the evidence.

## 13. Residue-switch and frequency tab details

Preserve the three-amino-acid CDR3-length bins: **9–11, 12–14, 15–17, 18–20, 21–23, 24–26**. Show outside-range or missing-length data explicitly if present in another imported dataset. Do not silently omit them while reporting an all-length denominator.

Controls: tetrad; target position 55/57/66; experimental structures versus repertoire; pooled versus equal-study weighting; length bin; study; all 20 amino acids versus selected pair/triple. Explain that the broad atlas, the frozen prediction sample and the structural cohort have different sizes.

Visuals:

- Stacked amino-acid frequencies per length bin, with directly labeled dominant states and real denominators.
- A sparse matrix with the same amino-acid column order across families, so genuine zero counts are easy to see. Use outlined/hatch cells for no observations and disabled cells for untested states.
- Tetrad-specific entropy/concentration only where calculated, with the method and support threshold available.
- Per-study small multiples to expose a pooled pattern driven by a few studies.
- A model comparison chart showing equal-study log loss, baseline, interval and direction across studies; exact-AA accuracy, balanced accuracy and AUROC as separate metrics.
- A “what changed after controls?” view, preserving both the unadjusted and adjusted results and their cohort labels.

Sparse source tables omit zero-count amino-acid rows. Only fill an absent amino-acid row with zero when the cell's denominator is known and the data contract confirms the state was counted. A missing entire bin is not twenty zeros. Do not smooth sparse bins into a continuous trend or display a continuous causal relationship from categorical summaries.

For FERG, pooled C55 frequency rises strongly across length when all tetrads are mixed, but that rise does not describe the within-FERG relationship. Use a deliberate all-tetrad / within-tetrad transition to show mixture effects, without implying a causal decomposition.

Never compare 98.2% overall FERG accuracy to an unqualified “random 50%” baseline. The within-study balanced accuracy was only 57.0% for the provider-call full model, illustrating class imbalance. Always display majority/frequency baselines and selected-state coverage. OTHER-state sensitivity uses a different cohort/control setup and needs its own label.

## 14. Germline, study, clone and novelty language

Provider V/J calls are inferred from nucleotide sequences that include the target position. They are a stronger conditioning sensitivity than nearest-amino-acid ancestry proxies, but not verified donor genotypes or a completely target-independent predictor. Species-reference mismatches exist. Target-masked amino-acid proxies are not true germline assignments. Near-CDR3 groups are not verified clones.

Use “conditioned on provider V/J calls and study” or “adjusted for target-masked ancestry proxies,” as appropriate. Avoid the blanket claim “germline and clone effects removed.” Show whether a row actually has within-stratum variation and adequate overlap. A small p-value from little overlap is not strong determination.

The notebook should distinguish a biologically plausible explanation, a within-data replication target, an externally validated predictor and a causal mutation result. None of these categories automatically implies the others. Literature cards need exact citations and a short sentence explaining whether the match concerns the general mechanism, the exact positions, the exact tetrad-specific conditional association, or only a related topic.

Do not present a single opaque “excitement score.” If the user wants prioritization, provide transparent sortable components: residual effect size, uncertainty, informative studies, direction consistency, robustness across controls, structural interpretability, unresolved literature overlap and feasibility of a discriminating test. Default to no weighted composite; any optional weights must be shown and adjustable.

## 15. Diversity, source overlap and coverage

Use the included library-diversity and hallmark-diversity data rather than treating the 22 structure examples as the library.

The saved deduplicated snapshot reports **38,509,428 distinct complete VHH/single-domain candidate amino-acid sequences**, from **19 source collections**, and **114,720,147 source/domain observations**. These are candidate sequences, not 38.5 million experimentally confirmed functional nanobodies. Source collections, studies, donors, clones, sequences and observed structures are different units.

Preserve all source/study/assay associations through one-to-many provenance. A sequence can occur in several databases or studies; do not choose one source and discard the others. Source overlap can reflect rehosting of the same study, not an independent replication. “New sequences added” needs an explicit marginal ordering or a clearly defined unique-to-source measure.

Visuals: source contribution bars; an overlap matrix or UpSet-style view; framework-group sizes; hallmark × study presence; CDR length distributions and sequence variability; optional vernier-group explorer. Avoid an unreadable multi-circle Venn diagram for 19 sources.

The earlier **128 hallmark panel** is a historical curated panel, not all possible or all observed tetrad strings. The broader frequency atlas has many more exact strings. Keep that distinction visible. Operational framework clusters are also not germline families.

The 17 vernier positions are 2, 4, 41, 47, 52, 66, 67, 68, 69, 71, 76, 78, 82, 87, 89, 91 and 94. Position 52 overlaps the tetrad, leaving 20 unique positions in the combined signature. The saved complete-vernier panel contains 34,001,489 domains and 4,278,322 joint groups; support thresholds and provenance must come from the included result files.

Show CDR length distributions and sequence similarity with precise definitions. Normalized edit similarity and same-length amino-acid identity are different metrics. A length percentile range is not a confidence interval. Do not imply no sequence variation from a missing or undersampled bin.

Coverage estimators apply to the observed sampling process and operational clustering. Do not convert Chao/Good–Turing estimates into a percentage of all theoretical VHH sequence space, a count of all possible biological families, or a claim that a fixed number of additional sequences will complete the space. Include sensitivity and source bias with the estimate.

## 16. Prediction benchmarks

Read the supplied benchmark summaries and per-case results. Compare NanoBodyBuilder2 and IgFold using measured framework-aligned CDR3 RMSD and other stored metrics. Keep refinement settings, failed cases, paired case coverage and sample size explicit. Do not choose different successful subsets and portray the result as a paired comparison.

The comparison contains 33 cases. The supplied NanoBodyBuilder2 summary reports median CDR3 RMSD around 2.59 Å unrefined and 2.51 Å refined. Use the exact files for all models and paired statistics. This is a small retrospective structural benchmark; possible training overlap and case selection limit generalization.

Prediction confidence, geometric plausibility, model agreement, RMSD to an experimental structure, expression, folding stability and antigen binding are separate outcomes. Do not turn any of them into a validated “probability of folding.” Do not apply a benchmark median as a per-residue uncertainty band on the experimental structures.

These are data tabs and hypothesis tools. Do not add scores or rules to the designer as part of this artifact implementation.

## 17. Hypothesis notebook

The user should be able to select residues/contacts, save the current scene, and write a testable question in context. A saved entry includes:

- Question and provisional interpretation, written separately.
- Structure IDs, sequence hashes, selected IMGT labels and original residue IDs.
- Camera/view state, representation and contact cutoff.
- Screenshot and selected contact table.
- Evidence links and analysis/cohort identifiers.
- Supporting observation, counterexample or conflicting evidence, and confounders.
- What would falsify the hypothesis, and the next discriminating analysis or experiment.
- Status: idea / needs data / analysis planned / tested / supported within specified scope / not supported / unresolved.
- Timestamp and exportable JSON; persistence must be tested rather than assumed.

Seed the notebook with these questions, explicitly labeled hypotheses:

1. Does C55 preferentially supply a CDR3 anchor when CDR1 lacks cysteine within the same donor V gene and study? What remains when clone expansion is controlled?
2. Do C55–CDR3 and C38–CDR3 bridges support comparable or different geometries after exact-length and framework matching? Which direct perturbations would distinguish these explanations?
3. Why do positions 52/57/66 acquire more contacts with increasing CDR3 length even without an extra observed disulfide? Are the partners consistently endpoints, middle residues, backbone atoms or particular sidechains?
4. Does a specific CDR3 cysteine location, rather than merely cysteine presence, explain residual FGRG55 variation? Does the signal survive independent donor/study replication?
5. Is the FERA IMGT30 lead an inherited CDR1 motif or an independent interaction with C55/CDR3? Which complete-coordinate examples are missing?
6. Is FQRL T57/S57 largely a lineage preference, given the weak strict-subset result? What outcome would justify a mechanistic hypothesis?
7. Does YQRV57 transfer to genuinely independent studies with well resolved V calls and balanced states?
8. Which LERG and FQRG state combinations lack experimental structures, and what real sequence would be appropriate for a separately labeled modeling or experimental follow-up?

Offer a “copy hypothesis packet” export containing the question, exact selected data, caveats and sources. Do not automatically describe a saved hypothesis as a discovery.

## 18. Data contract and implementation notes

`structure_bootstrap.json` has `{schema_version, palette, structures}`. Each structure includes `id`, `pdb`, `auth_chain`, `label_chain`, `entity_id`, `sequence`, `tetrad`, `site55/57/66`, `cdr1/2/3`, `cdr3_length`, `method`, `resolution`, `residues`, `atoms`, `contacts`, `disulfides`, `alignment`, coordinate PDB strings, warnings and source metadata. Read the actual file, do not reconstruct fields from this prose.

Residue example: `{uid, seq_index, viewer_resi, imgt, aa, region, tetrad_position, focus_position, label_seq_id, auth_chain, auth_seq_id, auth_insertion, observed, ca_observed, sg_observed, backbone_complete, atom_names, charge_proxy, histidine_uncertain}`.

Atom example: `{residue_index, viewer_resi, name, element, resn, xyz, occupancy, b_iso}`. Coordinates in annotations and viewer PDB strings are already aligned. Do not apply the transform a second time. Original mmCIF coordinates require the stored transform; the derived files do not.

Contact example: `{a_index, b_index, cdr3_index, cdr3_imgt, other_imgt, cdr3_aa, other_aa, other_region, distance, a_atom, b_atom, a_xyz, b_xyz, chemistry, charged_atom_distance, atom_contact_type, disulfide_geometry}`. `a_index/b_index` address residues in that structure, not global residue numbers.

Implement a small typed adapter per analysis dataset. Do not assume unrelated CSVs share a denominator or statistical scale. Keep the original table available for inspection. Parse compressed CSVs on demand, ideally off the UI thread. Validate schema version, finite numeric values, hashes where supported, and IDs. Reject malformed molecular inputs with a useful error; do not partially display a mismatched sequence and structure.

Minimum application state: active tab, family, left/right structure IDs, selected residue UIDs, hover UID, contact cutoff, region/representation toggles, CDR3 window, camera-link state, cohort/weighting/model filters, loaded dataset IDs and notebook entries. Keep rendering state separate from scientific data. Memoize indexes and avoid rescanning all atoms on every pointer move.

The browser PDB residue keys are intentionally simple to avoid insertion-code ambiguity. Tag atoms with stable residue UID after loading. Use public viewer methods for model addition, styles, picking, labels and camera changes. Do not rely on a guessed private property. Debounce selection/state updates and guard synchronized camera callbacks against infinite loops.

Suggested component boundaries: `DatasetLoader`, `FamilyGallery`, `MolecularViewport`, `SequencePanel`, `ResidueInspector`, `ComparisonWorkspace`, `ContactMatrix`, `EvidenceCard`, `ControlLadder`, `FrequencyAtlas`, `StudyBreakdown`, `BenchmarkPanel`, `HypothesisNotebook`, `ProvenanceDrawer`. These are implementation suggestions, not UI labels to expose to the user.

Do not bundle the 38-million-sequence database into React state. Core structures and summaries are small enough to import; large frequency/vernier tables should be lazy-loaded and indexed. A future local backend can query the existing parquet library through DuckDB using bounded filters and preserved provenance. A hosted artifact cannot simply open the user's `/Users/…` paths.

UI filters may recompute clearly labeled descriptive summaries from loaded rows. They must not recycle a published adjusted p/q-value for a new filtered subset. Any new inferential analysis requires a separate recorded model, cohort, uncertainty calculation and correction family.

## 19. Animation, accessibility and performance

Animations should help track a biological point: briefly pulse selected sidechains; highlight the C55–CDR3 bridge; fade in its endpoints; move the camera smoothly to the selected region; step between actual structures while showing their labels. Avoid continuous flashing and autoplay orbiting that prevents inspection.

Default motion is off except short interaction transitions. Honor reduced-motion settings. Provide explicit Play/Pause for a guided tour; pauses should leave all controls usable. A tour may follow sequence → C55 → CDR3 partner → alternate C38 bridge → statistical control ladder → unresolved question. It must use actual coordinates and real results.

Reserve colors consistently and provide text/shape redundancy. Make sequence text readable at 100% zoom, controls keyboard accessible, and download buttons obvious. A mobile layout may stack structure then sequence; do not shrink the molecule to an unusable thumbnail. Tables should scroll rather than collapse scientific values into ambiguous abbreviations.

Dispose WebGL resources on unmount, handle context loss, resize viewers correctly and release labels/shapes when switching structures. Test repeated family changes for stale contacts, duplicated atoms and growing memory. Keep the notebook safe when a data pack fails to load.

## 20. Export and desktop PyMOL

Downloads should include the selected original mmCIF, normalized browser PDB, IMGT-numbered PDB, residue map CSV, sequence FASTA, selected contact CSV, current scene/notebook JSON, and a screenshot with legend, PDB/chain, method/resolution, numbering scheme and source attribution.

The supplied desktop session opens directly in PyMOL. Its saved scenes are named by structure ID. The native PyMOL sequence viewer is enabled. `load_explorer.py` can recreate the session from the extracted relative files and registers `vhh_view` / `vhh_compare` commands in that running PyMOL process. Those custom Python commands are not guaranteed to persist merely by opening a saved `.pse`; scene buttons and native selection remain available.

Keep the full extracted folder together if using the loader. Do not tell the user to run a molecular viewer script in a generic shell as if it were the graphical application. Give concise desktop instructions separately from the artifact UI.

Exports must preserve missing coordinates, insertion labels and evidence status. A screenshot of 3D must not crop off the identifier/legend. Do not export an altered structure as “experimental” after mutation, rebuilding or refinement; this packet contains only rigidly transformed observed coordinates.

## 21. Build sequence and acceptance criteria

Build and verify in this order:

1. Load 5IVN_A from the supplied JSON in a real WebGL viewer; show its sequence and verify C55 ↔ browser residue50 ↔ C110 partner selection and distance.
2. Add all structural mappings and the five mandatory edge cases from section 7. Render missing coordinates honestly. Verify real molecule identity and insertion labels before styling further.
3. Add the structure gallery and two-pane synchronized comparisons. Verify consistent camera scale and no double application of alignment.
4. Add contact matrix, disulfide distinction, endpoint/middle selection and residue details.
5. Add current evidence cards, residue-switch/tetrad charts and germline/study control views from the real data.
6. Add lazy imports for diversity, historical analyses and benchmarks, plus the hypothesis notebook and exports.
7. Perform scientific, interaction, visual and performance checks. Deliver the working artifact/standalone files, not just a screenshot and not just source code without run instructions.

Acceptance tests:

- [ ] All 22 supplied experimental models can be opened and rotated, with the correct specific sequence/tetrad/state.
- [ ] No synthetic coordinates, placeholder ribbon geometry, unlabeled prediction, or nonexistent LERG model is displayed.
- [ ] 5IVN C55 and C110 show a sulfur distance rounding to 2.05 Å; 4QGY partner is 111C; 9YC3/5TP3 partner is 112B.
- [ ] 1XFP's alternate bridge is C38–C111F, and its engineered title is available.
- [ ] 1ZMY and 7R20 out-of-window deposited disulfides are visibly distinguished from geometry-consistent ones.
- [ ] 3DWT IMGT30/31 remain visible as sequence residues without invented coordinates.
- [ ] 9R09 label chain C / author J000 / viewer V are correctly mapped.
- [ ] Clicking any observed sequence residue selects that exact 3D residue, and 3D clicks select the exact sequence residue.
- [ ] Ribbon region colors remain intact when tetrad sidechains are highlighted.
- [ ] Contact distances match the atom endpoints and threshold; charges are not mislabeled as calculated energies.
- [ ] Compared structures use framework alignment and preserve all intramolecular distances.
- [ ] Gallery previews are actual molecular renders and are clearly distinguished from live viewers.
- [ ] Every chart identifies its cohort, denominator, weighting, unit, baseline and inferential status.
- [ ] No observed counts, intervals, q-values, model scores or literature confirmations have been fabricated.
- [ ] The 576-comparison residue-switch correction is not incorrectly applied to the separate supported structural contact analyses.
- [ ] Missing data, measured zeros, negative results and untested hypotheses look different.
- [ ] Changing a chart filter does not silently attach an old q-value to a new subset.
- [ ] Each of the eight tabs contains real data or an explicit import/gap state with a working path forward.
- [ ] Repeated scene changes do not retain old labels, old contact edges or mismatched sequences.
- [ ] Reduced motion, keyboard selection, viewer resize, failed imports, offline core use and WebGL failure states work.
- [ ] Notebook export/import round-trips selections, cameras, sources and uncertainty labels.
- [ ] All screenshots include IDs and legends; downloadable molecular files preserve numbering provenance.

When finished, provide a short list of what is working, which optional packs were loaded, what remains unavailable because the source data are absent, and which browser/runtime checks were actually performed. Do not claim checks you did not run.

## 22. Primary sources and documentation

Use the supplied RCSB metadata for each structure's title, method, resolution, citation and sequence. The individual entry links are in `STRUCTURE_CATALOG.md` and the manifest.

- RCSB PDB: https://www.rcsb.org/structure/5IVN and the other exact entry links in the catalog. Fresh coordinate downloads are retained unchanged in `structures/original/`.
- 3Dmol.js viewer API: https://3dmol.org/doc/GLViewer.html — use documented molecular selection, picking, shapes and camera methods; confirm the installed version's signatures.
- Claude artifact documentation: https://support.claude.com/en/articles/17153992-what-are-artifacts-and-how-do-i-use-them — verify the actual current runtime rather than assuming all features are available to every account.
- Primary intracellular nanobody stabilization study, including discussion of noncanonical disulfide arrangements: https://pmc.ncbi.nlm.nih.gov/articles/PMC9683787/
- Zhang et al., 2025, primary CDR3-length/germline/structure context: https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1647230/full

These sources establish context; they do not certify that our exact residual conditional associations are novel or causally established. The current analysis README files govern interpretation of our numerical findings. Earlier dashboards are included for provenance and exploration, with later audits taking precedence where conclusions differ.
