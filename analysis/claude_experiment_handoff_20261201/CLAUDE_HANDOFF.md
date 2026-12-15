# Add an experiment atlas and a scientific decision tree

Prepared 1 December 2026. Read this file, `FINDINGS_AND_STORYBOARDS.md` and the JSON before implementing. This is a **delta handoff** after the 27 November germline tab. Preserve the existing artifact and its useful structure/sequence interactions. Add the new evidence without rebuilding an unrelated app.

## 1. The experience to create

I should be able to understand an experiment in about ten seconds:

> We wondered **X**, because we had seen **Y**. We compared **A with B** while keeping **C** comparable. We found **Z**. This supports **one narrow conclusion**, and the next question is **Q**.

The molecule and annotated sequence should carry the explanation. The small chart provides the quantitative evidence. Avoid opening on a dense statistical dashboard or a wall of prose. Put methods, alternate controls, uncertainty and original tables behind “How we know,” while showing the single most consequential limitation next to the result.

Default to **E22: the recurring 57/66 contact surface**. The default molecule is **5IMM chain B**, an experimental example of the region. Its population estimate comes from a much larger matched structural cohort, so label the molecule “Example structure,” not “the experiment's only sample.” Follow with E29 and P01 to show how that association led to a concrete, still-unperformed perturbation.

The project is investigating compatibility, not building a deterministic grammar of VHHs. No new confirmed causal mechanism or validated universal folding probability has emerged. Good visuals should make the positive evidence, revisions and remaining gaps equally understandable.

## 2. Integrate with the actual target artifact

Known older files are `walkthrough/vhh-walkthrough.html`, `AGENTS.md` and `verify.js` under the Research VHH_Designer folder. A newer Structure and Evidence Explorer may be the real target. Inspect the source the user supplies and extend that shell; do not assume the old file is still the latest.

If integrating the older single-file walkthrough, respect its `TABS`/`steps`, pure `stage()` rendering, DOM-dependent `after()`, managed animation cleanup, stable desktop navigation and mobile document flow. The new experiment workspace may need one full scene containing its own library/tree, rather than dozens of top-level tabs. Run and extend the existing verifier.

If integrating the structure explorer, reuse its molecular viewer, sequence selection and evidence drawer components. Add **Experiments** and **Why this experiment?** as two top-level destinations, or as clearly visible subtabs within the existing Evidence section if this avoids overcrowding. Do not bury the tree inside a methods menu.

Do not silently change historical denominators. Preserve older reports as dated history with a visible link to the latest interpretation. The scope and supersession rules are in `CHANGELOG_AND_SCOPE.md`.

Hosted artifacts cannot read local absolute paths. Embed the supplied JSON/PDB strings or import them into the artifact's asset mechanism. Essential molecules and charts should work without live RCSB requests. Local source paths are provenance guidance, not working browser URLs.

## 3. Shared experiment component

Use one reusable `ExperimentDetail` component in both the experiment tab and the tree drawer. This prevents their wording, numbers and status from diverging.

The component has these layers, in this order:

1. **Question and evidence badge.** One short heading, origin, completed/planned status, and measured/predicted/sequence-only label.
2. **Stable annotated sequence.** The real active molecule's sequence, with IMGT numbering and region labels. Hover/click selects the same residue in the molecule. Full residue identities remain available even when the strip wraps.
3. **Model and comparison.** A large ribbon view, with a small number of labeled sticks/atoms at the tested sites. A comparison switch selects actual stored structures or conditions.
4. **Why / What we compared.** Two short captions. State what was held comparable and what was allowed to differ. Do not imply an observational comparison is a randomized intervention.
5. **Result chart and one-sentence result.** Effect sizes with units and interval, counts or actual per-case errors. A null/unknown panel is an intentional result, not a blank rendering failure.
6. **What this does not establish.** One visible sentence; more detail in the evidence drawer.
7. **Next decision.** Links to the experiment nodes this result motivated.

The expanded evidence section includes source report/table, publication links, sample/cohort definition, independent programme/publication count, effect units, CI type, correction family, limitations and date. Keep the concise view readable without requiring this section to be open.

Do not display an arbitrary single “confidence score.” The available evidence dimensions are separate: estimated effect, uncertainty, informative groups, multiplicity, robustness, ancestry/provenance limits and experimental intervention status. An uncalibrated 92% confidence badge would be invented.

## 4. Sequence-first anatomy and model interaction

Use **IMGT** consistently for displayed VHH positions:

| Region | IMGT base positions |
|---|---|
| FR1 | 1–26 |
| CDR1 | 27–38 |
| FR2 | 39–55 |
| CDR2 | 56–65 |
| FR3 | 66–104 |
| CDR3 | 105–117, retaining insertion labels |
| FR4 | 118 onward |

Tetrad = **42/49/50/52** in that order. **55 is FR2; 57 and 62 are CDR2; 66 and 80 are FR3.** C104 and W/F118 flank the CDR3 definition and are excluded from its length. Do not confuse an AIRR junction length, which includes flanking anchors, with CDR3 length.

Every supplied viewer PDB uses **one-based sequential residue indices**, with the IMGT labels in `residues[]`. For example, on 5IMM, **IMGT57 = sequence index52** and **IMGT110 = sequence index102**. A viewer selector for `resi:57` would select the wrong amino acid unless it goes through the mapping. Preserve labels such as 111A/112B exactly. Never sort insertion labels lexicographically to recover sequence order; use `seq_index`.

The first/last-three CDR3 windows refer to sequence order, not three consecutive integer IMGT labels. “N2” in E07 means the second N-terminal CDR3 residue, not an asparagine identity. Explicitly teach this once.

For 5IMM, keep this sequence as the baseline:

`QVQLVESGGGLVQAGGSLRLSCAASGRTFSSYGMGWFRQAPGKEREFVAAIRWNGGSTYYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAAGRWDKYGSSFQDEYDYWGQGTQVTVSS`

It has 125 residues, FERF tetrad, CDR1 `GRTFSSYG`, CDR2 `IRWNGGST`, and 18-residue CDR3 `AAGRWDKYGSSFQDEYDY`. Its nearby engineered comparison 9EZU is **also FERF**, not a FERG example. Use **5IVN** for the FERG/C55 bond scene.

Sequence features are overlapping tracks, not mutually exclusive labels: region fill; tetrad outline/T marker; vernier underline/V marker from the actual existing declared definition; tested-site halo. Do not invent a new vernier list or treat “vernier” as a genetic segment. Germline, region, tetrad, vernier, species, study and clone are different descriptors.

Clicking a residue should display its amino acid, IMGT label, raw index, region, whether coordinates are present, and actual measured/predicted partners. Missing residues remain in the sequence and are visibly unobserved; do not join the ribbon across a large missing segment as if resolved.

## 5. Molecular rendering and coordinate truth

Use the actual supplied PDB strings in `data/molecular_assets.json`. `STRUCTURE_CATALOG.md` lists the assets; `structures/` provides individual files. No mutant structure has been generated for the proposed panel. Show proposed substitutions as positions on the **parent** with a permanent label: **“Parent coordinates; mutant structure unknown.”** Do not change the visible atom names/sidechains and pretend they are measured or newly predicted coordinates.

Use a working molecular viewer already present in the artifact, or a supported molecular WebGL library. Confirm loading, parsing, ribbon creation, residue selection, resizing and teardown before building the surrounding UI. Pin the library version and use its official documented API. PyMOL-style describes the appearance; do not claim native PyMOL runs in a hosted browser.

The coordinate pack has two kinds of entries:

- Archived experimental chains with `atoms`, `residues`, `contacts`, `disulfides`, `pdb_text` and, for 5IMK/L/M/O, separate antigen PDB text. VHH viewer chain is H; the antigen is A and retains source author numbering.
- Benchmark/reconstruction entries with PDB text, sequence maps and stored result metadata. Some IgFold outputs lack most sidechain atoms. The renderer must not invent absent sidechains.

The experimental overlay transformations in `overlays` explicitly use row vectors: `xyz_aligned = xyz @ rotation + translation`. Apply once to the mobile structure. The new benchmark model coordinates are **already aligned to their corresponding experimental references by framework backbone**, so do not realign each CDR3 independently. Aligning loops alone hides placement errors and answers a different question.

Render the chosen molecule in CDR colors. For two-molecule comparison, use one saturated region palette and a clearly labeled translucent/outline comparison, or an explicit model-color mode. A selected overlay must never be visually indistinguishable gray-on-gray. Show a small legend with the actual visible model names. Keep experimental reference and predicted result unmistakable.

Contacts are minimum heavy-atom proximities at a stated cutoff, generally 4.5 Å with local sequence neighbours excluded. Draw connectors between the **actual named atoms** when available. A connector between Cα markers is allowed only if labeled as a navigation aid, not the measured distance. Do not call every close pair a hydrogen bond. For charged pairs, protonation, solvent and energy were not calculated.

Disulfides need separate states: experimental geometrically supported pair; predicted pair; imposed restraint; proposed/unverified bond. Do not auto-draw a bond merely because two cysteines exist. Include SG distance and, where available, angle/torsion/ambiguity flags.

Use a restrained starting orientation: CDR3 at top, framework below, CDR1 and CDR2 distinguishable. Offer Reset, Rotate, Zoom to selection, Show antigen, Sidechains, Contact cutoff and Labels. Default to essential labels only. No uncontrolled auto-spin. A structure loading failure must show an explicit retry/fallback state instead of an empty gray canvas.

## 6. Color system: two meanings, two visual channels

Keep the target artifact's existing region colors consistently across the sequence, ribbon and region charts. The structure-explorer defaults are:

| Molecular feature | Color |
|---|---|
| Framework | slate `#8793A4` |
| CDR1 | teal `#009E8E` |
| CDR2 | royal blue `#3264D9` |
| CDR3 | magenta `#D43B8B` |
| Tetrad sidechain/marker | orange `#E87519` |
| Cysteine sulfur / supported bond | gold `#E6BD26` |
| Selection outline | dark ink `#111827` |
| Antigen context | pale gray `#C7CDD5` |

The older walkthrough uses amber for CDR2. If that is the target, retain that established color throughout rather than mixing schemes between tabs. Tetrad/bond markers must remain distinguishable from region fill.

**Evidence colors belong on graph nodes, borders and badges, not on molecular regions:**

| Meaning | Color and shape | Visible wording |
|---|---|---|
| Literature source | blue `#2359B8`, book/square | Published evidence |
| Project/data-led finding | purple `#7C3DA8`, diamond | Our analysis |
| Broad phenomenon in both | deep teal `#00796B`, double-ring | Literature + our analysis |
| Unsupported or revised hypothesis | orange/vermillion `#C65102`, minus/return arrow | Not supported / Interpretation revised |
| Insufficient overlap or information | slate `#64748B`, question mark | Not enough comparable evidence |
| Proposed experiment | white fill, dashed dark outline | Planned — no results |

Origin and outcome are independent. A failed project test retains a purple origin stripe plus orange status border; an unidentifiable test uses gray status instead. A literature-informed planned experiment has a literature/both badge and a dashed outline. Historical superseded results are muted and link to their successor. Do not make gray mean both “negative” and “not tested.”

Use labels/icons as well as color, sufficient contrast, large click targets and light/dark theme tokens if the existing artifact supports themes. “Both” means the broad phenomenon has prior literature support; it does not imply the exact new adjusted coefficient appeared in a paper. “Our analysis” is not “proven novel.” No node should be titled “completely novel” without a separate novelty assessment.

## 7. The decision-tree tab

The title is **Why this experiment?** It is an evidence/decision map, not a phylogenetic or causal graph. Use the supplied `evidence_graph.json`, rather than reconstructing the story from card order.

Arrange branches left-to-right or top-to-bottom with a clear reading direction:

1. Inherited background & residue52.
2. Similar loops & shared context.
3. Recurring contact surfaces.
4. Cysteine anchors.
5. Which kind of loop shape?
6. Can we trust predicted structures?

Future experiments form a visually distinct rightmost/bottom lane. The default compact view should show the literature starting point, the major test, the latest outcome and the next decision on each branch. Expand to show all cards. Do not show 39 tiny unreadable nodes at once. Provide “Latest findings,” “All tests,” “Negative/revised,” “Insufficient evidence,” and “Planned” filters, plus search by position/model/PDB.

Each finding card is a node. Each node must have a short question/result label, origin stripe, status glyph, and optionally one key effect/count. Avoid coloring node size by p value or using edge thickness to imply causal strength.

Edges are labeled **motivates**, **tests**, **revises**, **requires**, **sensitivity check**, or another supplied relationship. They show the logic behind the work. Because some findings motivated more than one experiment, this is a directed graph displayed as a tree with cross-links; do not duplicate evidence as though there were independent replications. Keep duplicate visual aliases tied to one experiment ID if necessary.

Hovering a node shows a one-sentence summary. Clicking selects it, highlights its parents/children, and opens the right drawer. The selected node stays visible. Closing the drawer restores the same pan/zoom/scroll/expanded branches, not a reset tree. Provide “Previous reasoning step” and “What this led to” links inside the drawer.

**Future outcomes are not completed findings.** The conditional branches under P01 and P05 are dashed and explicitly say “If…”. Do not check them off or color them as supported. Clicking one should open the same planned experiment with its decision section focused. The graph contains no evidence that the proposed thermal cycle succeeded, failed or was ordered.

The JSON's `supersessions` records three especially important transitions: early G52 screen→stricter follow-up; geometric 5IMM/9EZU pair→engineering provenance correction; older training screen→new model-specific exposure audit. These should be visible as interpretive revisions, not quiet replacements.

## 8. Right-hand slide-in panel behavior

On a wide desktop, open a panel about **42–48% of the workspace width**, with a comfortable minimum near 520 px where space permits. Keep the remaining tree usable. Use a visible resize handle or expand-to-full-view action. On a narrow screen, use an accessible full-screen sheet with Back to tree.

The panel contains the shared experiment component, not merely a paragraph. The sequence and molecule appear first, with a small chart below or beside the model. Scroll the panel internally, keep its title/close control visible, and resize the molecular canvas when the panel opens. Avoid initializing a WebGL canvas at zero width while hidden.

Use a short 180–240 ms slide/fade. Preserve camera state per experiment. Stop animations/listeners when a panel or tab closes. Respect reduced motion. Do not continually reload coordinates on every hover. Keyboard users can select nodes, enter the drawer, close with Escape and return focus to the selected node. Use a focus trap only for a truly modal full-screen sheet; the desktop split view should allow keyboard access to both tree and panel.

Deep links should encode experiment ID and view, e.g. `#decision-tree/E22`. Reloading or using Back/Forward should restore a meaningful selected state. Unknown IDs should show a clear fallback, not crash.

## 9. Priority guided story: eight scenes

The full library includes every supplied card. For the guided entry path, use these eight scenes:

| Scene | Visual emphasis | One-line conclusion |
|---|---|---|
| E22: contact surface | 5IMM, highlight57/66; two effect+CI dots | Longer CDR3s contact this surface more often even after the stated controls. |
| E29: local network | R57–D110, then W58 and antigen toggle | A binding change could reflect antigen contact, so folding needs a separate readout. |
| P01: controlled cycle | Four states on the parent; empty result slots | The decisive test is prepared, not performed. |
| E24/E25: G52 | Site52 and same-row ancestry estimates | The lead persists descriptively but is not yet independent or well-supported enough. |
| E26/E27: cysteine revision | C55/C38/CDR3; pooled→species-specific bars | Species, exact location and selection explain much of the apparent switch. |
| E05/E07: context vs geometry | Framework halo, then CDR1 backbone contact | Shared context explains part of sequence similarity; contact location need not fix sidechain identity. |
| E18/E19/E20: model limits | Actual reference/prediction overlays and small error plot | Good scaffolds can hide inaccurate loops, ranking failures or invalid chemistry. |
| E23 + decision tree | Base-angle and midpoint markers, then full map | Different architecture measurements lead to different experiments; the tree makes that reasoning explicit. |

Each scene uses the same four-step rhythm: **question → comparison → result → next test**. Animate the highlight and chart reveal, not an imaginary folding event. Keep explanatory prose to roughly 2–4 short sentences in the basic view.

## 10. Statistics and scientific wording that must remain accurate

Use actual source values rather than rounded prose when plotting. CSV-derived JSON values are strings; convert explicitly. **Empty cells remain missing.** Boolean strings must be parsed, not truth-tested as nonempty text. The compact chart pack excludes larger tables; the ZIP provides originals where available.

For the November30 contact results, there are **262 informative domains**, drawn from a 517-representative known-publication cohort. Sites57/66 have76/78 active publication groups. Estimates are **percentage points per +4 CDR3 residues**, not percent relative change or experimental mutation effects. Partner counts and partner fractions have different units. Six contact tests pass BH; only four probability/count tests pass BY; the two normalized fractions narrowly miss BY.

The13-test follow-up family comprises6contact,1G52 and6cysteine tests. Nucleotide and geometry analyses have separate supplementary families. Correction does not erase hypothesis selection from prior exploration. Confidence intervals are pointwise, not simultaneous. An interval can exclude zero while a conservative p value or support gate fails.

For G52, the current estimate is **+1.743 aa [−.134,+3.621]**, not the older +3.81 screen. The comparison has7active programmes but effective exposure support3.53, below the planned≥4gate. Effective support is a concentration measure, not a donor count or universal degrees-of-freedom formula. Failed support uses p=1 only in multiple-testing bookkeeping: display “insufficient support,” not a measured null p=1.

Study, species, inferred V/J and near-CDR3 redundancy controls do not equal verified germline/donor/clone control. Near-CDR3 connected components use same length and≤1substitution per edge; transitive paths can connect more distant sequences. The analyses are retrospective and not held-out biological replications.

For the new model benchmark, **5cases**, **255generated predictions**, **40classifier scores** are different denominators. Do not present255as independent experimental samples. Its H3 backbone metric differs from the earlier Cα benchmark, so do not put them in a common model-ranking table. Confidence outputs also differ in scale/meaning across models.

9G13 is excluded from active biological analysis because of synthetic provenance. 9EZU is retained only with its engineered-context disclosure. The broader provenance audit is incomplete, so “all other structures are natural” is unjustified.

For the pilot,12proposed independent protein preparations and24proposed technical scans are a **plan**. The independent contrasts would be3preparation-block cycles, not24replicates. Tm nonadditivity is not a ΔG interaction energy, not evidence of a salt bridge alone, and not direct loop-conformation measurement. Existing price/access notes are dated operational snapshots, not live quotes.

## 11. Machine-readable inputs and precedence

| File | Role |
|---|---|
| `data/experiments.json` | Canonical card IDs, questions, comparisons, results, caveats, visual specification, sources and next steps. |
| `data/evidence_graph.json` | Node origin/status, reasoning edges, pending future decisions and supersessions. |
| `data/molecular_assets.json` | PDB strings, sequence maps, atoms/contacts where available, stored benchmark metadata and overlay transforms. |
| `data/chart_tables.json` | Compact CSV tables embedded as string-valued rows, each with its original source path. |
| `data/source_index.json` | Included original reports, figures and tables. |
| `data/literature.json` | Citation URLs, supported scope and access qualification. |
| `data/proposed_variants.json` | 20candidate entries and the four-variant subset, all with explicit parent/untested status. |
| `FINDINGS_AND_STORYBOARDS.md` | Human-readable form of every card. |
| `CHANGELOG_AND_SCOPE.md` | Cutoff, coverage and corrections to older conclusions. |

The new summary cards determine the current interpretation. Original dated reports supply detail and historical estimates; stronger older wording must not override the explicit revisions. Never silently rewrite an original report. Figures may use older palettes; redraw them into the consistent new system using underlying data, and retain source exports in the evidence panel.

No bulk sequence catalogue or large model-weight archive is needed to build this interface. No new inference run is requested. Molecular assets are compact selected examples and do not replace the analysis cohorts. In the upload UI, report which optional source tables have actually loaded.

## 12. Acceptance checks before handing back the artifact

- Every graph node opens the correct experiment card in the right-hand panel; every “next” link resolves.
- Future conditional branches remain pending. No proposed assay has fabricated result bars or “completed” labels.
- Tree position/expanded branches survive drawer open/close; keyboard and mobile navigation work.
- All supplied molecules load, show visibly colored CDRs, rotate, resize and reset. Loading errors are legible.
- Clicking IMGT57/110 on5IMM selects R/G-target and D/N-target positions correctly: raw52/102. Sequence and viewer selections agree for insertion labels too.
- 5IMM–9EZU overlay uses the supplied framework transform once. Benchmark overlays keep their stored common frame. No target-loop fitting hides prediction error.
- 5IVN has measured C55–C110 SG proximity≈2.054 Å;5IMM R57–D110≈2.810 Å. Atom distances come from coordinates, not schematic Cα links.
- Antigen is actually present when toggled, properly identified human vs mouse, with its numbering labeled author rather than IMGT.
- Contact cutoff, atom subset, provenance and measured/predicted state are visible; missing sidechains are not invented.
- Every chart has correct units, denominator, uncertainty and source. Missing/non-estimable values are never numeric zero.
- The current G52/cysteine interpretations supersede older claims, and broad literature support is not mislabeled exact discovery novelty.
- No local absolute paths or live API authentication are required for essential views. Offline/hosted import behavior is tested in the actual target environment.
- Reduced motion, focus behavior, readable legends and clear colors are verified.

Return the updated artifact/source with a short account of what was implemented and actually tested. If the runtime cannot support the molecular viewer, preserve a working standalone export and an honest fallback; do not call a static image rotatable or claim interaction tests that were not run.
