# Documentation

| File | Contents |
|---|---|
| `VERSION_HISTORY.md` | Changelog across all designer versions, plus the post-v9.1 scoring and correctness work |
| `vhh-pipeline.html` | Interactive pipeline schematic — every stage, every hard gate, and what failing each gate does |
| `figures/` | Figures used in the top-level README |
| `archive/` | Historical project-metrics charts and the superseded explainer images that the schematics replaced |

## Figures

All original artwork on one shared style system (`tools/figure_style.py`), so
the colour semantics are identical in every figure: **aqua = CDR loops**,
**orange = former-VL (FR2) face**, grey = other framework, blue = target.

Regenerate with `tools/render_schematics.py` (explainers) and
`tools/render_readme_figures.py` (results). Structures appear under cohort
aliases only; no sequence or identifier is embedded in any figure.

| Figure | Shows |
|---|---|
| `figures/schematic_formats.png` | IgG vs. camelid heavy-chain antibody vs. VHH, with masses |
| `figures/schematic_conversion.png` | Why VH→VHH conversion is hard, in three stages |
| `figures/schematic_anatomy.png` | IMGT domain map with FR2 expanded to the hallmark tetrad |
| `figures/schematic_pipeline.png` | The pipeline as a loop, with the feedback arc into generation |
| `figures/fig1_structures.png` | Monomer fold, co-folded complex, and CDR-driven contact map for a lead design |
| `figures/fig2_tradeoff.png` | Paratope quality vs. predicted binding energy, against the parent baseline |
| `figures/fig3_paratope.png` | Share of interface contacts from CDRs vs. the former-VL FR2 face |
| `figures/fig4_iteration.png` | Round 2 vs. Round 3 — the winning framework class re-generated |
