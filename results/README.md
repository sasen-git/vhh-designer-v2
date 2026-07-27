# Results

Published result tables from a three-round design campaign against one target
domain. **All identifiers are aliased and all sequences are withheld** — see the
IP note at the bottom of the top-level README.

| File | Rows | Contents |
|---|---|---|
| `round1_complex_metrics.csv` | 60 | Per-model complex-prediction metrics. 5 designs × 2 antigen constructs × 2 engines (Protenix returns 5 samples/job, Boltz 1). |
| `round1_engine_consensus.csv` | 5 | The cross-engine, cross-construct ipSAE/LIS comparison that showed the two engines disagree. |
| `round1_paratope_prodigy.csv` | 30 | PRODIGY ΔG/K_d plus the CDR-vs-FR2-face contact breakdown, per model. |
| `round2_binding_screen.csv` | 8 | Round-2 candidates: fold confidence, naturalness, affinity, paratope composition. |
| `round3_master_summary.csv` | 11 | Headline table — 10 designs plus the parent baseline, every metric in one place. |
| `metric_legend.csv` | — | **Read this first.** For every metric column: the exact tool that produced it, what it means, and which direction is better. |

## Aliases

| Alias | Meaning |
|---|---|
| `PARENT` | The parent VH domain, scored through the identical pipeline as the baseline to beat |
| `R1-A` … `R1-E` | Round 1 — five camelization strategies sharing identical CDRs, differing only in framework. The same alias refers to the same molecule across all three round-1 tables. |
| `R2-01` … `R2-08` | Round 2, ranked by paratope quality |
| `R3-01` … `R3-10` | Round 3, ranked by paratope quality |
| `M1` … `M4` | Framework hallmark motif classes. **`M2` is the un-camelized wild-type framework** carried by the parent, not a camelization strategy. |

## Reading the numbers

- **`binding_dG_kcalmol` / `dG`** — more negative is stronger. A **ranking signal, not a calibrated affinity**; do not compare across models or treat as a measured K_d.
- **`cdr_contact_frac` / `cdr_frac`** — fraction of the binder's interface contacts coming from CDR loops. Higher is better; this is the primary quality axis.
- **`fr2face_contact_frac` / `fr2face_frac`** — fraction from the former light-chain (FR2) face. Lower is better. A high value flags the camelization docking artifact, where the predictor has docked the antigen onto the engineered framework face instead of the CDRs.
- **`patch_score`** — exposed hydrophobic patch on that same face. Lower is a cleaner, less aggregation-prone surface.
- **`complex_iptm`, `ipsae_*`, `pdockq*`, `lis`** — interface confidence from the co-folding engines. Higher is better, but round 1 showed these disagree between engines; treat cross-condition agreement as the signal rather than any single value.

**Everything here is predicted. In vitro validation is pending.**
