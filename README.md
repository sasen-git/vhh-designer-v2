# VHH-Designer

**A constrained, evaluation-driven framework for antibody-to-nanobody conversion**

Strategy & system design by Sasen Efrem; implementation developed with Claude

![Version](https://img.shields.io/badge/designer-v9.1-blue)
![Python](https://img.shields.io/badge/python-3.8+-green)
![Sequences](https://img.shields.io/badge/training%20data-12M%20sequences-orange)
![Status](https://img.shields.io/badge/in%20vitro-validation%20pending-lightgrey)

## Overview

VHH-Designer is a research framework for converting conventional antibodies (VH) into camelid-like single-domain antibodies (VHH/nanobodies) using **statistical patterns** derived from large-scale natural repertoires (approximately 12 million sequences that were manually compiled).

Rather than unconstrained sequence generation, the system emphasizes **disciplined exploration**: selectively mutating framework residues while preserving CDR binding loops, enforcing biological invariants, and evaluating outcomes through staged control tracks.

Design decisions throughout the system prioritize interpretability, traceability, and bounded optimization, ensuring that generated candidates remain evolutionarily plausible and biologically coherent.

## Why VHH's (Nanobodies)?

Conventional antibodies are large (~150 kDa), multi-chain molecules that require mammalian expression systems, cold-chain storage, and cannot reach many drug targets buried in protein cavities. Nanobodies solve these problems across the board:

![Three antibody formats compared: conventional IgG, camelid heavy-chain antibody, and a single VHH domain, with masses](docs/figures/schematic_formats.png)

- **Small size (~15 kDa)** — penetrate dense tissues like solid tumors far more effectively, can cross blood-brain barrier, and clear rapidly from circulation, making them ideal for imaging and diagnostics
- **Cryptic epitope access** — reach enzyme active sites, GPCR clefts, and viral canyon regions that conventional antibodies simply cannot
- **Exceptional stability** — often retain function after heating to 60–80°C or exposure to harsh pH conditions
- **Simple, cheap production** — single-domain architecture enables expression at scale in bacterial or yeast systems at a fraction of conventional antibody manufacturing costs
- **Modular engineering** — simple genetic format makes them trivial to build into multivalent constructs, bispecifics, or fusions with enzymes, toxins, or half-life extension domains

## The Problem

Nanobodies occur naturally in camelid species (llamas, alpacas, camels) as part of heavy-chain-only antibodies (HCAbs) — antibodies that lack a light chain entirely. **This is what makes them special: evolution has already solved the problem of creating stable, functional single-domain binders**. The standard route to nanobody discovery involves immunizing a camelid, building a phage display library from its HCAb repertoire, and panning for binders — a process that yields nanobodies already optimized for solo stability.

But what if your best binder came from a conventional IgG campaign — a mouse hybridoma, a human phage library, or a clinical-stage antibody? **Converting a conventional VH into a nanobody format is a fundamentally harder problem, because that VH was never meant to work alone.** It evolved to pair with a light chain: the VL buries ~800 Å² of hydrophobic surface on the VH framework, and removing it exposes residues that cause aggregation, misfolding, and loss of function. Historically, VH→VHH conversion has been:

- **Manual and expert-driven** — requiring case-by-case structural analysis to identify which framework residues to mutate, often guided by a single researcher's intuition
- **Limited to generic rules** — a handful of "universal" hallmark substitutions (e.g. V42F, G49E) applied identically regardless of CDR context, ignoring the diversity of natural VHH scaffolds
- **High failure rate** — most attempts produce insoluble or non-functional variants, with no systematic way to predict which mutations will rescue stability
- **Inaccessible** — effectively restricted to a small number of labs with deep structural biology expertise and camelid immunization infrastructure

![Why VH to VHH conversion is hard: the light chain buries the VH framework face, removing it exposes a hydrophobic surface, and camelization rebuilds that face](docs/figures/schematic_conversion.png)

## What VHH Designer Does

VHH Designer takes a data-driven approach: it learns which framework mutations naturally accompany specific CDR features across **large VHH-enriched repertoires (about 12 million archived records)**, then applies **hallmark-specific vernier consensus patterns** to propose conventional VH conversions while preserving CDR amino-acid sequences. Framework changes can still alter loop conformation, affinity, and specificity; soluble folding and retained binding require experimental validation. This makes VH→VHH conversion **systematic, reproducible, and accessible** to any lab.

![Anatomy of a VHH domain in IMGT coordinates, with FR2 expanded to show the four hallmark substitutions](docs/figures/schematic_anatomy.png)

---

# Worked campaign: design through structural evaluation

The sections below walk a real three-round campaign against one target domain, end to end.

> **Sequences and identifiers are withheld.** Designs appear as cohort aliases (`R1-A`, `R3-07`, `PARENT`) and hallmark motif classes (`M1`–`M4`). Amino-acid sequences and predicted structure files are proprietary and excluded from this repository. Every number below is real and reproducible from the pipeline.

## The final design package

![Predicted structures for a lead design: monomer fold, co-folded complex with the target domain, and the CDR-driven contact map](docs/figures/fig1_structures.png)

**A** — the model predicts a single-domain structure; experimental stability has not been established. The three CDR loops (aqua) sit at one end; the former light-chain interface (orange) is on the opposite face, which is where camelization needs it to be.
**B** — the same design co-folded with its target domain (blue).
**C** — every contact the design makes with the target, coloured by where on the binder it originates. Contacts cluster in the CDR loops, not on the engineered framework face. **That is the result that matters**, and the next section explains why.

## The failure mode this pipeline exists to catch

Camelization changes the framework around the former light-chain interface. Predicted complexes can place antigen on this surface, which warrants inspection against the intended epitope, parent pose, steric clashes, and accessibility.

Framework contacts also occur in authentic VHH binding interfaces. FR2 contact fraction alone cannot identify a docking artifact, and CDR contact percentage is a descriptive feature rather than a validated binding-quality score. The historical campaign below used this heuristic; its numerical tables are retained unchanged. See the [scientific review](docs/reviews/2026-11-20-review.md) for the evidence and limitations.

## Local verification and structure pilot

**Local data library:** [storage, access and analysis guide](analysis/data_library/README.md).
The noncommercial acquisition queue includes the annotated releases and original
sequencing reads. Compressed originals, checksums, source licenses and study
provenance are retained outside Git, with compact query tables and a separate
held-out study pool. Live transfer progress is in the local `data_library/STATUS.md`.

The November 2026 correctness pass fixes numbering, resume accounting, family rules, missing-score handling, stable score scaling, reproducibility, selection, and output provenance. See [verification notes](docs/reviews/2026-11-20-fixes.md) and the [small local NanoBodyBuilder2 benchmark](benchmarks/nanobodybuilder2/README.md).

The [expanded 33-case NanoBodyBuilder2–IgFold comparison](benchmarks/structure_comparison/README.md) is complete. The [interactive walkthrough](docs/walkthrough/vhh-walkthrough.html) and [new pattern evidence explorer](analysis/pattern_discovery/explorer.html) are local, editable artifacts. The [pattern analysis](analysis/pattern_discovery/README.md) re-numbers all 12.05 million recovered archive rows and tests framework/CDR associations across seven source studies; the [research review](analysis/pattern_discovery/RESEARCH.md) evaluates recent methods.

**Corrected rule review:** [review-only bundles and comparisons](analysis/rule_regeneration/README.md) have now been regenerated from insertion-aware annotations and checked across 3.57 million sequence-group representatives in seven studies. The [visual report](analysis/rule_regeneration/report.html) shows annotation effects, source consistency and a new three-way association; the [general-mathematics review](analysis/rule_regeneration/MATH_RESEARCH.md) covers methods beyond sequence research. The designer still uses its historical bundles pending review. Neither repertoire frequencies nor the retrospective validation establish folding probabilities. No new prediction scores were added.

Work in this local checkout for analysis and tests. Commit useful milestones and push when you want to back them up or share them; no push is needed for each local analysis. Environments, model weights, and run directories are ignored by Git.

## Pipeline

![The pipeline as a loop: a design lane feeding an evaluation lane, with the winning framework class feeding back into generation](docs/figures/schematic_pipeline.png)

Two lanes — design, then evaluation — and a feedback arc. The arc is the part that matters: evaluation does not merely rank a panel, it decides which framework class the **next** round is generated from.

The historical structure-prediction runs used an internal GPU job service. Local PRODIGY analysis does not transmit structures; remote folding explicitly transmits submitted sequences to the configured service.

## Round 1 — five strategies, two engines, two target constructs

| | |
|---|---|
| **Tools** | VHH Designer v9.1 → **Boltz** + **Protenix** co-folding |
| **Input** | One parent VH domain; a 597-candidate generated panel narrowed to 5 finalists |
| **Design** | 5 candidates × 2 antigen constructs (full ectodomain 403 aa; membrane-distal V-domain 104 aa) × 2 engines |
| **Produced** | `results/round1_complex_metrics.csv` — 60 scored models (50 Protenix at 5 samples/job, 10 Boltz)<br/>`results/round1_engine_consensus.csv` — the cross-condition comparison |

The five finalists carried **identical CDRs** and differed only in framework strategy, which isolates the camelization variable cleanly.

Interface confidence (ipSAE) across all four conditions:

| design | V-domain / Boltz | V-domain / Protenix | full / Boltz | full / Protenix |
|---|---|---|---|---|
| R1-A | 0.24 | 0.33 | 0.47 | 0.00 |
| R1-B | 0.38 | 0.56 | 0.00 | 0.48 |
| R1-C | **0.84** | **0.26** | 0.59 | 0.00 |
| R1-D | 0.69 | 0.34 | 0.78 | 0.72 |
| R1-E | 0.42 | 0.30 | 0.45 | 0.43 |

**What it told us:** the engines disagree badly. `R1-C` is the best candidate in the set on Boltz and near-worthless on Protenix — a 3.2× disagreement on identical input. Zeros mean an engine found no confident interface at all. Only `R1-D` holds up across all four conditions.

**Decisions taken:** (1) standardise on the 104 aa V-domain, since the full ectodomain adds ~300 residues that dilute the interface signal; (2) stop trusting any single interface score and build an orthogonal, mechanistically interpretable check.

## Round 2 — the orthogonal check

| | |
|---|---|
| **Tools** | **PRODIGY** (ΔG / K_d from contacts) × **AntPack** (IMGT numbering) — both fully local |
| **Input** | Boltz co-folded complexes |
| **Produced** | `results/round1_paratope_prodigy.csv`, `results/round2_binding_screen.csv` |

Rather than accept ΔG, every intermolecular contact is traced to its binder-side residue, mapped to an IMGT position, and classified as **CDR**, **former-VL (FR2) face**, or other framework. The output is a paratope composition, not just an energy.

**What it told us** — three designs, two of them with strong ΔG:

| design | ΔG (kcal/mol) | K_d | CDR contacts | FR2-face contacts | verdict |
|---|---|---|---|---|---|
| R2-04 | **−13.05** | **0.3 nM** | 46% | 16% | strongest affinity, but under half the paratope is CDR |
| R2-07 | −9.77 | 67.7 nM | 32% | 22% | substantial framework contact |
| R2-01 | −10.62 | 16.3 nM | **57%** | 16% | genuine CDR-driven binding |

On affinity alone `R2-04` wins by 50-fold and you advance it. Its interface is substantially the engineered framework face — a pose requiring independent epitope and geometry checks.

## Round 3 — focused redesign against a measured baseline

| | |
|---|---|
| **Tools** | Full stack: Designer → ESM2 → ESMFold (+SASA) → Boltz → PRODIGY + AntPack |
| **Input** | 500 requested candidates on the best-performing hallmark class; ~380 generated and fully scored |
| **Produced** | `results/round3_master_summary.csv` (10 designs + parent), `results/metric_legend.csv` |

Two things made this round decisive.

**A baseline.** The parent VH was co-folded and scored through the *identical* pipeline. Predicted ΔG is a ranking signal, not a calibrated measurement, so a candidate's number means nothing until you know what the molecule you are trying to beat scores. Parent: **ΔG −11.34, K_d 4.8 nM, 61% CDR, 11% FR2-face**.

**Historical ranking used CDR-contact fraction first and estimated affinity second.** That exploratory ordering is not a validated measure of paratope quality; new screens retain input order by default.

### Closing the loop

Round 3 was not a fresh guess. Round 2 had screened eight designs spanning three
framework motif classes, and the result was lopsided:

| framework class | designs | mean CDR contact | best |
|---|---|---|---|
| **M1** | 3 | **54.5%** | **57%** |
| M3 | 1 | 45.6% | 46% |
| M4 | 4 | 34.0% | 38% |

`M1` took the top three places outright. `M4` was half the panel and never passed
38% — those designs were binding substantially through the engineered framework
face, which was treated as an artifact hypothesis in that exploratory campaign.

So the winning class was fed back to the top of the pipeline and **500 fresh
candidates were generated on that framework alone**. Every Round 3 design is
`M1`. The panel moved as a whole, and the best design improved by ten points:

![Round 2 versus Round 3 paratope quality, showing the winning framework class selected and re-generated](docs/figures/fig4_iteration.png)

That is the loop in one picture: **57% → 67%** best CDR engagement, and three
Round 3 designs now sit past the parent baseline on paratope quality — where
Round 2 had none.

## Results

![Scatter of paratope quality against predicted binding energy; the quadrant better than the parent on both axes is empty](docs/figures/fig2_tradeoff.png)

![Stacked composition bars showing the share of interface contacts from CDRs, other framework, and the former-VL FR2 face, for the parent and ten designs](docs/figures/fig3_paratope.png)

### The headline finding

**No candidate yet beats the parent on both axes simultaneously.**

- Best affinity among designs is **ΔG −13.05 / K_d 0.3 nM** — a 16-fold apparent gain — but at **46% CDR**, well below the parent's 61%. Much of that gain is framework interface.
- Best paratope quality is **67% CDR**, modestly above parent — but at **K_d 28 nM**, roughly 6× weaker.
- Five designs reach single-digit-nanomolar predicted affinity **and** ≥52% CDR-driven contact, at monomer pLDDT 84–88, with a *cleaner* predicted hydrophobic face than the parent (patch score 0.037–0.040 vs. parent 0.071).

That is a useful negative result, and it is only visible because both the paratope decomposition and the parent baseline exist. Ranking on ΔG alone would have declared victory in Round 2.

The ten Round 3 designs are the strongest package so far: better than the parent on the aggregation metric, comparable on fold confidence, and CDR-driven at the interface. Whether any of it survives contact with reality is now an empirical question.

> ### In vitro validation pending
> Every number in this repository is a **prediction**. PRODIGY ΔG is a ranking signal and is explicitly not calibrated to measured affinity — see `results/metric_legend.csv`, which states the direction and provenance of every column. Expression, thermostability, and binding kinetics (SPR/BLI) are the next step. **No design here should be treated as validated until that data exists.**

---

## Design Philosophy: Safety, Constraints, and Discernment

VHH-Designer was intentionally built with explicit constraints, staged exploration, and built-in evaluation checkpoints to prevent uncontrolled or aberrant optimization.

Instead of maximizing generative breadth, the framework prioritizes:

- Bounded exploration over brute-force generation
- Progressive capability evaluation rather than end-to-end optimization
- Early surfacing of failure modes through explicit controls and preservation of biological invariants
  - Controls define the minimum viable perturbation. Track 0 asks: *if I change almost nothing, does the system still behave coherently?* That question matters because:
    - If small changes already cause instability, the system is fragile
    - If small changes produce large, unexplained effects, assumptions are wrong
    - If controls fail, optimization is meaningless
  - Controls and slowly-evolving tracks surface what might break the system, early
- Key architectural choices — such as immutable control tracks, scaffold-specific exclusion rules, and hallmark-aware mutation logic — were chosen to avoid overgeneralization and to distinguish genuine biological signal from statistical coincidence.

The goal is not autonomous design, but legible, stress-tested scientific exploration that supports downstream human judgment and validation.

The paratope decomposition described above is this philosophy applied to structural evaluation: rather than trusting the headline metric, build the check that can prove it wrong, and report the answer even when it is negative.

## Scope and Non-Goals

This framework intentionally avoids:

- Fully autonomous or end-to-end optimization without intermediate evaluation
- Direct synthesis or deployment recommendations
- Inference of biological activity beyond structural and statistical plausibility

Generated sequences are not intended for experimental use without *independent review and validation*. Design constraints are chosen conservatively to limit extrapolation beyond observed biological distributions.

## Key Features

- **Hallmark-based classification**: 128 distinct VHH subfamilies identified by tetrad positions (42, 49, 50, 52)
- **Track system**: Systematic experimental design with controls (T0) and optimization tiers (T1–T4), plus paired patch-repair tracks
- **ESM2 scoring**: Protein language model integration for naturalness assessment, framework-only by default
- **Structural scoring**: ESMFold pLDDT by region, plus an exposed-hydrophobic-patch term from the same fold
- **Binding evaluation**: PRODIGY ΔG/K_d with a CDR-vs-framework paratope breakdown, run entirely locally
- **CDR preservation**: Maintains binding loops while converting framework
- **Multi-scaffold support**: Original framework retention + Universal scaffold grafting

## The Science

### What Makes VHH Different from VH?

| Position (IMGT) | Human VH | Camelid VHH | Function |
|-----------------|----------|-------------|----------|
| 42 | Conserved | F or Y | Hydrophobic core |
| 49 | G | E, Q, or K | Solubility |
| 50 | L | R | **Critical** — removes VL dependency |
| 52 | W | G or L | CDR3 packing |

### Track System

| Track | Purpose | Mutations | Use case |
|-------|---------|-----------|----------|
| **T0** | Controls | 0–5 | Test fundamental compatibility |
| **T1** | Vernier probes | Single | Identify critical positions |
| **T2** | Motif pairs | 2–3 | Test co-occurring patterns |
| **T3** | Motif triplets | 3–5 | Larger structural motifs |
| **T4** | Optimized | 8–20 | Production candidates |
| **R / R\*** | Patch repair | +1–9 | Reduce exposed hydrophobic face; **paired with its own unrepaired control** |

Tracks R and R\* exist because camelization creates the aggregation-prone face described above. R works from sequence consensus; R\* reads back the positions the *predicted structure* actually reported exposed and apolar, and repairs only those. In both, the unrepaired parent stays in the panel so every repair is a matched experiment.

## Data Foundation

| Source | Sequences | Description |
|--------|-----------|-------------|
| INDI_NGS | 10.7M | High-throughput camelid repertoires |
| OAS_Camel | 1.36M | Observed Antibody Space camelid subset |
| **Total** | ~12M | Deduplicated, IMGT-numbered |

## Key Discoveries

1. **128 hallmark families** enumerated with sequence counts
2. **Hallmark-specific vernier preferences** (not just family-level)
3. **Position 50 L→R predicts CDR3 charge characteristics**
4. **YQRL paradox** solved with track-based experimental design
5. **Cysteine classification** requires position-based (not count-based) logic
6. **Predicted affinity alone is an unsafe ranking signal** for camelized designs — contact location should be examined alongside epitope evidence, pose geometry, and replicate predictions

## Project Structure

```
vhh-designer/
│
├── vhh_designer/designer.py        Design engine (v9.1) — generation, scoring, panel selection
├── analysis/                       Rule base + vernier archetypes, shard annotation
├── database/                       NPZ repertoire scanning
├── utilities/                      IMGT numbering, CDR extraction, DNA translation
├── visualization/                  MSA and alignment rendering
│
│  ── structural evaluation layer ──
├── esmfold_heimdall.py             Structure-service client; requests is the only dependency
├── fold_complex_heimdall.py        Complex co-folding (Boltz / Protenix / AlphaFold)
├── run_designer_heimdall_esmfold.py  Routes the designer's folding backend to a GPU service
├── evaluate_binding_prodigy.py     PRODIGY ΔG/Kd + CDR-vs-FR2 paratope decomposition (local)
├── screen_binding.py               End-to-end screen: co-fold, score, rank vs. a baseline
│
├── models/                         Trained epistasis / correlation models, analysis snapshots
├── data/                           Input sequences, NPZ databases, external datasets
├── results/                        Aliased, sequence-free result tables + metric legend
├── tools/                          Repo maintenance and QC scripts
├── docs/                           Guides, changelogs, pipeline schematic, figures
└── archive/                        Superseded designer versions (v2 → v9.1), historical
                                    analysis scripts, and prior working directories
```

Large binaries, model weights, raw sequence data, and predicted structures are excluded from version control — see `.gitignore`.

### Notable engineering

- **`esmfold_heimdall.py`** reaches the internal GPU service with `requests` as its only dependency, deliberately bypassing a heavyweight platform SDK install. It reimplements the service's own "latest usable worker version" resolution — including a filter for a known upstream version-naming defect — and submits every job before polling any, so the cluster runs them concurrently.
- **`run_designer_heimdall_esmfold.py`** substitutes the design engine's entire structure-prediction backend by subclassing and method wrapping, with no fork of the 7,600-line engine. Folds are content-addressed and cached on disk, which is what made three iterations of a 380-candidate panel affordable: fresh folds fell 273 → 222 → 217 across reruns while cache hits rose 37 → 86 → 91.
- **`screen_binding.py`** submits the whole batch up front, polls under a single wall-clock deadline, and **explicitly cancels** anything still pending, so a hung job cannot keep holding a GPU on shared infrastructure.
- **`evaluate_binding_prodigy.py`** identifies which chain is the binder by antibody numbering rather than chain order, so identical code works on output from different prediction engines.

## Quick Start

```bash
pip install -r requirements.txt

# point the structure client at your prediction service
export HEIMDALL_BASE_URL='https://<your-service-host>'

# 1. generate + score a panel (folding served by the GPU service)
python run_designer_heimdall_esmfold.py \
    --sequence <parent VH sequence> \
    --rules analysis/analysis_rules_v7.json \
    --archetypes analysis/analysis_vernier_archetypes_v7.json \
    --use-patch-score --repair-from-structure \
    --output-dir results/my_run

# 2. co-fold the top candidates with the target and score binding
python screen_binding.py \
    --candidates results/my_run/top_candidates.json \
    --target target_domain.fasta \
    --engine boltz --rank cdr \
    --out-dir results/my_run

# 3. or score existing complexes directly
python evaluate_binding_prodigy.py --dir results/my_run/complexes --out paratope.csv
```

To run the design engine standalone (folds locally; needs a GPU to be practical at panel scale):

```bash
python vhh_designer/designer.py \
    -i input.fasta \
    --rules analysis/analysis_rules_v7.json \
    --archetypes analysis/analysis_vernier_archetypes_v7.json \
    --n-generate 100000 --n-select 192
```

## Method notes and limitations

- **Predicted ΔG is uncalibrated.** Treat it as an ordering, never as an affinity.
- **Co-folding engines disagree.** Round 1 measured this directly. A single engine's confidence score is not evidence; agreement across engines and constructs is the usable signal.
- **The aggregation metric is a proxy.** Exposed hydrophobic patch area predicts aggregation risk; it does not measure it.
- **Motif class `M2` is the un-camelized wild-type framework** carried by the parent, not a camelization strategy.
- The paratope decomposition measures where contacts fall in a *predicted* complex. It can flag poses for review; it does not establish whether a pose is an artifact or confirm the epitope.

## Toolchain

**Structure prediction** ESMFold / ESMFold2, Boltz 2.2.1, Protenix · **Sequence models** ESM2 (PyTorch, Transformers) · **Antibody numbering** AntPack, ANARCI (IMGT) · **Biophysics** PRODIGY, Biopython (`Bio.PDB`, Shrake-Rupley SASA), FreeSASA, Kyte-Doolittle hydropathy, Tien et al. (2013) reference SASA · **Interface metrics** pLDDT, pTM, ipTM, PAE, pDockQ, pDockQ2, ipSAE, LIS · **Infrastructure** internal GPU job API, MMseqs2 MSA service with content-addressed caching, blob artifact storage.

## Code Evolution

| Phase | Dates | Versions | Focus |
|-------|-------|----------|-------|
| Database Building | Oct–Nov 2025 | scanner v1-6 | 12M sequence curation |
| Statistical Discovery | Nov–Dec 2025 | epistasis v1-2 | Hallmarks, compensation rules |
| Designer Development | Jan 2026 | v2–v8 | Track system, scoring |
| Production Release | Feb 2026 | v9.0–9.1 | Scoring fix, documentation |
| Structural Evaluation | Jul 2026 | post-v9.1 | Co-folding, paratope decomposition, patch repair |

**Total: 45 versions, 540 → 7,664 lines of code**

See [archive/DEVELOPMENT_LOG.md](archive/DEVELOPMENT_LOG.md) for the full journey.

## Documentation

- [Cross-database inventory and framework diversity](analysis/library_diversity/results/README.md) — exact sequence deduplication, retained provenance and assays, source contributions, and conditional repertoire-coverage estimates
- [docs/VHH_DESIGNER_ULTIMATE_GUIDE.md](docs/VHH_DESIGNER_ULTIMATE_GUIDE.md) — complete technical reference
- [docs/VERSION_HISTORY.md](docs/VERSION_HISTORY.md) — changelog, including the post-v9.1 scoring and correctness work
- [docs/vhh-pipeline.html](docs/vhh-pipeline.html) — interactive pipeline schematic; every stage and hard gate
- [results/README.md](results/README.md) — what each result table contains and how to read it
- [archive/DEVELOPMENT_LOG.md](archive/DEVELOPMENT_LOG.md) — project evolution and key discoveries

## Authorship & Attribution

**Scientific strategy, system design, and evaluation framework:** Sasen Efrem
**Implementation and iterative development:** Claude (LLM-assisted coding)

This project reflects a collaborative workflow in which human scientific judgment defined constraints, safeguards, and evaluation logic, with AI used as an implementation accelerator rather than an autonomous designer.

## License

MIT

---

<sub>Designed sequences, predicted structure files, and target identity are proprietary and excluded from this repository by design — predicted PDB files encode the full sequence in their ATOM records, so structures are withheld alongside sequences. Published result tables carry aliased identifiers and numeric results only.</sub>
