# VHH Designer

**Converting a conventional antibody heavy chain into a single-domain nanobody — and proving the result computationally before spending wet-lab budget.**

![Version](https://img.shields.io/badge/designer-v9.1-blue)
![Python](https://img.shields.io/badge/python-3.8+-green)
![Training data](https://img.shields.io/badge/statistical%20basis-12M%20camelid%20sequences-orange)
![Status](https://img.shields.io/badge/in%20vitro-validation%20pending-lightgrey)

This repository holds a design engine and an evaluation pipeline for **camelization**: taking an antibody VH domain that normally requires a light-chain partner, and re-engineering its framework so it folds, stays soluble, and binds as a stand-alone ~13 kDa domain.

Generation is guided by statistical patterns from ~12 million natural camelid VHH sequences. But the part worth reading about is the **falsification layer** — checks built specifically to catch the failure mode where a design looks excellent to a structure predictor while being biophysically worthless.

> **Sequences and identifiers are withheld.** Designs appear as cohort aliases (`R1-A`, `R3-07`, `PARENT`) and framework motif classes (`M1`–`M4`). Amino-acid sequences and predicted structure files are proprietary and excluded. Every number below is real and reproducible from the pipeline.

---

## The final design package

![Predicted structures for a lead design: monomer fold, co-folded complex with the target domain, and the CDR-driven contact map](docs/figures/fig1_structures.png)

**A** — the design folds as a stable single domain. The three CDR loops (orange) sit at one end; the former light-chain interface (green) is on the opposite face, which is where camelization needs it to be.
**B** — the same design co-folded with its target domain (blue).
**C** — every contact the design makes with the target, coloured by where on the binder it originates. Contacts cluster in the CDR loops, not on the engineered framework face. **That is the result that matters**, and the next section explains why.

---

## The problem this pipeline exists to solve

Camelization works by mutating the framework face where the light chain used to pack — principally the four hallmark positions below. Doing that necessarily creates a **novel, exposed, partly hydrophobic surface** on the side of the domain.

| Position (IMGT) | Human VH | Camelid VHH | Function |
|---|---|---|---|
| 42 | Conserved | F or Y | Hydrophobic core |
| 49 | G | E, Q, or K | Solubility |
| 50 | L | R | **Critical** — removes VL dependency |
| 52 | W | G or L | CDR3 packing |

A structure predictor asked to dock the antigen will happily place it **on that new surface**, because it resembles the light-chain interface it replaced. The output is a predicted complex with an excellent interface score and a strong predicted binding energy — for a molecule that does not bind through its CDRs at all, and in the lab would more likely aggregate than work.

So a pipeline that ranks candidates on predicted affinity alone does not merely fail to help. **It actively selects the worst molecules**, because the strongest artifact interfaces produce the best scores. Guarding against that drives every decision below.

---

## Pipeline

```mermaid
flowchart TD
    A["Input: antibody VH domain"] --> B["Number the domain<br/>ANARCI · AntPack — IMGT scheme"]
    B --> C["Generate design space<br/>VHH Designer — hallmark grafting,<br/>vernier + consensus variants"]
    C --> D["Score: three independent lenses"]

    D --> D1["Sequence naturalness<br/>ESM2 masked pseudo-likelihood"]
    D --> D2["Fold confidence<br/>ESMFold — pLDDT by region"]
    D --> D3["Aggregation risk<br/>Shrake-Rupley SASA x hydropathy"]

    D1 --> E["Select panel<br/>track + hallmark quotas"]
    D2 --> E
    D3 --> E

    E --> F["Co-fold with target<br/>Boltz + Protenix"]
    F --> G["Cross-engine consensus<br/>ipTM · ipSAE · pDockQ · LIS"]
    G --> H["Local binding evaluation<br/>PRODIGY delta-G / Kd"]
    H --> I["Paratope decomposition<br/>PRODIGY contacts x AntPack IMGT"]
    I --> J["Rank against parent baseline"]
    J --> K["In vitro validation<br/>PENDING"]

    style K stroke-dasharray: 5 5
```

Structure prediction runs on an internal GPU job service. Binding evaluation runs entirely locally, so no proprietary sequence or structure leaves the machine.

---

## Worked example, stage by stage

A real three-round campaign against one target domain. Each stage lists the tool, the input, what it produced, and what it actually told us.

### Round 1 — five strategies, two engines, two target constructs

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

### Round 2 — the orthogonal check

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
| R2-07 | −9.77 | 67.7 nM | 32% | 22% | largely a framework artifact |
| R2-01 | −10.62 | 16.3 nM | **57%** | 16% | genuine CDR-driven binding |

On affinity alone `R2-04` wins by 50-fold and you advance it. Its interface is substantially the engineered framework face — exactly the artifact this check was built to detect.

### Round 3 — focused redesign against a measured baseline

| | |
|---|---|
| **Tools** | Full stack: Designer → ESM2 → ESMFold (+SASA) → Boltz → PRODIGY + AntPack |
| **Input** | 500 requested candidates on the best-performing hallmark class; ~380 generated and fully scored |
| **Produced** | `results/round3_master_summary.csv` (10 designs + parent), `results/metric_legend.csv` |

Two things made this round decisive.

**A baseline.** The parent VH was co-folded and scored through the *identical* pipeline. Predicted ΔG is a ranking signal, not a calibrated measurement, so a candidate's number means nothing until you know what the molecule you are trying to beat scores. Parent: **ΔG −11.34, K_d 4.8 nM, 61% CDR, 11% FR2-face**.

**Ranking on paratope quality first, affinity second** — a direct consequence of the Round 2 finding.

---

## Results

![Scatter of paratope quality against predicted binding energy; the quadrant better than the parent on both axes is empty](docs/figures/fig2_tradeoff.png)

![Stacked composition bars showing the share of interface contacts from CDRs, other framework, and the former-VL FR2 face, for the parent and ten designs](docs/figures/fig3_paratope.png)

### The headline finding

**No candidate yet beats the parent on both axes simultaneously.**

- Best affinity among designs is **ΔG −13.05 / K_d 0.3 nM** — a 16-fold apparent gain — but at **46% CDR**, well below the parent's 61%. Much of that gain is framework interface.
- Best paratope quality is **67% CDR**, modestly above parent — but at **K_d 28 nM**, roughly 6× weaker.
- Ten designs reach single-digit-nanomolar predicted affinity **and** ≥52% CDR-driven contact, at monomer pLDDT 84–88, with a *cleaner* predicted hydrophobic face than the parent (patch score 0.037–0.040 vs. parent 0.071).

That is a useful negative result, and it is only visible because both the paratope decomposition and the parent baseline exist. Ranking on ΔG alone would have declared victory in Round 2.

The ten Round 3 designs are the strongest package so far: better than the parent on the aggregation metric, comparable on fold confidence, and CDR-driven at the interface. Whether any of it survives contact with reality is now an empirical question.

> ### In vitro validation pending
> Every number in this repository is a **prediction**. PRODIGY ΔG is a ranking signal and is explicitly not calibrated to measured affinity — see `results/metric_legend.csv`, which states the direction and provenance of every column. Expression, thermostability, and binding kinetics (SPR/BLI) are the next step. **No design here should be treated as validated until that data exists.**

---

## Design methodology

### Track system

Candidates are generated across tracks so that a panel contains its own controls rather than only optimised guesses.

| Track | Purpose | Mutations | Use case |
|---|---|---|---|
| **T0** | Controls | 0–5 | Test fundamental compatibility |
| **T1** | Vernier probes | Single | Identify critical positions |
| **T2** | Motif pairs | 2–3 | Test co-occurring patterns |
| **T3** | Motif triplets | 3–5 | Larger structural motifs |
| **T4** | Optimised | 8–20 | Production candidates |
| **R / R\*** | Patch repair | +1–9 | Reduce exposed hydrophobic face; **paired with its own unrepaired control** |

Tracks R and R\* exist because camelization creates the aggregation-prone face described above. R works from sequence consensus; R\* reads back the positions the *predicted structure* actually reported exposed and apolar, and repairs only those. In both, the unrepaired parent stays in the panel so every repair is a matched experiment.

### Statistical basis

| Source | Sequences | Description |
|---|---|---|
| INDI_NGS | 10.7M | High-throughput camelid repertoires |
| OAS_Camel | 1.36M | Observed Antibody Space camelid subset |
| **Total** | **~12M** | Deduplicated, IMGT-numbered |

128 distinct hallmark families were enumerated from this set, with hallmark-specific vernier preferences resolved at family level.

---

## What's in the repository

```
vhh_designer/designer.py            Design engine — generation, scoring, panel selection
analysis/                           Rule base + vernier archetype consensus, shard annotation
database/npz_fullscan.py            Bulk repertoire scanning
utilities/                          IMGT numbering, CDR extraction, DNA translation
visualization/                      Alignment rendering

esmfold_heimdall.py                 Structure-service client (monomer folding); one dependency: requests
fold_complex_heimdall.py            Complex co-folding (Boltz / Protenix / AlphaFold)
run_designer_heimdall_esmfold.py    Routes the designer's folding backend to the GPU service
evaluate_binding_prodigy.py         PRODIGY ΔG/Kd + CDR-vs-FR2 paratope decomposition (local)
screen_binding.py                   End-to-end screen: co-fold, score, rank against a baseline

results/                            Aliased, sequence-free result tables + metric legend
docs/figures/                       Figures used in this README
docs/vhh-pipeline.html              Interactive pipeline schematic, every gate documented
docs/VERSION_HISTORY.md             Version history
archive/                            Superseded designer versions (v2 → v9.0) and historical logs
```

### Notable engineering

- **`esmfold_heimdall.py`** reaches the internal GPU service with `requests` as its only dependency, deliberately bypassing a heavyweight platform SDK install. It reimplements the service's own "latest usable worker version" resolution — including a filter for a known upstream version-naming defect — and submits every job before polling any, so the cluster runs them concurrently.
- **`run_designer_heimdall_esmfold.py`** substitutes the design engine's entire structure-prediction backend by subclassing and method wrapping, with no fork of the 7,600-line engine. Folds are content-addressed and cached on disk, which is what made three iterations of a 380-candidate panel affordable: fresh folds fell 273 → 222 → 217 across reruns while cache hits rose 37 → 86 → 91.
- **`screen_binding.py`** submits the whole batch up front, polls under a single wall-clock deadline, and **explicitly cancels** anything still pending, so a hung job cannot keep holding a GPU on shared infrastructure.
- **`evaluate_binding_prodigy.py`** identifies which chain is the binder by antibody numbering rather than chain order, so identical code works on output from different prediction engines.

---

## Reproducing

```bash
pip install -r requirements.txt

# point the client at your structure-prediction service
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

## Method notes and limitations

- **Predicted ΔG is uncalibrated.** Treat it as an ordering, never as an affinity.
- **Co-folding engines disagree.** Round 1 measured this directly. A single engine's confidence score is not evidence; agreement across engines and constructs is the usable signal.
- **The aggregation metric is a proxy.** Exposed hydrophobic patch area predicts aggregation risk; it does not measure it.
- **Motif class `M2` is the un-camelized wild-type framework** carried by the parent, not a camelization strategy.
- The paratope decomposition measures where contacts fall in a *predicted* complex. It detects the docking artifact; it cannot confirm the epitope.

## Toolchain

**Structure prediction** ESMFold / ESMFold2, Boltz 2.2.1, Protenix · **Sequence models** ESM2 (PyTorch, Transformers) · **Antibody numbering** AntPack, ANARCI (IMGT) · **Biophysics** PRODIGY, Biopython (`Bio.PDB`, Shrake-Rupley SASA), FreeSASA, Kyte-Doolittle hydropathy, Tien et al. (2013) reference SASA · **Interface metrics** pLDDT, pTM, ipTM, PAE, pDockQ, pDockQ2, ipSAE, LIS · **Infrastructure** internal GPU job API, MMseqs2 MSA service with content-addressed caching, blob artifact storage.

## License

MIT

---

<sub>Designed sequences, predicted structure files, and target identity are proprietary and excluded from this repository by design — predicted PDB files encode the full sequence in their ATOM records, so structures are withheld alongside sequences. Published tables carry aliased identifiers and numeric results only.</sub>
