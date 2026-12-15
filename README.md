# VHH Designer

**Can the heavy domain of a conventional antibody recognize the same target on its own?**

I built VHH Designer to explore whether an existing antibody can be converted into a single-domain binder, or nanobody. The software keeps the three binding-loop sequences of the heavy chain fixed and uses patterns from millions of antibody sequences to propose changes to the framework that supports those loops. It returns a panel of candidates and controls, with a record of how each compares with the original heavy domain.

**[Open the VHH Structure Explorer and interactive walkthrough on Claude ↗](https://claude.ai/artifact/7beiMvcqyPbyFKbHaAzZqo)**

![A conventional antibody pairs VH with VL. Removing VL exposes a surface on VH. The designer varies the framework while retaining the three heavy-chain loop sequences.](docs/figures/vh-conversion.svg)

[Design approach](#what-the-designer-changes) · [Worked campaign](#what-a-good-score-can-hide) · [Current research](#which-patterns-can-the-designer-trust) · [Code and reports](#code-and-reports)

## Why remove the light chain?

A conventional antibody brings two variable domains together at each binding site. The heavy domain (**VH**) and light domain (**VL**) each contribute three loops called complementarity-determining regions, or **CDRs**. Together they form the surface that recognizes the target.

Camelids also produce antibodies whose binding sites work with a single variable domain, called a **VHH** or **nanobody**. A single domain is compact and can be combined with other protein domains. The appeal of conversion is the chance to carry recognition from an existing antibody into that smaller format.

Removing VL creates two problems. It can expose a hydrophobic surface that was buried between the domains, and it can remove contacts that helped the antibody recognize its target. Even if every heavy-chain CDR retains its original sequence, the loops may sit differently on a new framework. If the light chain made essential contacts, changing the heavy-chain framework alone may never recover them.

## What the designer changes

The [design engine](vhh_designer/designer.py) compares two starting points. One keeps the original VH framework as the starting scaffold. The other places the same three heavy-chain CDRs on a reference VHH scaffold. Both use IMGT numbering so that equivalent positions can be compared across sequences of different lengths.

Four positions in the second framework region, **42, 49, 50 and 52**, provide a shorthand for grouping VHHs. For example, **FERG** records the amino acid at each of those positions in order. Other framework residues, often called *vernier* residues, sit beneath or near the loops. The designer uses patterns observed in related VHHs to propose alternatives at these supporting sites.

| Comparison | What it helps answer |
|---|---|
| Parent VH and scaffold controls (T0) | How much changes just by switching the framework? |
| Single-site and small-group variants (T1–T3) | Which changes account for a difference in the scores? |
| Broader framework variants (T4) | Do combinations of changes perform differently from the simpler controls? |
| Paired surface variants (R and R*) | Does a change aimed at an exposed patch improve its predicted surface properties relative to its own starting design? |

The [current implementation](docs/reviews/2026-11-20-fixes.md) checks the CDR boundaries after assembling each sequence, retains controls during panel selection, and reports scores relative to the parent. Optional scores address different questions. ESM2 estimates how typical the framework sequence looks to a protein language model. ESMFold provides a predicted structure for checking fold confidence and exposed hydrophobic patches. Neither score tells us where the target will bind.

## What a good score can hide

In an earlier three-round campaign, the most favorable binding-energy estimate belonged to **R2-04**. Looking at the predicted complex changed the interpretation. Only **45.6%** of its target contacts came from the heavy-chain CDRs. Most came from the surrounding framework.

**Where did the model put the target?** Framework contacts can be real, but a favorable score alone cannot tell us whether a candidate retained the original mode of recognition.

![Across eight round-two and ten round-three designs, none had both a more favorable predicted energy and a larger share of CDR contacts than the parent VH.](docs/figures/campaign-tradeoff.svg)

*Each point represents a predicted complex. Up means a more favorable energy estimate. Right means a larger share of target contacts came from the loops. The orange reference is the isolated parent VH, evaluated through the same computational workflow.*

### How the comparison evolved

1. **Check agreement between models.** Five designs shared the same CDRs. For R1-C with the shorter target construct, Boltz and Protenix gave interface confidence scores of 0.84 and 0.26 on the same input. That [disagreement](results/round1_engine_consensus.csv) made it difficult to choose a design from confidence alone.
2. **Count where contacts occur.** The [contact analysis](evaluate_binding_prodigy.py) used PRODIGY and AntPack to separate contacts involving CDRs, the former light-chain face, and the rest of the framework. In [round two](results/round2_binding_screen.csv), all three designs with the highest CDR contact shares belonged to the same framework class, M1.
3. **Compare that class with the parent.** Of the [ten M1 designs in round three](results/round3_master_summary.csv), three exceeded the parent's CDR contact share and one had a more favorable energy estimate. **None surpassed the parent on both measures.** The largest CDR share was 67.3% for R3-01, compared with 61.4% for the parent.

These are historical model outputs. The campaign predates the [version 9.2 corrections](docs/reviews/2026-11-20-fixes.md) and has not been rerun with them. The [campaign tables](results/README.md) use aliases and omit the proprietary sequences, target identity and predicted coordinates. Expression, stability and retained binding of the designs remain unverified in the lab.

## Which patterns can the designer trust?

The campaign left me with a question about the very first step. Before predicting any new structures, how much can we learn about a framework from the loops it already supports in known antibodies?

### The same four letters can describe very different loops

These two experimentally determined VHH structures share the FERG signature. Look at the **pink loop** at the top of each structure. It is CDR3, the most variable of the three heavy-chain loops.

![Two FERG structures rendered in PyMOL. The pink CDR3 contains 15 residues in 5IVN chain A on the left and 26 in 1XFP chain A on the right.](analysis/structural_explorer_handoff/previews/FERG_pair_PyMOL.png)

*Left, 5IVN chain A, with a 15-residue CDR3. Right, 1XFP chain A, with a 26-residue CDR3. The [structure catalog](analysis/structural_explorer_handoff/STRUCTURE_CATALOG.md) documents the different disulfide connections and the engineering history of 1XFP. These examples illustrate diversity within a class. They differ at many other positions.*

I then asked a stricter question. What happens when **every amino acid outside CDR3 is identical**, including the other two loops? Across the [expanded inventory](analysis/library_diversity/results/README.md), 1,249,456 groups had more than one sequence with the same surrounding residues. In **247,097 groups (19.8%)**, even the length of CDR3 varied. The [exact-match analysis](analysis/identical_framework_cdr3/results/report.md) shows why a framework can favor some loop lengths without specifying a single answer.

### How much can the surrounding sequence predict?

The [length study](analysis/cdr3_prediction/results/README.md) hid CDR3 and estimated its length from the rest of the domain. It held out whole research programs so that the evaluation measured how well a pattern transferred to different studies. The main comparison used 353,200 representative sequences from 15 studies grouped into 13 programs.

![Mean absolute CDR3 length error falls from 3.85 residues for the training median to 3.22 for the four hallmark positions and 3.02 for the framework and other loops.](docs/figures/length-evidence.svg)

The four hallmark positions captured much of the improvement. Adding the designated vernier sites changed the average error by only **0.006 residues**. Using the entire framework helped more. Even with the framework and both other loops, only **50.6%** of rounded predictions came within two residues of the observed length.

In a conversion project the desired CDR3 sequence is already known. Hiding it here is a way to test how much information the surrounding framework carries. An accurate length estimate would still leave the loop's shape and its contribution to binding unresolved.

### Can a structure predictor settle the question?

The [initial benchmark](benchmarks/structure_comparison/README.md) favored NanoBodyBuilder2 over IgFold on 24 of 33 cases. The follow-up asked how often the predictors might have encountered similar examples during training. Of 157 sequences in the [later study](analysis/independent_structure_validation/results/report.md), 43 had experimental structures available for direct comparison.

For each reference, the analysis aligned the predicted and observed frameworks, then measured how far apart the CDR3 backbone positions were. The chart reports the median root-mean-square deviation (RMSD) of the loop's alpha carbons. Smaller distances mean closer agreement.

![Median loop error was 0.48 and 1.88 angstroms with direct overlap, versus 5.46 and 7.32 angstroms in nine cases without a detected close match.](docs/figures/structure-overlap.svg)

Across all 43 structures, NanoBodyBuilder2's median error was **0.57 Å**. For the nine with no close match detected in either screened pool, it was **5.46 Å**. Those nine span just five frameworks, and the training records are incomplete. That makes the overall median a poor estimate of what to expect on an unfamiliar design.

[Supplying the known structure outside CDR3](analysis/scaffold_conditioned_cdr3/results/report.md) still left only two of those nine cases within 2 Å for IgFold. A [separate five-case comparison](analysis/vhh_model_benchmark_20261128/results/REPORT.md) evaluated NbForge, Boltz-2 and Protenix using a different backbone metric.

### What the experimental structures add

The latest [contact analysis](analysis/contact_mechanisms_20261202/REPORT.md) compared 262 domains from 96 publications. Longer CDR3 loops more often contacted positions 57 and 66. The evidence for a particular chemical explanation was weaker. Longer loops also have more opportunities to make contacts, and the strongest chemistry findings were sensitive to the statistical correction used.

**The current design decision is to keep the new candidate rules under review.** The designer does not use these benchmark results to rank candidates. The open question is whether any proposed rule improves the chances of obtaining a soluble single domain that still recognizes the original target.

## Where the evidence comes from

The original archive contains **12 million records**. The expanded inventory contains **38.5 million distinct complete candidate domains** across 19 collections. The counts answer different questions. A sequence can appear many times in one study or across multiple sources, and inclusion in the inventory does not establish biological function.

<details>
<summary><strong>How the project counts sequences and checks the rules</strong></summary>

| Collection | Count | Unit |
|---|---:|---|
| Recovered archive | 12,049,840 | Original records revisited for the annotation audit |
| Corrected archive | 10,720,729 | Records meeting revised quality and completeness checks |
| Legacy collection under the inventory definition | 3,322,882 | Distinct complete domains |
| Expanded inventory, including the legacy collection | 38,509,428 | Distinct complete candidate domains |

The [source inventory](analysis/library_diversity/results/database_contributions.csv) separates contributions shared across databases from sequences exclusive to each source. The local library retains links to 114,720,147 source and domain observations.

Some historical annotations cut loops short at insertion positions. A separate issue let three-residue junction rules through with too few supporting observations. The [rule audit](analysis/rule_regeneration/README.md) separated the two effects.

| All-framework export | Single positions | Junction triplets | Total |
|---|---:|---:|---:|
| Historical annotations and threshold | 1,222 | 5,676 | 6,898 |
| Historical annotations with repaired threshold | 1,222 | 2,097 | 3,319 |
| Corrected pipeline with repaired threshold | 1,200 | 2,078 | 3,278 |

The threshold change alone removed 3,579 candidate rules. The final comparison also reflects revised numbering and quality checks. The regenerated bundles are available for [review](analysis/rule_regeneration/bundles/).

Two studies examined different shortlists. In the [replication analysis](analysis/pattern_discovery/README.md), 13 of 70 associations passed the two-study screen and six pointed in the same direction in all seven studies. In the [ancestry analysis](analysis/ancestry_controls/README.md), 10 of 69 passed the controls for shared background. For 54 there were too few comparable observations to assess recurrence. The [germline comparison](analysis/germline_relationships/results/README.md) explains why the same four-letter signature can arise from different inherited sequences.

</details>

## Code and reports

| Start here | What you can inspect |
|---|---|
| [Designer](vhh_designer/designer.py) · [Sequence schema](vhh_designer/schema.py) | Framework choices, controls, numbering and panel selection |
| [Campaign results](results/README.md) · [Metric definitions](results/metric_legend.csv) | Model outputs, contact fractions and the parent comparison |
| [Data library](analysis/data_library/README.md) · [Inventory](analysis/library_diversity/README.md) | Source indexing, deduplication and coverage |
| [Association atlas](analysis/association_atlas/README.md) · [Rule audit](analysis/rule_regeneration/README.md) | Evidence behind proposed rules and reasons for exclusions |
| [Length models](analysis/cdr3_prediction/results/README.md) · [Sequence neighborhoods](analysis/cdr3_neighbourhoods/results/report.md) · [Loop comparisons](analysis/cdr3_coupling_drivers/REPORT.md) | Held-out errors, relatedness and differences between frameworks |
| [Structure validation](analysis/independent_structure_validation/README.md) · [Contact review](analysis/contact_mechanisms_20261202/REPORT.md) | Training overlap, reference structures and contact geometry |

<details>
<summary><strong>Open the interactive reports locally</strong></summary>

GitHub displays HTML files as source. With the GitHub CLI signed in, clone the repository and start a local server. If you have an extracted ZIP or a checkout, run only the last command from the repository root.

```bash
gh repo clone sasen-git/vhh-designer-v2
cd vhh-designer-v2
python3 -m http.server 8000 --bind 127.0.0.1
```

Open the [collection inventory](http://127.0.0.1:8000/analysis/library_diversity/visual.html), [association atlas](http://127.0.0.1:8000/analysis/association_atlas/atlas.html), [CDR3 length study](http://127.0.0.1:8000/analysis/cdr3_prediction/visual.html), [structure comparison](http://127.0.0.1:8000/analysis/independent_structure_validation/results/report.html) or [contact analysis](http://127.0.0.1:8000/analysis/contact_mechanisms_20261202/results/report.html). Stop the server with Ctrl+C.

</details>

<details>
<summary><strong>Run the tests and reproduce the charts</strong></summary>

Use Python 3.11 from the repository root. The [README charts](tools/render_research_charts.py) read the committed CSVs and use only the Python standard library.

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-dev.txt
python -m pytest -q tests
python tools/render_research_charts.py
```

The checkout includes scripts, selected derived data, figures and reports. The bulk `data_library/` directory, raw archives, local indexes, model weights and prediction environments stay outside Git. Full reruns require the study-specific inputs and environments. [Data library dependencies](requirements-data-library.txt) are separate from the test environment.

</details>

## Authorship and license

Sasen Efrem developed the scientific approach, system design and evaluation framework. Claude assisted with implementation and iterative development. Codex assisted with repository maintenance and documentation.

The project code is MIT-licensed. Third-party datasets, software and model weights retain their respective terms.
