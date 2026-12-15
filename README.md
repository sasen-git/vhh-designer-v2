# VHH Designer

**[Download the interactive walkthrough](https://github.com/sasen-git/vhh-designer-v2/raw/refs/heads/main/docs/walkthrough/vhh-walkthrough.html)** · [View the HTML file on GitHub](docs/walkthrough/vhh-walkthrough.html)

Open the downloaded `vhh-walkthrough.html` in a browser. The 36-step walkthrough follows a numbered VHH sequence, highlights the residues under discussion, and lets you switch between a family-wide frequency and the frequency in a selected subgroup. It then follows a worked antibody design example. The walkthrough runs as a single HTML file with no Python setup.

The walkthrough explains how the original designer works. For the current evidence, start with [what changed after the annotation audit](#what-changed-after-the-annotation-audit). The 85.02% example in the walkthrough comes from the historical export. Its arithmetic checks out, but the original annotations sometimes dropped inserted residues.

## What can a framework tell us about CDR3?

A VHH is the variable domain of a heavy-chain-only antibody. Its four framework regions support three variable loops called complementarity-determining regions (CDRs). The third loop, CDR3, varies widely in length, sequence and shape. VHH Designer began as a tool for adapting conventional antibody heavy-chain variable domains to a VHH framework. The current research asks which patterns in observed VHHs can guide that work, and how well those patterns hold up in independent data.

**The surrounding sequence helps estimate CDR3 length, but leaves substantial uncertainty about the loop.** Across held-out research programs, the best tested sequence features reduced average length error from 3.85 to 3.02 residues. Even when every residue outside CDR3 matched exactly, nearly one in five repeated groups contained multiple CDR3 lengths. Predicting the three-dimensional shape proved harder still.

The project keeps the [designer implementation](vhh_designer/designer.py), [candidate rule exports](analysis/rule_regeneration/bundles/), and [structural benchmarks](analysis/independent_structure_validation/results/report.md) separate. The new rule sets remain under review. The benchmark results have not been incorporated into designer scoring. The studies below provide computational and retrospective evidence. New laboratory validation is pending.

## Where to start

| Question | Read on GitHub | Interactive file |
|---|---|---|
| Which collections contribute unique sequences? | [Inventory and overlap](analysis/library_diversity/results/README.md) | [Collection diversity](analysis/library_diversity/visual.html) |
| Which patterns recur across studies? | [Study-separated analysis](analysis/pattern_discovery/README.md) | [Evidence explorer](analysis/pattern_discovery/explorer.html) |
| Which associations survive ancestry controls? | [Controls and exclusions](analysis/ancestry_controls/README.md) | [Association atlas](analysis/association_atlas/atlas.html) |
| How predictable is loop length? | [Held-out results](analysis/cdr3_prediction/results/README.md) | [Predictor comparison](analysis/cdr3_prediction/visual.html) |
| How much can CDR3 vary on the same background? | [Exact matches](analysis/identical_framework_cdr3/results/report.md) | [Sequence and structure pairs](analysis/identical_framework_cdr3/results/report.html) |
| Which contacts recur in experimental structures? | [December contact review](analysis/contact_mechanisms_20261202/REPORT.md) | [Contact analysis](analysis/contact_mechanisms_20261202/results/report.html) |

GitHub displays HTML as source. For reports with supporting files, [open a local copy](#open-the-reports-locally) so the figures and data load together.

## How the datasets fit together

The project counts source records, distinct sequences and evaluation cases separately. A sequence can occur in several studies, and many records can describe the same domain.

| Dataset | Count | What was counted |
|---|---:|---|
| Recovered archive | 12,049,840 | Original records revisited for the annotation audit |
| Corrected archive | 10,720,729 | Records meeting the revised quality and completeness checks |
| Legacy collection within the inventory | 3,322,882 | Distinct complete domains under the cross-database definition |
| Expanded inventory | 38,509,428 | Distinct complete candidate domains across 19 collections, including the legacy collection |
| Main length benchmark | 353,200 | Representatives from 15 studies grouped into 13 research programs |

The [inventory](analysis/library_diversity/results/README.md) preserves links to 114,720,147 source/domain observations. A complete candidate sequence can qualify without experimental evidence of folding or binding. The [contribution table](analysis/library_diversity/results/database_contributions.csv) separates sequences unique within a collection from those found exclusively in that collection. Shared sequences explain why adding per-source totals overcounts the inventory.

## What changed after the annotation audit

The original exports sometimes truncated CDRs at insertion positions. That can change which sequences satisfy a rule's condition. A second issue affected the minimum number of observations required for rules spanning three residues at a junction. The [regeneration audit](analysis/rule_regeneration/README.md) changed one condition at a time.

| All-framework export | Single positions | Junction triplets | Total |
|---|---:|---:|---:|
| Historical annotations and threshold | 1,222 | 5,676 | 6,898 |
| Historical annotations with repaired threshold | 1,222 | 2,097 | 3,319 |
| Corrected pipeline with repaired threshold | 1,200 | 2,078 | 3,278 |

The threshold change alone removed 3,579 candidates. The final row also reflects revised numbering and quality checks. The [comparison report](analysis/rule_regeneration/report.html) tracks which rules changed membership, something the totals alone cannot show.

Two follow-up analyses ask different questions and use different shortlists.

- **Replication across studies.** Of 70 shortlisted associations, 13 passed the two-study screen and six pointed in the same direction across all seven studies. [Study-level comparisons](analysis/pattern_discovery/README.md) show how effect sizes varied.
- **Shared ancestry.** Ten of 69 preselected associations passed a separate [ancestry-proxy screen](analysis/ancestry_controls/README.md). For 54 comparisons, there were too few comparable observations to judge recurrence. Reference similarity and sequence relatedness provide imperfect proxies for inherited background and clone membership.

## How much of CDR3 can we predict?

The [length benchmark](analysis/cdr3_prediction/results/README.md) held out entire research programs in five folds and gave each program equal weight. IMGT position 52 was the strongest individual position. Combining all framework residues with CDR1 and CDR2 reduced mean absolute error by 21.5% relative to guessing the training median. Four smaller studies were reserved for a separate challenge set.

![Mean absolute error for CDR3 length across predictor sets](analysis/cdr3_prediction/results/predictor-comparison.png)

The [exact-match study](analysis/identical_framework_cdr3/results/report.md) approached the question from the other direction. It held all four frameworks and both other CDRs constant. Of 1,249,456 repeated groups, 247,097 contained multiple CDR3 lengths. Among groups with at least 100 distinct sequences, that fraction reached 80.6%. Larger groups give more opportunities to observe variation.

The [neighborhood analysis](analysis/cdr3_neighbourhoods/results/report.md) compared loops of equal length. Its [follow-up](analysis/cdr3_coupling_drivers/REPORT.md) found that framework differences explained much of the apparent relationship between CDR3 similarity and CDR1/2 similarity. A smaller association remained after closer matching.

## What the structures show

### Prediction accuracy depends on the reference panel

The [initial 33-case comparison](benchmarks/structure_comparison/README.md) found lower CDR3 error for NanoBodyBuilder2 on 24 cases. A later [training-overlap audit](analysis/independent_structure_validation/results/report.md) evaluated 157 sequences, including 43 with experimental references and 114 repertoire sequences. Only the experimental references provide a measured structure for the error calculation.

The table gives median CDR3 Cα root-mean-square deviation after aligning the frameworks. Lower values mean closer agreement with the experimental loop.

| Experimental references in the later audit | Cases | NanoBodyBuilder2 | IgFold |
|---|---:|---:|---:|
| All selected references | 43 | 0.57 Å | 2.03 Å |
| Direct or exact overlap with either training pool | 29 | 0.48 Å | 1.88 Å |
| Close relative in either pool | 5 | 0.96 Å | 1.96 Å |
| No close match detected in either pool | 9 | 5.46 Å | 7.32 Å |

The last nine cases cover just five exact frameworks. Undetected training exposure remains possible. The large change in error is why the overall median is a poor guide to performance on unfamiliar sequences.

Two further studies tested the limits of that result. [Supplying coordinates outside CDR3](analysis/scaffold_conditioned_cdr3/results/report.md) left the same two of nine screened cases within 2 Å across all three conditions. A [five-case comparison of NbForge, Boltz-2 and Protenix](analysis/vhh_model_benchmark_20261128/results/REPORT.md) used backbone atoms and a different panel. Its errors should be compared within that study.

### Contacts in experimental structures

The [November analysis](analysis/compatibility_followup_20261130/REPORT.md) found that longer CDR3 loops more often contacted IMGT positions 57 and 66. The [December reanalysis](analysis/contact_mechanisms_20261202/REPORT.md) separated contact presence, partner counts, charge and atom type. The strongest chemistry and atom-type findings passed the Benjamini–Hochberg correction within their test families, but neither passed the more conservative Benjamini–Yekutieli correction. The recurring contact locations have stronger support than any proposed chemical explanation.

## Open the reports locally

With the GitHub CLI signed in, clone the private repository and start a local server. If you already have a checkout or an extracted ZIP, run only the last command from its root directory.

```bash
gh repo clone sasen-git/vhh-designer-v2
cd vhh-designer-v2
python3 -m http.server 8000 --bind 127.0.0.1
```

Open the [walkthrough](http://127.0.0.1:8000/docs/walkthrough/vhh-walkthrough.html), [association atlas](http://127.0.0.1:8000/analysis/association_atlas/atlas.html), or [structure validation report](http://127.0.0.1:8000/analysis/independent_structure_validation/results/report.html). Press Ctrl+C in the terminal to stop the server.

## Code, data and reproducibility

| Location | Contents |
|---|---|
| [Data library tools](analysis/data_library/README.md) and [inventory scripts](analysis/library_diversity/README.md) | Source indexing, provenance, numbering, deduplication and coverage checks |
| [Pattern discovery](analysis/pattern_discovery/) and [rule regeneration](analysis/rule_regeneration/) | Analysis scripts, comparison tables, candidate bundles and study validation |
| [Germline analysis](analysis/germline_batch1/results/REPORT.md) and [length models](analysis/cdr3_prediction/) | Reference assignments, study controls, model comparisons and sensitivity analyses |
| [Benchmarks](benchmarks/) and [independent validation](analysis/independent_structure_validation/) | Case selection, metrics, training-overlap checks and reports |
| [Designer](vhh_designer/) and [models](models/) | Existing implementation, input schema and versioned model resources |
| [Earlier campaign results](results/README.md) and [archive](archive/) | Historical evaluation tables and previous implementations |

The repository includes scripts, selected derived data, figures and reports. The bulk `data_library/` directory, raw archives, local indexes, model weights and prediction environments stay outside Git. The inventory totals describe the analyzed collections, not the number of sequences distributed in this checkout. Full reruns require the source data and environments described in each study. [Data-library dependencies](requirements-data-library.txt) are separate from the test environment.

### Run the local checks

From the repository root, use Python 3.11. Substitute the path to your Python 3.11 interpreter if the command differs on your system. These tests exercise the committed code and fixtures without downloading prediction models or rebuilding the inventory.

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-dev.txt
python -m pytest -q tests
```

## Authorship and license

Sasen Efrem led scientific strategy, system design and evaluation. Claude assisted with implementation and iterative development. Codex assisted with repository maintenance and documentation.

The project code is MIT-licensed. Consult the original providers for terms governing third-party datasets, software and model weights.
