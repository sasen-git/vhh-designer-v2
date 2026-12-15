# Framework/CDR pattern discovery — local results

**The full data are recovered, insertion-aware matrices are built, and the first study-separated analysis is complete.** Thirteen of 70 shortlisted associations passed the two-study screen; six had the same direction across all seven studies. These are reproducible descriptive associations, not six independent new mechanisms. The higher-order and multivariate checks substantially narrow what can be claimed.

Open [the interactive evidence explorer](explorer.html) to see a real sequence at the top, highlighted positions, exact proportions, contrasting states and study differences. [The research review](RESEARCH.md) covers recent methods through 21 November 2026 and recommends a staged implementation. [The first-pass protocol](PLAN.md) records the analysis design and its discovery-only coverage amendment.

## Main findings

| Finding | Evidence in the reserved studies | Interpretation |
|---|---|---|
| F at IMGT42 accompanies CDR3 length ≥15 | F frequency **69.0% vs 39.1%**, and **55.4% vs 39.6%**, comparing long with other CDR3s; OR **3.48 / 1.90** | Same direction in all seven studies. A between-scaffold association consistent with published framework–CDR3 geometry; not a within-family mutation recommendation |
| IMGT24A accompanies IMGT25A | Within FERG, 24A frequency **74.7% vs 49.0%**, and **81.5% vs 60.1%**, comparing 25A with other states; study/tetrad-adjusted OR **2.51 / 3.29** | Same direction in all seven studies. Adjacent residues; inherited framework haplotypes remain a plausible explanation |
| IMGT42V, 49G, 50L and 52W accompany aromatic-rich CDR1 (>25% F/W/Y) | Four separate hallmark-state tests replicate with the same direction in all studies | Correlated scaffold markers, not four independent compensatory mechanisms. A mixed VHH-enriched collection can contain conventional-like and engineered scaffolds |
| IMGT55A–66Y, 55C–CDR3 cysteine and some CDR2-conditioned signals | Pass both reserved studies, but reverse or weaken in other studies | Context-dependent candidates; unsuitable as universal rules |
| CDR information helps predict IMGT66Y after other framework residues | Cross-entropy improvement **0.00845 / 0.02971 bits per record** in the two reserved studies | The only one of six selected site-state targets with improvement in both studies. A statistical hypothesis worth following, not a folding predictor |
| FR3/CDR3 charge anticorrelation | Length- and tetrad-adjusted correlation **−0.013 / −0.023** in validation; range **−0.104 to −0.009** across studies | Consistent but weak. Does not justify strong charge-compensation rules |

The reserved studies above are PRJNA642677 and PRJEB7678, in that order. Frequencies show actual sampled proxy groups, not millions of independent organisms. The first row compares all scaffold types; the second row shows one shared FERG context while its adjusted OR combines eligible tetrad strata. Full numerators/denominators, all study estimates and rejected hypotheses are retained in [pattern_proportions.csv](pattern_proportions.csv) and [evidence_summary.json](evidence_summary.json).

The IMGT42/CDR3 association is consistent with the published [Therapeutic Nanobody Profiler analysis](https://www.nature.com/articles/s42003-026-09594-y). We do **not** claim scientific novelty for it. The adjacent 24/25 association needs germline/lineage controls before any functional interpretation. No result here establishes that substituting a residue improves expression, folding, stability or binding.

## What deeper analysis did—and did not—support

For six discovery-selected site-state targets, we fit four regularized models: hallmark baseline; all other framework residues; framework plus 21 CDR features; and additional selected framework × CDR interactions. Training used 20,000 proxy groups per discovery study, with equal study weights, fixed regularization and no validation tuning. All 24 fits converged; five initially unfinished optimizations were rerun with a higher iteration limit and otherwise identical settings.

Only **66Y** benefited from adding CDR main effects in both studies. Its interaction gain was **0.000021 / 0.00623 bits**, effectively absent in one study. Moreover, the simple hallmark baseline still outperformed the richer model in PRJNA642677. Thus even this candidate does not establish a generally better prediction strategy. Other targets showed mixed or negative incremental performance. [Full model results](conditional_model_results.json).

We followed 66Y with leave-one-CDR-group-out refits. This follow-up was selected after seeing validation, so it is **exploratory attribution using reused studies**. Removing CDR1 worsened cross-entropy by **0.00332 / 0.00115 bits**. CDR2 and CDR3 contributions changed across studies. This suggests a small distributed CDR1-context signal, not a clean universal CDR2/CDR3 mechanism. It needs a fresh independent dataset before confirmation. [Follow-up results](followup_66_results.json).

For 15 discovery-selected framework pairs in the FERG context, we compared a full 2 × 2 × 3 table against a maximum-entropy model matching **all pairwise margins**. The third variable was prespecified CDR3 length (≤8 / 9–14 / ≥15). **None** met the joint requirement of ≥1,000 validation records, ≥10 observations in every cell, and >0.005 bits/record transfer gain in both studies. Short-loop cells were often sparse. No fourth-order interaction was promoted. This is insufficient support in this particular screen, not proof that higher-order biology is absent. [All higher-order tables](validation_results.json).

Forty-nine within-context shuffles per selected hypothesis provided discovery diagnostics: all 70 selected MI values exceeded their shuffled 95th percentile. This shows that they are not explained solely by the tested finite-count null; it does not eliminate ancestry or justify causal claims. Null mean MI ranged from 0.00066 to 0.07823 bits, illustrating why raw brightness should not be read as certainty. Coarse permutation values are not used as confirmation p-values. [Null controls](null_controls.json).

## A major annotation issue was recovered with the data

The local archive contains eight full annotated CSV shards, **12,049,840 rows**. It was recovered from:

`/Users/sasenefrem/Documents/Archive/WSL_Migration_20260809/KA-Search/04_KA-Search_databases.tar.zst`

The external drive `/Volumes/Sasen/WSL_Migration_20260809/` also contains a copy of this archive. The two slim CSVs in the supplied `VHH_Database` directory are useful copies, but the full shards retain more provenance. Source archives and external files were left unchanged; selected files were extracted into the ignored local `.cache/pattern_mining/input/` directory. Input hashes are in [input_provenance.json](input_provenance.json).

Historical CDR fields omit insertion-coded residues. After re-numbering the original complete sequences with AntPack:

| Census | Records |
|---|---:|
| Input rows | 12,049,840 |
| Accepted at the broader numbering threshold (≥0.65), canonical alphabet/domain/cysteine checks | 11,380,917 |
| Primary analysis numbering threshold (≥0.80) | 11,059,759 |
| Accepted records whose CDR3 length differs from historical fields | 8,876,645 (**78.0% of broader-QC accepted rows**) |
| Outside canonical IMGT23/104 cysteine-pair scope | 647,318 |
| Low numbering identity/assignment | 18,965 |
| Outside domain/alphabet requirements | 2,640 |

These exclusions define analysis scope; they do not prove the excluded sequences cannot fold. The identity measure is a numbering quality screen, not sequence identity to another VHH or a calibrated correctness probability. Full loop features preserve insertions; base-position framework matrices mask missing positions.

**Consequences:** old CDR-length, charge, aromaticity and cysteine-conditioned rule bundles need regeneration from the corrected annotations. The designer's historical rule files have not been replaced with this exploratory analysis. The walkthrough now labels its old 85.02% example as historical: arithmetic verified, condition annotations requiring regeneration.

## Counting, partitions and uncertainty

Seven BioProjects could be identified from sequence IDs. Five were assigned to discovery by a deterministic hash of the study name; two were reserved before association inspection. Unknown-provenance OAS/manual/patent/structure records were not used as independent validation studies.

The minhash sample keeps at most 50,000 representatives per study of the same **tetrad + exact full CDR3 + CDR1/2 lengths** proxy. This reduces redundancy but is not biological clonotyping. Actual germline assignments, donors and lineage histories are not established by these exports. The cap reduces source imbalance; it does not give identical sample sizes. Identical sequence and proxy overlap with the sampled discovery partition was removed from validation: **79 + 74 records**.

| Partition | Studies | Proxy records |
|---|---|---:|
| Discovery | PRJNA321369, PRJDB7792, PRJNA638614, PRJDB2382, PRJEB25673 | 200,176 |
| Reserved validation | PRJNA642677, PRJEB7678 | 99,847 |

There are zero exact sequence hashes and zero proxy hashes shared across these two sampled partitions. Near relatives can still cross partitions. Conditional MI uses study × tetrad strata with ≥200 records; 150,148 discovery records meet that condition. Rare tetrads are therefore underrepresented in conditional results. Between-tetrad hallmark tests condition on study only.

The main matrices contain **4,278 framework pairs**, **1,953 CDR-feature/position combinations**, **118,139 nonzero study/tetrad/position/residue frequency rows**, and **294 regional comparisons** (42 combinations across seven studies). The figures show observations with at least 50% eligible discovery coverage. Rare IMGT10/73 observations initially inflated MI; they were removed from the primary shortlist before validation, with the amendment recorded in the protocol. Full tables preserve their counts.

The screen locked 30 framework pairs, 30 within-tetrad CDR relationships and ten between-tetrad hallmark relationships. Residue states were selected using discovery only. Passing required the same direction in both reserved studies, all four contrasting cells ≥100 in each, adjusted OR ≥1.5 or ≤2/3 in both, and BH q≤0.05 across the 70 conjunction tests (maximum of the two study p-values).

**The CMH p-values, BH q-values and Wilson intervals treat proxy groups as units. They do not establish biological independence.** Residual lineage dependence can make them too optimistic. Study-specific effect sizes and disagreement are emphasized; no misleading million-row confidence interval for a universal biological effect is supplied. A confidence field in a historical association rule is simply conditional frequency.

## Structural triangulation

The 33 experimental benchmark structures contain 32 unique sequences. Minimum observed heavy-atom distances were calculated at mapped IMGT positions, with coverage masks. Position42 is within 4.5 Å of CDR3 in all 32; position55 in 22/32. The 55/66 pair contacts in all 32. These are a selected set of often antigen-bound conformations, not a representative structural population. Adjacent 24/25 contacts are expected and add little mechanistic evidence.

The parallel [NanoBodyBuilder2–IgFold benchmark](../../benchmarks/structure_comparison/README.md) favors NanoBodyBuilder2 for CDR3 accuracy on its selected 33-case set, but training-overlap uncertainty prevents an unbiased generalization claim. No prediction score was added to the designer.

## Reproduce and inspect

The pinned Python packages are in `pip-requirements.lock.txt`. Heavy inputs, encoded arrays and environments are ignored by Git. The archive location and extraction hashes are recorded; the preparation is resumable by completed shard. Delete or use a new encoded output directory when changing annotation settings—existing completed shards are reused.

Run from the project root. `recover_data.py` restores only the eight pinned members and checks their hashes; use `--archive` to point it at the external-drive copy instead:

```sh
.venv/bin/python analysis/pattern_discovery/recover_data.py
.venv/bin/python analysis/pattern_discovery/prepare.py
.venv/bin/python analysis/pattern_discovery/sample.py
.venv/bin/python analysis/pattern_discovery/matrices.py
.venv/bin/python analysis/pattern_discovery/validate.py
.venv/bin/python analysis/pattern_discovery/conditional_models.py
.venv/bin/python analysis/pattern_discovery/followup_66.py
.venv/bin/python analysis/pattern_discovery/region_analysis.py
.venv/bin/python analysis/pattern_discovery/structure_contacts.py
.venv/bin/python analysis/pattern_discovery/null_controls.py
.venv/bin/python analysis/pattern_discovery/summarize.py
.venv/bin/python analysis/pattern_discovery/build_explorer.py
```

`conditional_models.py` reuses converged results on repeat runs; remove its result JSON when intentionally changing inputs or model settings. Structural contacts require the downloaded public benchmark references. The explorer's two PNG matrices must remain beside its HTML.

Checks include insertion-preserving numbering, independent/conditional-MI examples, missing-position handling, a genuine XOR higher-order positive control, IPF marginal recovery and odds-ratio orientation. All 33 project tests passed. Browser checks exercised all 70 hypotheses, seven-study/context controls, both matrices and a 390px mobile layout without script errors or horizontal overflow.

The next useful engineering step is a **small, diverse factorial perturbation panel with measured outcomes**, alongside regeneration of historical rules. More high-order searches on the same seven studies cannot substitute for independent lineage and phenotype evidence.
