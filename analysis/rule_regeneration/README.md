# Corrected rules and higher-order association audit

Completed locally on 21 November 2026. **Review-only candidates; the designer's active bundles and prediction scoring were not updated.**

Open [the visual report](report.html) for the sequence baseline, annotation transitions, rule comparisons, per-study proportions and the new three-way lead. The [general-mathematics research review](MATH_RESEARCH.md) explains the recent methods, their assumptions and what was actually implemented.

## Regeneration and controlled comparison

All **12,049,840** archived records were read again. Full sequences were re-numbered with AntPack 0.3.8.6.3, retaining insertion residues in CDR features. **10,720,729** meet the corrected quality/completeness criteria. Raw inputs are untouched. Final QC excludes 1,296 records with an empty corrected CDR3, including 26 otherwise matched records; all final rule-counting arms have nonempty CDR3s.

| All-framework candidate bundle | Single-position rules | Junction-triplet rules | Total |
|---|---:|---:|---:|
| Legacy annotations, historical permissive triplet threshold | 1,222 | 5,676 | 6,898 |
| Legacy annotations, repaired support threshold | 1,222 | 2,097 | 3,319 |
| Corrected full pipeline, repaired support threshold | 1,200 | 2,078 | **3,278** |

The triplet support repair alone removes **3,579** historical candidates. It must not be described as an annotation effect. The corrected vernier-only bundle contains **2,290** rules: 212 single-position and 2,078 junction rules. Junctions are included in both scope exports, just as in the historical workflow.

Two comparisons separate causes:

| Comparison, always using repaired support thresholds | Before | After | Retained | Gained | Lost |
|---|---:|---:|---:|---:|---:|
| **CDR3 correction only**, identical 10,670,078 records, old framework and family labels | 3,159 | 3,198 | 3,132 | **66** | **27** |
| **Complete pipeline**, also changing QC, framework numbering and family inference | 3,319 | 3,278 | 3,044 | **234** | **275** |

On the matched records, CDR3 length changes in **8,290,295** cases (77.7%); **7,640,952** move from medium to long. The full historical framework map also differs from corrected numbering in 396,776 matched records. This is why the matched and full-pipeline effects cannot be conflated.

The historical walkthrough example, F_C4 / short CDR3 / A68, remains eligible. Its matched frequency changes **85.16% → 83.11%** from CDR3 correction alone. Across complete pipelines it changes **85.02% → 80.16%**, with a substantially different denominator. The published old example is 8,305/9,768; the archived-input replay is 8,303/9,766. Use the new denominators, not a cosmetic replacement of the percentage.

**Historical replay limitation:** all **5,891** vernier rule identities reproduce exactly. However, the historical summary reports 11,350,631 accepted records versus 11,350,359 in this replay, and some family counts differ. An independent pass found no difference between normalized historical and canonical completeness filtering on these archived files. Thus the **272-record snapshot discrepancy remains unresolved**; the replay is not claimed to reproduce every count. The matched comparisons use exactly the same current records in both arms. See [replay audit](legacy_filter_audit.json) and [field differences](comparison.json).

## Cross-study validation with more statistical power

The initial capped sample left 2,283 candidates without even one sufficiently supported study. We therefore expanded to **all 3,565,942 available representatives across seven known BioProjects**, with no 50,000-per-study cap. Representatives share an exact full-CDR3 sequence, hallmark tetrad, CDR1 length and CDR2 length; one minimum-sequence-hash representative is retained per group. Every group or representative sequence shared between studies is removed symmetrically. These are redundancy proxies, **not established biological clones or independent animals**.

| Study | Retained representatives |
|---|---:|
| PRJNA642677 | 868,886 |
| PRJEB7678 | 1,251,059 |
| PRJNA321369 | 607,633 |
| PRJDB7792 | 25,957 |
| PRJNA638614 | 670,166 |
| PRJDB2382 | 22,187 |
| PRJEB25673 | 120,054 |

The unchanged descriptive criteria classify the 3,278 corrected candidates as:

- **174 cross-study supported:** 62 single-position and 112 junction rules.
- **362 study-dependent:** at least two eligible studies reverse the enrichment direction.
- **2,742 limited or weak:** insufficient source support, small effects, low conditional frequency, or incomplete recurrence. This category does not imply every rule is false.

Eligibility requires ≥100 condition representatives, ≥100 disjoint-complement representatives and ≥20 target observations per study. The supported tier requires ≥4 eligible studies, ≥80% positive directions, ≥3 nominal odds-ratio intervals above one, positive directions in both previously reserved studies, median frequency ≥70%, and median family lift ≥1.1. Definition-sensitive family/cysteine and hallmark-site rules are flagged separately. Wilson frequency intervals and continuity-corrected odds-ratio intervals assume independent proxy units and are descriptive; these are not certified biological confidence intervals or multiplicity-controlled discoveries.

All seven studies contributed to full-dataset rule regeneration. These checks, including the expanded sensitivity analysis, are **retrospective source validation, not new independent confirmation**. Equal-study summaries avoid allowing the largest cohort to dominate. Unknown-source OAS records contribute to regeneration but not named-study validation.

## Follow-up changes the interpretation of new candidates

Three newly eligible rules pass the expanded descriptive tier. None should automatically become a mutation recommendation:

| Newly eligible candidate | What changed | Finer-context result |
|---|---|---|
| **F_C2: CDR3 ending MEY → FR4 WGK** | Full-pipeline frequency 67.18% → 70.46%. It already passes on the matched old subset, so this gain is chiefly a QC/population effect. | Enrichment persists in all five hallmark-adjusted studies with adequate strata. J-gene/junction inheritance remains an obvious untested explanation; this is not evidence that introducing WGK improves folding. |
| **F_C4: terminal S → Q120** | Family lift moves 1.0968 → 1.1032, just across the 1.1 threshold. Frequency changes only 0.26 percentage points. | Six of seven hallmark-adjusted studies enrich; one reverses. A context-dependent junction association. |
| **Y_C4: medium CDR3 → M39** | Matched frequency 58.83% → 79.62%; a genuine annotation-driven category effect. | After hallmark adjustment, only **1/3** eligible studies retains enrichment. Scaffold-subtype mixture can explain the apparent improvement. |

Two initially supported capped-sample candidates fall just below the median-lift threshold after expansion: VHH_W52 / medium CDR3 / M39 (1.0906) and VH_like / one CDR3 cysteine / P96 (1.0998). They remain visible, rather than being counted as stable successes.

## A new general-mathematical lead

We searched **13,685 supported triples and 10,292 supported quadruples** directly within FERG, using discovery-only selection of 30 framework and 15 CDR indicators. Every screen cell required ≥10 observations. All triples of those 45 indicators and all quadruples of the 24 highest-entropy indicators were considered; the search did **not** require strong pairs first. It is not exhaustive over all amino-acid states, all scaffold types or arbitrary interaction orders.

The 80 strongest triples and 80 strongest quadruples were compared against models preserving **all lower-order margins**. Hypotheses and discovery-fitted alternatives were frozen for the expanded check. Expanded evaluation also excludes records with an empty CDR whenever that CDR supplies a tested feature, so an absent loop is not treated as a neutral-charge observation. Seven triples pass the model-based e-BH diagnostic. No quadruple passes it. None of the 160 meets every operational criterion, including contrast magnitude ≥log(2) and connected information ≥0.001 bits in both previously reserved studies. These cutoffs are operational filters, not natural boundaries between real and unreal biology.

The clearest new lead is **P15 × I39 × CDR1 charge**, within FERG:

- The three-way contrast has the same direction in **all seven studies**.
- In PRJNA642677 and PRJEB7678, the P15–I39 odds ratio is **1.87× and 2.61× larger** when CDR1 charge is −1..+1 than outside that range.
- Extra information beyond all pairs is **0.000910 and 0.003219 bits**. It is reproducibly detectable under the sampling model, but small and not a folding estimate.
- After holding the FR2 motif at positions 53–55 fixed: same direction in **6/6 eligible studies**. Also holding exact CDR1 length fixed: **5/5 eligible studies**. Strata require ≥10 representatives in every cell; missing eligibility is not evidence of absence.
- The last two refinements were chosen after seeing the signal and are explicitly exploratory. Germline, donor and clone confounding remain unresolved. “New” means newly identified in this local analysis, not established literature novelty.

The exact conditional statistic preserves every lower-order margin and is tested on entire small-table null fibers. A pure four-way parity control is detected despite zero pairwise signal; a pairwise-only model yields no irreducible three-way term. Mathematical calibration depends on independent multinomial units; proxy grouping does not establish this biological premise. Consequently, e-BH results are a **model-based diagnostic**, not a claim of controlled biological FDR. See [math and primary sources](MATH_RESEARCH.md), [all 160 results](higher_order_expanded.json) and [finer-context tables](higher_signal_followup.json).

## Review artifacts and reproduction

- [Corrected all-framework bundle](bundles/corrected_full_all_strict_support.json)
- [Corrected vernier bundle](bundles/corrected_full_vernier_strict_support.json)
- [Corrected family archetypes](bundles/corrected_family_archetypes.json): observed marginal consensus, counts and valid denominators. These do not establish a jointly compatible scaffold.
- [Matched CDR3 changes](CDR3_only_changes.csv), [full pipeline changes](full_pipeline_changes.csv), [expanded study audit](study_validation_expanded.csv)
- [160 × study effect matrix](higher_order_effects.csv), [13,440 contingency-table cells](higher_order_cells.csv): every shortlisted triple/quadruple, including failures. Binary-state columns follow the variable order in each row; 1 means the named state is present.
- [Regeneration manifest](regeneration_manifest.json), [expanded sampling manifest](expanded_study_manifest.json), [artifact provenance](artifact_manifest.json)

From the repository root, after restoring the pinned inputs and preparing the existing insertion-aware cache:

```sh
.venv/bin/python analysis/rule_regeneration/regenerate.py --workers 3
.venv/bin/python analysis/rule_regeneration/audit_legacy.py
.venv/bin/python analysis/rule_regeneration/compare_validate.py
.venv/bin/python analysis/rule_regeneration/deep_math.py
.venv/bin/python analysis/rule_regeneration/expand_studies.py
.venv/bin/python analysis/rule_regeneration/validate_expanded.py
.venv/bin/python analysis/rule_regeneration/deep_math_expanded.py
.venv/bin/python analysis/rule_regeneration/follow_signals.py
.venv/bin/python analysis/rule_regeneration/follow_signals.py --expanded
.venv/bin/python analysis/rule_regeneration/higher_followup.py
.venv/bin/python analysis/rule_regeneration/export_matrices.py
.venv/bin/python analysis/rule_regeneration/build_report.py
.venv/bin/python analysis/rule_regeneration/verify_artifacts.py
.venv/bin/python -m pytest tests -q
```

Rule charge uses **R+K+H−D−E**, matching the designer. The general-math search uses the earlier feature matrix's **K+R−D−E**, with histidine recorded separately. Numbering scheme, charge definition and condition denominators must travel with every bundle. No remote sequence uploads, paid prediction jobs, commits or pushes were performed in this work.

Cached counts are specific to these inputs, annotations and QC rules. If changing those definitions, use a fresh `--cache` directory and rebuild study caches; do not reuse stale counts. `--limit` smoke runs now write to separate cache/output folders and cannot overwrite full-run bundles. Final QC additionally excludes empty corrected CDR3s; a regression test protects this edge case.

Verification: all 44 project tests pass. The artifact audit checks all eight raw input hashes, every candidate bundle hash/denominator, absence of empty CDR3s, zero shared exact proxy/sequence identifiers between expanded studies, and all 1,120 expanded lower-order margin fits. The visual report is checked in a real browser across all three rule views and three context levels, at desktop and 390-pixel mobile widths, with keyboard use and reduced motion.
