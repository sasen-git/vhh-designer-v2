# VHH association atlas — 22 November 2026

**Ten of 69 preselected associations survive the new ancestry-proxy screen: eight potentially new candidates and two published counterparts.** The controls use amino-acid reference similarity, study/run, background mismatch and near-CDR3 redundancy. They do not establish true germline alleles, biological clones, novelty or folding benefit. Active designer bundles and prediction scores remain unchanged.

Open [the interactive atlas](atlas.html#ancestry). It retains the representative sequence at the top and now opens with **After controls**, with separate **Inherited background** and **Data library** tabs. The original rule map, P15 neighborhood analysis, literature checks and searchable registry of 477 statements remain available.

- [Controlled-effect figure](ancestry_controls.png), [all 69 controlled tests](ancestry_results.csv), and [methods and limitations](ancestry_methods.md).
- [Database access review](database_review.md), [28-resource catalog](database_catalog.csv), and [347 OAS-nano download links](oas_nano_download_manifest.csv).
- Earlier figures: [recurring patterns](confirmed_patterns.png), [P15 germline/clone sensitivity](p15_i39_controls.png), and [literature transfer](literature_checks.png). SVG versions accompany PNG figures.

### New ancestry-control follow-up

A24/A25 retains about **2.37× adjusted odds**, with the original direction in 7/7 supported studies before and 6/6 after near-CDR3 collapse. The motif also exists in V references; the residual association, rather than the existence of two alanines, is the lead. S68/glycine-poor CDR2 retains median directional OR **2.93 → 2.39**, in 5/5 → 4/4 supported studies. Its joint state was absent from the 73 checked V references, which does not exclude missing germlines. These are the two highlighted follow-up candidates.

Two survivors have published counterparts: C55/CDR3 cysteine and F42/long CDR3. Three tests weaken, two vary in direction, and 54 lack enough comparable data. A separate inventory contains 23 exact J-reference motifs and 95 further junction/FR4 rules with plausible inheritance. “Insufficient” and “inheritance plausible” are not biological disproof or verified inheritance.

The Data library supplies links and access terms for 28 repositories, study datasets and relevant general archives. The supplied Drive folder is INDI2; six of its BioProjects are additional to our current analysis, and all six also occur in OAS-nano. OAS-nano offers twelve additional studies in total. Only metadata and access catalogs were acquired; bulk sequence archives have not been imported. New studies should remain a future validation pool until hypotheses and analysis definitions are frozen.

### Earlier P15 neighborhood follow-up

Background explains part of P15–I39/CDR1 charge, but not all of it. The association remains a source-dependent research lead. A related P15–A54/charge interaction survives several controls in the large sources, but weakens or reverses in a smaller source under stricter conditioning. This charge-modulation analysis uses a different estimand from the new binary association screen and remains exploratory.

## P15–I39: what the controls change

The effect is **OR(P15,I39 | CDR1 charge −1…+1) / OR(P15,I39 | other charge)**, within FERG. Charge is K+R−D−E. It is an odds-modulation ratio, **not ordinary lift**. A ratio of 1 means no charge-dependent modulation of that pair association.

| Source | Raw ratio | Reference + run + CDR1 length + mismatch bins | Same controls after near-CDR3 collapsing | Eligible representatives after that collapsing |
|---|---:|---:|---:|---:|
| PRJNA642677, alpaca | 1.87 | 1.02 | 1.17 | 67,125 |
| PRJEB7678, llama | 2.61 | 2.19 | 2.16 | 65,235 |
| PRJNA321369, Bactrian camel | 1.33 | Insufficient contrast | Insufficient contrast | 0 |
| PRJDB7792, alpaca | 1.87 | Insufficient contrast | Insufficient contrast | 0 |
| PRJNA638614, alpaca | 1.67 | 1.98 | 1.81 | 116,559 |
| PRJDB2382, alpaca library | 3.86 | Insufficient contrast | Insufficient contrast | 0 |
| PRJEB25673, selected library | 3.71 | Insufficient contrast | Insufficient contrast | 0 |

Before clone collapsing, the strict adjusted count-model intervals are 0.926–1.125, 1.981–2.416 and 1.829–2.137 for the three estimable sources. After collapsing they are 1.006–1.352, 1.945–2.409 and 1.663–1.977. These intervals treat the retained proxy groups as independent units; they do **not** measure donor-level uncertainty or probability of a biological mechanism.

The reference-only and less restrictive run/reference/length analyses retain more sources. Inverse-variance weighted log contrasts summarize eligible strata; subgroup heterogeneity is often high (strict I² about 0.89, 0.48 and 0.95 in the three large estimable sources). Thus a single summary is not a universal effect. Coverage changes also change the population being summarized.

Two additional exploratory challenges are retained in the atlas:

- Exact masked-framework matching leaves enough contrast only in the llama source: ratio 3.72, 14,441 eligible representatives. It cannot resolve the other sources.
- Collapsing near-CDR3 groups **across runs**, then adjusting for reference/length/mismatch, retains the main signals but reverses the selected-library source on only 1,558 representatives. This emphasizes context and selection sensitivity.

## Related patterns

All six pairs among 12L, 15P, 39I and 54A were tested with the same charge contrast. **P15–A54** is the most consistent related lead under run/reference/length controls: ratios below 1 in all five estimable sources. Under the stricter controls plus near-CDR3 collapsing, the ratios are approximately **0.56, 0.61 and 0.12** in PRJNA642677, PRJEB7678 and PRJNA638614. The small PRJDB7792 contrast reverses to **1.15**, based on only 250 eligible representatives. Conditioning additionally on the other neighborhood positions also weakens that small-source result.

This is an interesting conditional pattern, not a universal antagonistic mechanism. The other four neighborhood combinations have reversals or insufficient coverage. Every result is retained in [germline_results.json](germline_results.json); no new multiplicity-controlled or fresh-validation claim is made.

## Germline and clone controls: strengths and limits

We downloaded the current [IMGT alpaca V/J references](https://www.imgt.org/vquest/refseqh.html), preserving nucleotide FASTA, headers, translated sequences, download date and SHA256. Of 84 V reference records, **73 functional, sufficiently complete sequences** were retained. The installed AntPack reference had only seven alpaca V sequences.

Assignment uses the same occupied framework columns for all references, excludes all CDR1/CDR2 positions and masks 12, 15, 39 and 54. All tied best references remain an ambiguity set. A sensitivity includes CDR2; another requires a unique ≥90% identity match. These are **amino-acid nearest-reference backgrounds**, not validated germline allele calls. Alpaca reference similarity is especially limited for llama/Bactrian sources; provisional IMGT names need not identify distinct mapped genes. Mismatch burden is background AA distance, not a measured somatic mutation rate.

The common focal subset contains **881,880** previously deduplicated FERG representatives. Original full-sequence hashes recovered complete insertion-aware CDR3 and run information for **879,995 (99.79%)**; recovery exceeded 99% in every source. Clone sensitivities compare with the recovered-only baseline. Original sequence and cross-study proxy-overlap exclusions are preserved.

Near-CDR3 groups are equal-length connected components under at most one amino-acid substitution, within run × masked-reference ambiguity set × observed FR4 motif. The minimum sequence hash selects a representative, without looking at the tested state. Transitive chains can extend beyond one substitution; largest components and retained counts are recorded. Exact-CDR3 and across-run sensitivities are also provided. These controls remove considerable redundancy but **do not recover biological clones** without nucleotide/donor/lineage information.

Public ENA metadata identify species and sample context. Some runs share an animal or represent different selection stages. PRJEB25673 names a bacterial library host, not an animal species. Seven studies are not seven independent animals or interchangeable populations.

## Literature and novelty audit

The source paper [Zhang et al. 2025](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1647230/full) provides concrete charge/length claims and discusses germline-associated residues including I39. We matched its H=+0.1 charge convention for the seven regional transfer checks. CDR3 and FR3 charge remain negatively associated with CDR3 length in all seven sources. CDR2 reverses in two sources; CDR1 reverses in the Bactrian source. Several effects diminish after hallmark conditioning. FR4 was a published exception, so it is not scored as a failed universal negative prediction. Different populations, selection protocols and unresolved repertoire overlap prevent calling these independent replications or refutations.

[Wang et al. 2024](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2024.1447212/full) and the [2023 germline/conformation study](https://www.nature.com/articles/s42003-023-05241-y) provide relevant biological context. They do not establish the exact new charge interactions. The six initial recurring pairs include F42/long CDR3, a published relationship, and four correlated aromatic-CDR1/scaffold markers.

Of the 174 rule-screen passes, **23 exact six-residue junction motifs occur in J references**, 139 have related scaffold or J-gene literature context, and 12 have no assigned literature match. “Related” does not mean that an exact rule was previously demonstrated. Most exact rules have not had an exhaustive novelty review. The J matches are reference-encoded patterns, not independent functional validation.

Targeted searches included P15/I39/VHH, IMGT15/CDR1/charge, IMGT24/IMGT25, P15/A54/VHH and IMGT15/IMGT54/charge. No exact published interaction claim was located for the principal P15/I39, P15/A54 or 24A/25A hypotheses. This supports **candidate novelty only**, not “completely novel.” The local workflow combines established methods; no novel mathematical invention is claimed. Elicit was unavailable on this account; searches used public primary sources and official reference databases.

## Confidence, lift, excitement and power

- **Rule confidence:** conditional frequency, summarized by the median across eligible sources. It is not the probability that the rule is true.
- **Lift:** conditional frequency divided by the same-family baseline. The atlas also exposes absolute frequency gain, numerators/denominators and uncertainty by source.
- **Recurrence:** direction count under each analysis's stated eligibility criteria. The rule screen uses its original thresholds; finer follow-ups use different per-stratum criteria. Do not interchange their denominators.
- **Information beyond simpler explanations:** connected-information bits for higher-order tests and held-study predictive gain for residue models. Neither is a folding metric.
- **Rule triage score:** 100 × recurrence fraction × min(1, |log₂ lift|) × min(1, log₁₀(1+minimum support)/3). This explicit descriptive score is comparable within rules only. It does not include novelty, ancestry robustness or experimental benefit, so those are displayed separately.
- **Statistical power:** not estimated post hoc from related repertoire rows. Planning an experiment requires independent sample sizes, noise and a target effect. Per-study intervals and smallest cell sizes expose current precision/support limitations instead.

The unsuccessful-results view distinguishes failed local tests from literature claims: 0/15 initial higher-order and 0/160 subsequent candidates met all operational criteria; five of six residue targets did not improve in both held sources with added CDR features. Reviewed but unimplemented methods are **not** recorded as failures. No result warrants updating the designer yet. The next decisive evidence is a genuinely new source with nucleotide lineage metadata, followed by measured perturbation outcomes for selected backgrounds.

## Reproduction and verification

From the repository root, use the existing local environment:

```sh
.venv/bin/python analysis/association_atlas/fetch_metadata.py
.venv/bin/python analysis/association_atlas/prepare.py
.venv/bin/python analysis/association_atlas/analyze.py
.venv/bin/python analysis/association_atlas/build_registry.py
.venv/bin/python analysis/association_atlas/build_atlas.py
MPLCONFIGDIR=/tmp/vhh-mpl .venv/bin/python analysis/association_atlas/plot_figures.py
.venv/bin/python -m pytest -q
```

The downloaded reference files are pinned locally. `prepare.py` reuses completed caches; remove or version `.cache/association_atlas` when changing input/QC/reference definitions. Only the seven final named study files are analyzed, never intermediate overlap caches. Original data and active designer assets remain unchanged.

60 project tests passed, including modulation orientation, non-circular assignment masks, retained ties, exact connected-component behavior, deterministic representatives, full registry coverage and recovery auditing. Browser verification checks every entry's detail rendering, all controls, source selections, filters, keyboard selection and 390px layouts. The final audit records artifact checksums and QA results.

### Earlier evidence-map clarity revision

The main view now separates **blue: our data + a matching published relationship**, **purple: data-led discoveries**, and **orange: a published relationship with mixed results here**. Green germline-reference motifs, gold related literature and grey unassessed matches remain distinct. Three broad relationships meet the blue description: F42/long CDR3, CDR3 length/FR3 charge, and CDR3 length/CDR3 charge. This is source concordance, not proof of independent replication or a beneficial mutation.

The comparable dot map now includes 174 rule passes plus six recurring initial pairs (180 points), so the blue overlap and data-led adjacent-position pair are visible directly. Equal-size, differently shaped points replace the similar-colour encoding. Each selected rule/pair includes a real source example with baseline frequency, conditional frequency, counts and their ratio; correlations and charge interactions explain their different metrics separately. The original numerical analysis was unchanged by that presentation revision. The new ancestry analysis is separately documented above. [Evidence-source overview PNG](evidence_sources.png).


For the expanded analysis, `analysis/ancestry_controls/recover.py` recovers full-loop/run provenance, `analyze.py` performs the 69 controls, and `annotate_results.py` adds reference/literature interpretation. `build_catalog.py` builds the reviewed database inventory from saved metadata. Rebuild the atlas and run `plot_results.py` after updating those outputs. These caches depend on input, numbering, grouping and reference definitions; invalidate/version them before changing any of those definitions. The current 69-test results include the corrected W118-anchored J alignment.
