# VHH residue-switch analysis — 24 November 2026

The strongest interpretable A/C55 pattern is the cysteine arrangement across CDR1 and CDR3. Much of its apparent predictive strength follows inherited lineage and source composition. A smaller residual cysteine signal is a useful replication target in FERG/FGRG. No high-determination T/S57 switch emerged for FQRL.

Open **residue-switch-analysis.html** for the interactive report. It is self-contained and works offline. The three figures are also supplied as PNG, SVG and PDF.

## Scope and outcomes

- Screened the previous IMGT55/57/66 atlas for concentrated fixed pairs/triples in three-residue CDR3-length bins, spanning lengths 9–26.
- Selected 34 candidates; 28 had sufficient sequence/state/study support. Six remain explicitly unsupported. No position66 candidate met the concentration criterion.
- Primary models used 50,414 selected-state representatives. These come from the sampled, near-CDR3-filtered atlas, not every sequence in the larger database.
- Models predict the amino acid conditional on it belonging to the named pair/triple. Seed cases also retain OTHER in a separate sensitivity analysis.
- Provider nucleotide-derived V/J calls supported 27 cases. Five cases retained enough support after additionally requiring matching V reference species. These calls remain inferred, not verified donor genotypes.

## Main results

**FQRL57 (T/S):** other CDR/framework residues carry modest collective ranking signal; no stable length, charge, motif or local germline-divergence switch emerged. Within-study AUROC is 0.685 for the full model in the provider-call cohort, but 0.533 in the stricter reference-species subset. Frequency-only prediction is an essential baseline: the ancestry/gene model can overfit this case.

**FERG55 (A/C):** among pair-selected sequences with a CDR3 cysteine, C55 occurs in 97.3% when CDR1 lacks cysteine, versus 11.0% when CDR1 contains cysteine. These are pooled descriptive frequencies, not gene-adjusted probabilities. Exact study × provider V/J × organism × CDR3 length stratification, additionally controlling CDR1 cysteine, gives an exploratory CDR3-cysteine association of about +5.0 percentage points with C55 (unadjusted clustered 95% interval +2.0 to +7.9). It does not pass correction across the feature search.

**FARG55 (A/C):** the corresponding raw proportions are 98.5% versus 12.5%. The conditional estimate is imprecise (+8.0 percentage points, unadjusted interval −8.9 to +24.9). The strict reference-species subset contains only eight A55 examples, too few for the planned model.

**FGRG55 (A/C/S):** the most useful extension of the CDR3-cysteine lead. All-CDR3 features lower held-out error in 11/11 provider-call studies, by 9.1% on average; the cysteine feature group alone lowers error by 11.3%. Gene/study/length-matched localization suggests +15.9 percentage points in C55 for CDR3 cysteine after CDR1 cysteine adjustment, but this remains exploratory after global correction.

**FQRG55 (A/C/T):** the apparent extra framework contribution largely disappears with provider gene controls. The smaller two-cysteine model performs better than adding all remaining features. It should not be promoted as a new independent framework rule.

Additional leads are **LERG55** (two-cysteine model, 24.0% lower error, favorable direction in 9/10 studies), **FERA55** (full features improve 29.6% over the smaller cysteine model in 8/11 studies, with substantial heterogeneity), and **YQRV57** (all-CDR3 model, 23.0% lower error in 6/8 studies). None passes the expanded correction. FERA IMGT30=L is an exploratory localization clue only.

## Same-cohort prediction comparisons

Each study is held out from training and receives equal evaluation weight. Lower log loss is better. These values condition on the selected pair/triple and use only rows with consistent provider calls.

| Case | Rows | Studies | Gene + length | + CDR3 cysteine | Relative improvement | Full model |
|---|---:|---:|---:|---:|---:|---:|
| FQRL · 57 | 680 | 9 | 0.749 | 0.752 | -0.5% | 0.584 |
| FERG · 55 | 22,707 | 11 | 0.087 | 0.080 | +8.4% | 0.074 |
| FARG · 55 | 1,289 | 10 | 0.102 | 0.087 | +14.6% | 0.098 |
| FGRG · 55 | 1,886 | 11 | 0.354 | 0.314 | +11.3% | 0.329 |
| FQRG · 55 | 693 | 10 | 0.422 | 0.388 | +8.1% | 0.422 |

High overall accuracy is not high determination of both states. FERG full-model accuracy is 98.2%, while within-study balanced accuracy is only 57.0%; within-study AUROC is 0.819. Both majority-state prevalence and lineage differences matter. In the larger primary cohort with OTHER retained, full-model accuracy is 80.2% for FERG, 84.2% for FARG and 59.6% for FQRL. These OTHER checks use target-masked ancestry, not provider-gene controls.

## Search depth and statistical interpretation

The feature bank includes length, composition, charge proxy, biochemical groups, cysteine counts/locations, five residues at each endpoint, first-three/middle/last-three/center-five features, all framework/CDR1/CDR2 base positions, and 400 dipeptides in seed diagnostics. Gene-adjusted follow-ups separately test cysteine, charge, endpoints and local target-masked reference divergence.

Residual trees were evaluated at depths 1/2/3, then seed-selected feature templates were refitted in other tetrads at the same position, followed by an additional residual tree. No beneficial added tree/transfer layer passes the original joint correction. Larger models are not automatically better.

There are 366 original model comparisons and 576 expanded gene-sensitivity comparisons, corrected within their declared families. **Zero beneficial gene-adjusted model gains pass the expanded BH FDR threshold of 0.05.** The localization scan records 62,910 estimates; 10,108 pass the final overlap gate, and none passes that scan's joint correction. This does not establish absence of biological effects. It limits claims of confirmed new rules after an extensive exploratory search.

Programme bootstrap intervals condition on fitted predictions and do not retrain models. The exact-stratum scan requires at least five truly informative programmes, 100 informative rows and adequate predictor variation. This overlap gate was added during quality review; the analysis is not preregistered or an untouched external replication. Cysteine follow-ups were selected after examining these data.

## Biological interpretation and literature

CDR3 cysteine can participate in a noncanonical disulfide arrangement involving CDR1 or FR2. This general mechanism is already discussed in the primary [intracellular nanobody stabilization study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9683787/). Sequence co-occurrence here does not prove which cysteines bond.

The primary [Zhang et al. 2025 study](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1647230/full) explicitly relates CDR3-length-associated amino-acid patterns to germline usage, including C55 in IGHV3S65*01. The current work provides tetrad-specific conditional quantification and held-out-study checks, not evidence that the broad mechanism is novel.

Provider V/J calls were inferred from target-containing nucleotide sequences. They are a stronger conditioning sensitivity than nearest-amino-acid proxies, but not a leakage-free target-masked input or a verified germline label. Reference-species mismatches are common. Real donor germlines, clone identities and independent functional/structural validation remain the main limitations.

## Verification

- 28 cases passed target perturbation invariance for primary features.
- 301 stored fold files and 1,575,132 individual prediction rows were checked; scores were independently recomputed from stored probabilities.
- Study separation, sequence-ID coverage, class labels and transferred-template training provenance were checked.
- Local germline-divergence summaries also passed target perturbation checks, conditional on a fixed provider call.
- 136 canonical sequences across 34 tetrads were freshly renumbered; CDR1/2/3 strings, tetrad positions and 55/57/66 agreed with stored features.
- Static report scripts and all dropdown combinations are checked separately. Figures are visually inspected. No browser rendering claim is made.

## Files and reproducibility

The archive contains the HTML report, figure formats, all candidate/model/association tables, audits, protocol and analysis scripts. Raw sequences and stored per-fold predictions remain in the existing local data library and are not duplicated in this archive.

Core local outputs are under `analysis/cdr3_support/results/residue_switches/`; cohort/features, provider observations and per-fold predictions are under `data_library/derived/cdr3-support-v1/residue_switches/`. Scripts import the existing project analysis modules. SHA256 checksums are supplied in `manifest.json`.

No designer rules were updated. The most useful next independent test is within well-resolved donor V genes for the residual C55/CDR3-cysteine signal, especially FERG/FGRG, followed by matched mutations or structural assays.
