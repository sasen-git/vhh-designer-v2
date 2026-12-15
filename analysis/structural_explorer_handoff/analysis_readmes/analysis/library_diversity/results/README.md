# VHH collection diversity — 2026-11-23

The exact inventory contains **38,509,428 distinct complete VHH/single-domain candidate amino-acid sequences** across 19 source collections, including the recovered legacy library. This is an exact count under the eligibility definition below, not a count of independently validated functional VHHs.

114,720,147 mapped source/domain observations are retained. Uniform numbering inspected 72,401,797 distinct input strings. Incomplete, ambiguous and failed-numbering inputs remain linked to their original records but do not inflate the complete-domain count.

Using the same completeness definition, the recovered legacy library contains 3,322,882 unique complete domains. The expanded collection adds 35,186,546 complete domains beyond that baseline. Per-database additions beyond this baseline overlap one another and must not be summed.

## Database contribution

“Unique within database” removes duplicates inside that database. “Exclusive” is absent from every other included collection and is independent of acquisition order. “Adds after earlier rows” uses the displayed order, so its column sums to the global total. “Average marginal credit” splits a shared sequence equally among its databases; it also sums to the total.

These contributions compare complete-domain inventories. A newly counted full domain might complete a partial record already present in another collection. Partial-to-full compatibility has not been resolved, so complete-sequence exclusivity is not a claim that the biological molecule or every part of its sequence was previously unknown.

| Database | Unique within database | Exclusive | Adds after earlier rows | Average marginal credit |
|---|---:|---:|---:|---:|
| OAS-nano | 34,256,682 | 29,019,070 | 34,256,682 | 31,508,522.2 |
| INDI2 | 8,861,774 | 1,994,658 | 3,997,394 | 5,296,278.7 |
| Legacy library | 3,322,882 | 243,365 | 250,221 | 1,650,203.4 |
| ASD | 82,227 | 62 | 71 | 39,454.9 |
| ANDD | 19,810 | 2,567 | 4,049 | 7,390.8 |
| NanoLAS2 | 16,934 | 0 | 0 | 4,759.1 |
| PLAbDab-nano | 1,499 | 0 | 0 | 201.0 |
| TNP | 4,168 | 21 | 22 | 942.1 |
| SAbDab2 | 1,220 | 95 | 266 | 290.6 |
| AVIDbase | 639 | 0 | 0 | 82.1 |
| NAStructuralDB | 849 | 3 | 4 | 114.0 |
| CoV-AbDab | 512 | 42 | 53 | 143.7 |
| NanoSaurus | 691 | 172 | 195 | 259.6 |
| NanoMelt | 718 | 116 | 429 | 314.6 |
| NbThermo | 495 | 12 | 12 | 196.0 |
| Thera-SAbDab | 30 | 3 | 3 | 7.5 |
| NCBI Protein | 1,022 | 3 | 27 | 184.9 |
| NCBI Nucleotide | 343 | 0 | 0 | 71.7 |
| UniProt | 90 | 0 | 0 | 11.0 |

## Framework groups

These are operational framework similarity groups, not established biological subfamilies, germline genes or B-cell clones. They are also much finer than the designer’s categories based on a few hallmark positions. We concatenate IMGT framework regions, exclude all CDRs, deduplicate the frameworks, then use MMseqs2 Linclust at 95% actual alignment identity normalized by the longer sequence, ≥98% coverage of both sequences, greedy clustering and 80 k-mers per sequence. This is approximate clustering; representative choice and search sensitivity can split or merge borderline groups.

The full 95% workflow uses a cached initial candidate-match graph, followed by alignment/clustering, representative refinement and final merge. In the pinned MMseqs2 source the cached graph parameters choose the same initial k-mer length (14) and reduced alphabet (13). An equivalence audit on 5,000 frameworks produced identical ordinary-versus-reused 95% partitions. The shared graph uses hard links rather than extra data copies.

**The broader 90% groups use hierarchical refinement of the 95% groups.** The Linclust2 all-member gate checks every member against a proposed new representative before merging: ≥90% identity and ≥98% bidirectional coverage. This is a conservative operational coarsening, not an independent full 90% clustering run. These broader groups are unions of the 95% groups. The 100% endpoint counts exact framework strings without alignment or similarity merging; the three reported views are nested by construction.

| Framework identity | Groups | Multiple databases | Multiple NGS projects | Groups with ≥10 distinct domains |
|---|---:|---:|---:|---:|
| 90.0% | 9,992,264 | 1,885,297 | 511,065 | 429,135 |
| 95.0% | 18,530,230 | 3,455,870 | 351,649 | 361,288 |
| 100.0% | 31,556,945 | 5,518,589 | 153,546 | 116,550 |

The ≥10-domain column is a support filter, not proof that a group is biological. Low-frequency sequencing/PCR artifacts and engineered libraries can inflate fine-resolution counts. The supported-group count can increase at broader resolution: merging small groups can lift them above the support cutoff, even while the total number of groups decreases.

At 95% identity, 15,290,992 groups contain just one distinct sequence. The 361,288 groups with ≥10 distinct domains contain 37.6% of the complete inventory; 113,454 of those supported groups occur in multiple databases. Distinct sequences within a group are not necessarily independent clones.

Across all 361,288 supported 95% groups, **44,583 have at least 3 distinct complete sequences in each of at least 2 original NGS projects**. This is a separate cross-project check, not a subset restricted to the multi-database groups. Project accessions still do not guarantee independent donors or functional validation.

### Coverage sensitivity

Coverage calculations include all groups meeting the selected within-project presence cutoff. They are not restricted to the ≥10-sequence supported-group subset above, so their observed-group totals differ.

| Identity | Minimum distinct domains per project | Observed groups | Chao2 additional groups | Observed / estimated richness | Median project shared fraction |
|---|---:|---:|---:|---:|---:|
| 90.0% | 1 | 9,977,782 | 116,321,895 | 7.9% | 12.1% |
| 90.0% | 3 | 1,353,380 | 10,280,319 | 11.6% | 15.2% |
| 90.0% | 10 | 391,222 | 3,536,101 | 10.0% | 6.7% |
| 95.0% | 1 | 18,497,265 | 549,699,766 | 3.3% | 3.6% |
| 95.0% | 3 | 1,500,363 | 23,701,307 | 6.0% | 1.9% |
| 95.0% | 10 | 341,230 | 6,312,869 | 5.1% | 3.4% |
| 100.0% | 1 | 31,491,030 | 3,346,348,097 | 0.9% | 0.3% |
| 100.0% | 3 | 694,398 | 12,622,721 | 5.2% | 1.9% |
| 100.0% | 10 | 109,887 | 1,446,160 | 7.1% | 1.9% |

The related Wang/Zhang project accessions are also combined as one programme. Support counts use the union of distinct domain sequences, so the same sequence in both accessions is counted once. Pooling can promote a group over the ≥3-sequence threshold, so the observed total can change.

| Identity | Groups under combined-programme sampling | Observed / estimated richness |
|---|---:|---:|
| 90.0% | 1,398,469 | 9.5% |
| 95.0% | 1,534,476 | 4.8% |
| 100.0% | 709,158 | 3.2% |

## What the coverage estimate means

At 95% identity, requiring at least 3 distinct complete VHH sequences per project gives 1,500,363 observed groups across 19 original project groups. 1,445,357 occur in only one project and 41,751 in exactly two. The Chao2 diagnostic adds 23,701,307 potentially unseen groups, giving an observed/estimated ratio of 6.0%.

The median project has 1.9% of its qualifying framework groups also represented in other projects. This is empirical overlap within this snapshot, not a prediction for every future dataset.

**This percentage is not coverage of all possible, natural, functional or antigen-binding VHH space.** The global denominator cannot be identified from overlapping, selected repositories. Many database records are mirrors of the same experiment. We collapse NGS observations by original project accession; literature databases do not become independent biological samples. Different projects can still share animals, cohorts or laboratory protocols.

Chao2 is a lower-richness estimator under a sampling model, so observed/Chao2 is an optimistic coverage diagnostic within that model, not a calibrated probability or confidence interval. Unequal sequencing depth, species composition, library selection, PCR/sequencing artifacts and nonrandom study selection can invalidate its interpretation as a population bound. The report includes 1/3/10-sequence presence thresholds and a sensitivity analysis combining the related Wang/Zhang projects. Rarefaction uses exact project-subset expectations; shaded bands describe random project order, not uncertainty in the global universe.

Project overlap uses clusters fitted on the pooled collection; it is a descriptive overlap analysis, not prospective validation on an untouched study. No association-rule outcomes or designer scores were updated.

## Identity, provenance and assays

Exact amino-acid identity of a uniformly numbered complete IMGT 1–128 domain; insertions retained.

Source VHH/single-domain candidates; standard 20 AA, length 90–170, AntPack heavy-chain consensus identity ≥0.80, framework length 80–105, numbered anchors 23/41/104/118. Complete means positions 1 and 128 present. Does not prove folding, binding or natural origin.

Standardization is run once per distinct input string using AntPack 0.3.8.6.3. Tags outside the numbered domain are removed; genuine substitutions and insertions remain distinct. Partial sequences are not guessed or merged into full sequences. A complete numbered heavy domain does not establish camelid origin: provider-labelled VHHs, engineered single domains and a small number of explicitly marked candidate records remain distinguishable by source/scope.

Immutable original downloads remain untouched. The local index stores a sequence entity, every source observation, original project/run fields, original construct/domain offsets where available, and retrievable native row/member pointers. Unknown study/assay metadata stay unknown. Original nucleotide records and read data are not counted as extra protein sequences unless a supplied CDS translation was recovered. Known VNARs and conventional antibody entries from mixed resources are excluded.

The explicit thermal/yield/refolding table retains 1,684 measurement observations; 1,605 link to 726 complete inventory sequences. All other source-native binding, structural and assay fields remain in their indexed records and original downloads. Repeated measurements across databases were not averaged or asserted to be independent. Multi-domain construct assays retain construct-level context.

The snapshot excludes SNAC-DB from analysis because of its additional reserved mining/AI rights; metadata-only ABCD entries, unavailable bulk repositories, untranslated original reads and absent sequences are not counted. The 29 NbThermo records without a supplied sequence remain assay records. Source-specific exclusions are recorded in curated_qc.json.

## Local outputs

`data_library/derived/crossdb-v1/sequences.parquet`: one entity per complete amino-acid domain, stable SHA256 identifiers, framework IDs and database membership.

`observation_links.parquet` + `input_domain_map.parquet`: source/study/run/native record references and all retained numbering outcomes. Original observations retain the actual input sequence and source-native links.

`sequence_studies.parquet`, `measured_assay_observations.parquet`, `sequence_assays.parquet`: many-to-many provenance, without duplicated sequences or lost assay context.

`clusters_*/membership.parquet`, `groups.parquet`, `study_counts.parquet`: every framework-group assignment and project contribution. `work.duckdb` provides local views; all bulk data stay outside Git.

## Method references

- [OAS-nano resource and processing](https://doi.org/10.1093/nar/gkag1009).

- [MMseqs2 official clustering documentation](https://github.com/soedinglab/MMseqs2/wiki).

- [Linclust: clustering huge protein sequence sets in linear time](https://doi.org/10.1038/s41467-018-04964-5).

- [AntPack annotation documentation](https://antpack.readthedocs.io/en/latest/index.html).

- [Chao & Jost: coverage-based rarefaction and extrapolation](https://doi.org/10.1890/11-1952.1).

- [Chao & Colwell: richness with incidence data and incomplete sampling](https://www.idescat.cat/sort/sort411/41.1.1.chao-colwell.pdf).

- [Inventory statistics meet big data: complications for estimating numbers of species](https://pmc.ncbi.nlm.nih.gov/articles/PMC7229767/).

## Original-project linkage

38,361,789 complete sequence identities (99.6%) have an original NGS-project link. 147,639 do not; their available native records and source information remain attached. The 19 project groups are not assumed to represent independent animals.

7,249,239 complete identities occur in multiple databases, but only 50,876 have links to ≥2 original NGS projects. Of the identities shared between databases, 34,760 also have multiple NGS-project links. Missing project metadata prevents treating the remainder as a proven biological single-study set.

| Project pair | Exact complete sequences shared |
|---|---:|
| PRJNA638614 + PRJNA814713 | 44,051 |
| PRJNA1148326 + PRJNA1291406 | 5,505 |
| PRJDB11899 + PRJDB13473 | 1,310 |
| PRJDB11899 + PRJDB7792 | 9 |
| PRJEB7678 + PRJNA1291406 | 1 |

The largest pair is not automatically pooled as one animal: the original PRJNA638614 paper describes the male alpaca Tyson, whereas the PRJNA814713 paper describes the female alpaca Funny. Shared exact sequences alone do not prove a shared donor, contamination, or independent functional replication. The same research programme and similar laboratory processing can still create dependence. [Hanke et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7473855/); [Hanke et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8956255/).

| Original project group | Distinct complete sequences |
|---|---:|
| PRJNA1148326 | 14,254,628 |
| PRJNA1291406 | 9,015,366 |
| PRJNA642677 | 3,432,280 |
| PRJDB11899 | 2,801,583 |
| PRJEB7678 | 2,752,565 |
| PRJNA814713 | 2,110,103 |
| PRJNA638614 | 1,908,345 |
| https://doi.org/10.5281/zenodo.18679417 | 1,604,481 |
| PRJDB13473 | 299,330 |
| PRJNA756264 | 59,524 |
| PRJEB25673 | 49,229 |
| PRJNA321369 | 47,210 |
| PRJNA1066481 | 39,004 |
| PRJNA830746 | 32,802 |
| PRJNA984324 | 5,355 |
| PRJEB88774 | 583 |
| PRJDB7792 | 247 |
| PRJDB2382 | 18 |
| PRJEB85614 | 12 |

The related Wang/Zhang accessions account for 23,264,489 distinct complete sequences, or 60.4% of the entire complete inventory. This concentration and the wide range of project sizes are further reasons to treat the coverage estimates as conditional diagnostics. [Original programme report](https://pmc.ncbi.nlm.nih.gov/articles/PMC12394203/).


## Near-complete records retained separately

20,425,331 distinct near-complete domain strings were also deduplicated across sources. These exact partial-domain strings are also deduplicated, but must not be added to the complete VHH total. Missing residues can hide identity with existing full sequences. No prefix/suffix was imputed; partial-to-full biological equivalence has not been resolved.


## Protein completeness and original quality flags

The main count applies a uniform protein-domain completeness rule; it does not require every provider’s nucleotide-productivity or completeness label to be positive. Native flags are retained and must be used when selecting a biological analysis cohort. In OAS-nano source observations that pass this protein-domain rule:

| Native productivity label | Complete-domain source observations |
|---|---:|
| Productive | 48,477,514 |
| Nonproductive | 447,134 |
| Not supplied | 5,736,772 |

These are source observations, not additional unique VHHs. Native completeness and uniform protein-domain completeness are different definitions. A numbered, stop-free amino-acid string can originate from a rearrangement flagged as nonproductive. Thus the headline is an exact inventory of **candidate sequence identities**, not an exact census of real functional VHH molecules. Before association mining, use native productivity, read/consensus support, error control and study/clone-aware sampling; even a supported framework group is not experimental evidence of folding.


## Figures and tables

- Database contributions: [PNG](database-contributions.png) · [SVG](database-contributions.svg)
- Framework groups and their contributing databases: [PNG](framework-diversity.png) · [SVG](framework-diversity.svg)
- Database overlap for sequences and supported groups: [PNG](database-overlap.png) · [SVG](database-overlap.svg)
- Conditional coverage and study accumulation: [PNG](coverage.png) · [SVG](coverage.svg)
- [Exact database contribution table](database_contributions.csv)
- [Framework contributions by database and resolution](framework_contributions.csv)
- [Largest framework groups and their sources](largest_framework_groups.csv)
- [Group support distribution](group_size_distribution.csv)
- [Pairwise framework overlap, counts and row percentages](framework_overlap.csv)


## Verification and storage

24 automated code checks and 86 full-inventory consistency checks passed. The canonical numbering audit rechecked 7,776 sequences from the final inventory without a difference. All 18 chart configurations and 18 representative control states were checked; rendered charts were inspected at desktop and narrow phone sizes and in dark mode. The exact-count disclosure remains readable on a narrow phone. See [verification records](checks.json) and [browser checks](visual_qa/browser_checks.json).

Reproducible comparison scratch was removed after verification. Original downloads, numbered sequences, source/study/assay links, cluster assignments, reports and audit records remain. The local query views were checked after cleanup. Free-space readings are recorded in [the cleanup record](cache_cleanup.json); filesystem space reclamation can lag behind removal.
