# Hallmark and vernier diversity — expanded inventory

The original 128-pattern panel is the `SUB_Summary` sheet of the recovered workbook. It selects patterns with at least 5,000 original records. The workbook's full framework summary contains 13,037 patterns. Thus the earlier description of 128 as all observed patterns was incorrect. This analysis preserves the actual panel rather than substituting the current top 128.

The expanded analysis inspects 38,509,428 complete-domain identities. 38,501,347 have all four hallmark positions and agree with the stored framework/CDR3 annotation. They contain 31,914 distinct tetrads, including 34,151,329 domains in the historical panel (88.70%). These are sequence candidates, not experimentally validated functional VHHs.

## Across-study presence

| Minimum distinct sequences per study | Patterns in ≥2 studies | Percent of 128 | Minimum studies | Maximum studies | After combining related Wang/Zhang projects |
|---|---:|---:|---:|---:|---:|
| 1 | 128 | 100.0% | 5 | 18 | 128 |
| 10 | 128 | 100.0% | 3 | 16 | 128 |
| 100 | 127 | 99.2% | 1 | 15 | 127 |


At ≥1 per project, minimum: FQCM; maximum: YERL, VGLW.


At ≥10 per project, minimum: FQCM; maximum: FERG, FERF.


At ≥100 per project, minimum: FQCM; maximum: FERG.


## Adding verniers

The 17-position signature uses IMGT 2, 4, 41, 47, 52, 66, 67, 68, 69, 71, 76, 78, 82, 87, 89, 91, 94. Position 52 overlaps with the four hallmarks, so the joint signature contains 20 distinct positions. Exact signatures define subgroups; these are not inferred germline genes or validated biological families.

Within the same 128 hallmark panel, 34,001,489 domains have complete vernier signatures. There are 4,278,322 exact joint groups, including 3,004,427 singletons. 237,346 groups have ≥10 distinct full domains; these contain 27,544,151 domains. Every supported group has CDR-length and sequence-similarity analysis in the compressed CSV.

| Per-study cutoff | Supported vernier groups in ≥2 studies | Percent of supported groups | Studies per group, min–max | After combining related projects |
|---|---:|---:|---:|---:|
| 1 | 146,585 | 61.76% | 0–15 | 125,066 |
| 10 | 36,257 | 15.28% | 0–14 | 27,101 |
| 100 | 4,757 | 2.00% | 0–11 | 3,638 |

At the one-sequence presence cutoff, the most widely shared exact signatures are VGLW / VLWGWYYADVFINLLML; FERG / VLWGGNYADVFINVLML, each in 15 projects. 72 supported groups have no indexed repertoire-project link; their study count of zero is unknown provenance, not evidence of biological absence.


## Measurement definitions

- **hallmark:** Exact amino acids at IMGT 42/49/50/52; original 128-pattern SUB_Summary panel, all >=5,000 original records.

- **count:** Each complete-domain amino-acid identity counted once globally; read abundance and database mirrors do not multiply counts.

- **studies:** Original NGS project accessions plus one author archive (19 groups), not database names or certified independent donors. Missing project metadata remains unknown.

- **length:** Full AntPack IMGT CDR regions including insertions; exact population histograms. p05-p95 is the central 90% of lengths, not a confidence interval.

- **similarity:** 1 - Levenshtein edit distance / longer CDR length. Identical strings = 100%; substitutions and insertions/deletions reduce the score. Not structural similarity or a standard alignment-identity percentage.

- **similarity_sampling:** Up to 2,048 deterministic SHA256-bottom distinct full domains per hallmark; 20,000 random distinct-domain pairs per CDR, or all pairs for small samples. Repeated CDR strings remain weighted by their occurrence across unique full domains. Empty CDR strings excluded from similarity only. Pair quantiles are descriptive, not biological confidence intervals.

- **same_length_identity:** Ungapped positional identity among sampled pairs whose CDR lengths match; conditional on equal length and therefore a different comparison population.

- **interpretation:** Pooled descriptive sequence diversity; not clone/germline-adjusted, donor-balanced, causal, functional, or novel-association validation. R50 alone is not proof of autonomous VHH function.

- **exclusions:** Missing hallmark position or disagreement with stored canonical framework/CDR3 numbering excluded and counted explicitly; no raw data or designer rules changed.

- **Vernier similarity sampling:** Same normalized Levenshtein similarity as hallmark analysis. Up to 256 SHA256-bottom domains and 2,000 random distinct-domain pairs per CDR; all pairs for small samples. This is descriptive sampled diversity, not clone-adjusted evidence.

- **Annotation exclusions:** 8,048 missing a hallmark and 33 numbering disagreements. Categories may overlap. The underlying sequence inventory is retained unchanged. Domains lacking a required vernier position are excluded from the vernier comparison; they are not assigned a consensus residue.

- **Study dependence:** Original project accessions are not necessarily independent animals. The study-count denominator is the 19 indexed repertoire project groups; missing study IDs do not prove absence from other studies. Sequence deduplication removes exact database mirrors but does not remove clonal relationships or selection bias.

- **Support cutoffs:** Stricter per-study thresholds disproportionately exclude rare groups and small studies. These percentages measure documented representation under the stated cutoff; they do not estimate biological uniqueness, global coverage, or the fraction of frameworks that cannot recur elsewhere.

- **Rare length outliers:** Full observed length ranges retain rare empty and extreme annotations. These are raw annotation extrema, not validated biological limits. Central 90% ranges are reported separately. Empty CDRs are omitted from pairwise similarity, but remain in the exact length and string inventories.

- **Interpretation:** A repeated hallmark or vernier signature is descriptive replication of that signature, not validation of a causal framework–CDR association. The CDR summaries pool distinct domains and are not germline-adjusted or study-balanced.


## Files

- `hallmark-counts.pdf` / `.svg` / `.png`: every one of the 128 patterns, counts and study representation.

- `cdr-variability-atlas.pdf`: all 128 patterns, full-CDR length and pairwise similarity distributions.

- `vernier-replication.pdf` / `.svg` / `.png`: per-hallmark sharing of supported vernier subgroups.

- `hallmark_counts_and_replication.csv`, `hallmark_by_study.csv`, `cdr_variability.csv`: exact counts and clearly labelled sampled similarity.

- `vernier_all_supported_groups.csv.gz`: every supported exact hallmark–vernier subgroup with CDR metrics and study counts.

- `all_observed_hallmarks.csv`: all observed tetrads, including those outside the historical panel.

- Bulk reusable annotations, group membership, per-study counts and samples are stored under `data_library/derived/hallmark-v1/`; raw source/study/assay links remain in the unchanged cross-database inventory.


## Validation

Five metric regression checks cover weighted length quantiles, identical-CDR weighting across distinct full domains, insertions/deletions, empty CDRs and a >13-residue CDR3. Exact count partitions, histogram totals, study-threshold ordering and full coverage of supported vernier groups are checked. All input full domains are reannotated; mismatches are excluded explicitly.

Final visual verification: 24 control combinations and 78 actual chart configurations passed; phone widths down to 320 px, dark mode, and saved-state restoration checked. No browser script errors were recorded. One of the 237,346 supported vernier groups has no nonempty annotated CDR2; its CDR2 similarity is explicitly unavailable, not zero.
