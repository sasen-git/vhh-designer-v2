# Hallmark and vernier diversity

This analysis describes the expanded complete-domain inventory without changing
the designer, rules, assay records, or immutable source downloads. The historical
128-pattern panel comes from `SUB_Summary` in the recovered subfamily workbook.
It is a selected panel (at least 5,000 original records per pattern), not an
exhaustive taxonomy. The full workbook contains 13,037 tetrads.

The finished report, scientific figures, and export tables are under `results/`.
Bulk reusable annotations and group membership are stored in the gitignored
`data_library/derived/hallmark-v1/` directory. Every annotation retains the exact
full-domain SHA256 identifier used by the source/study/assay index.

## Reproduce

From the repository root, using its Python environment:

1. Run `annotate.py` to recover four-position hallmarks and full CDR1/2/3 strings.
2. Run `vernier_annotate.py` to recover the designer's existing 17-position
   signature. These two annotation passes can run independently.
3. After step 1, run `analyze.py` for the historical panel's exact counts, study
   incidence, length distributions, distinct CDR counts, and sampled similarity.
4. After steps 2 and 3, run `vernier_analyze.py`. It counts every joint signature
   within the panel and analyzes CDR variability in every subgroup with at least
   10 distinct full domains. It uses disjoint hash partitions, a 16 GB spill cap,
   and checks the 170 GiB free-space reserve before each aggregation batch.
5. Run `report.py` for figures, methods, and the inline comparison.
6. Run `test_metrics.py` through pytest; use the browser environment for
   `qa_browser.py`, which checks controls, saved state, and actual chart configs.

Annotation row groups and completed aggregation partitions are resumable.
Outputs refer to one immutable input snapshot. If the source inventory,
numbering version, or metric definitions change, use a new output version rather
than mixing old cached parts into a new analysis. A failed zero-byte or temporary
output must be inspected before retrying; never delete source downloads to free
space for this analysis.

## Interpret

- A hallmark is IMGT 42/49/50/52. The vernier signature is IMGT
  2/4/41/47/52/66/67/68/69/71/76/78/82/87/89/91/94. Position 52 overlaps, giving
  20 unique positions in the joint signature. Neither grouping establishes a
  germline family, clone, or autonomous folding capability.
- Study presence is counted at >=1, >=10, and >=100 distinct domains per original
  NGS project group. Databases that mirror the same project do not create
  replication. A sensitivity analysis combines the related Wang/Zhang projects
  using the union of full-domain identities.
- Length distributions and CDR-string counts are exact. Raw extrema can contain
  sequencing/annotation artifacts; central ranges are reported separately.
- Similarity is normalized Levenshtein similarity. Sampling uses deterministic
  SHA256-bottom domain subsets and seeded pairs; identical CDRs on different full
  domains retain their weight. The per-group sample sizes are exported.
- Pair-distribution percentiles are not confidence intervals. These descriptive
  summaries are not clone-adjusted, germline-adjusted, or study-balanced tests of
  new associations. No claim of functional or global VHH-space coverage follows
  from cross-project presence alone.
