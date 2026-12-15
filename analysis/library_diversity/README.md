# Cross-database VHH inventory

This local analysis separates exact amino-acid identity, source observations,
experimental context, and approximate framework similarity groups. It does not
delete raw records or update the designer's rules or scores.

The rendered findings and scientific figures are in `results/` after completion.
The bulk index is gitignored under `data_library/derived/crossdb-v1/`.

Pipeline order:

1. `build.py native` snapshots the verified acquisition ledger and active Delta
   releases; `build.py legacy` retains the recovered library and original IDs.
2. `curated.py` applies resource-specific VHH filters, extracts native CDS
   translations, recovers declared AHo alignment sequences and separates domains
   in constructs. Original assay/structure records remain retrievable.
3. `normalize.py prepare`, then `normalize.py run`, run the same AntPack check on
   every distinct input string in bounded, resumable workers. `normalize.py extra`
   adds newly recovered small-source sequences if adapters were corrected after
   the initial large snapshot. Never edit adapters midway through a new run;
   start a new version directory for a new snapshot.
4. `inventory.py` builds exact domain entities and many-to-many provenance links,
   checks additive contributions, and creates local DuckDB views.
5. `assays.py` links the existing measured thermal/yield/refolding endpoint table
   without averaging duplicates or assigning construct assays independently to
   every component. Other assay fields stay in `native_curated_records`,
   `indi_native_assays`, and immutable native downloads.
6. `partials.py` deduplicates near-complete domain strings separately. They are
   not added to the full-domain total because missing ends may conceal matches.
   `study_links.py` audits original project linkage and exact overlap between
   projects independently of database mirroring.
7. `coordinate_shared.py` uses `shared_clustering.py` to build one initial
   candidate graph, run the full 95% Linclust2 workflow, and obtain
   broader 90% groups by merging 95% groups through the all-member identity and
   coverage gate. `families.py` aggregates database membership, project incidence,
   rarefaction and conditional Chao2 diagnostics. The 100% endpoint counts exact
   framework strings without alignment or similarity merging. The broad pass is hierarchical,
   not an independent full 90% run; the distinction is explicit in the report.
8. `report.py` exports figures, contributions, methods and an inline explorer.

`pipeline.py` waits for all 33 normalization shards in this snapshot, then runs
steps 4–8. `COMPLETE.json` is written only if those stages succeed. Query results
must also be reviewed before reporting conclusions.

Eligibility: standard 20 amino acids; numbered heavy-chain domain length 90–170;
AntPack consensus identity ≥0.80; numbered anchors 23/41/104/118; framework length
80–105; IMGT positions 1 and 128 present. CDR insertions are retained. This is a
consistent sequence-quality definition, not evidence of folding, binding or
natural camelid origin. Near-complete and failed inputs remain in the index.

Framework clusters are operational groups, not genes, clones, or a definitive
taxonomy. Database overlap cannot identify coverage of all possible VHH space.
Coverage diagnostics use original NGS project groups, with explicit sampling
limitations and no assertion that different accessions represent independent
donors. No association outcomes are tested on held-out datasets here.

Validation: `pytest analysis/library_diversity/test_diversity.py
analysis/data_library`; `audit_numbering.py` checks numbering idempotence on a
deterministic sample. Input row counts and exact uniqueness/contribution
invariants are checked by the analysis itself.
