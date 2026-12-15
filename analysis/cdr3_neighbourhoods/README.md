# Fixed-length CDR3 neighbours

Open [the visual report](results/report.html) or [the narrative](results/report.md).

This directory contains a completed exploratory analysis across all hallmark families. Large data live in `data_library/derived/cdr3-neighbourhoods-v1/`; original inventory, annotations and provenance remain unchanged. The report distinguishes exhaustive catalogue results from the smaller study-balanced inference panel.

## Query any observed CDR3

From the project root:

```bash
.venv/bin/python analysis/cdr3_neighbourhoods/inspect_cdr3.py AADPRSTVCYDFPAMFGYTY --radius 2 --output /private/tmp/cdr3-neighbours.csv
```

The CSV includes every distance-0/1/2 neighbour, ordered by Hamming count then BLOSUM penalty, with context diversity and original-study coverage. The complete graph has 114,066,237 edges. Unlike a greedy partition, it retains neighbours across bucket boundaries.

## Reproduction order

The native helpers require a C++17 compiler. Python uses the existing project environment; exact versions and source hashes are recorded in `results/manifest.json`. Run from the project root. Inputs are existing verified inventory/annotation shards and the prior full-domain study-balanced sample, not an internet refresh. Some preparation steps cache outputs; use a separate derived directory for a changed input version rather than silently mixing caches.

```bash
.venv/bin/python analysis/cdr3_neighbourhoods/catalogue.py
.venv/bin/python analysis/cdr3_neighbourhoods/export_nodes.py
.venv/bin/python analysis/cdr3_neighbourhoods/prepare.py
.venv/bin/python analysis/cdr3_neighbourhoods/prepare_search_inputs.py
clang++ -O3 -std=c++17 analysis/cdr3_neighbourhoods/neighbours.cpp -o /private/tmp/vhh-cdr3-neighbours
clang++ -O3 -std=c++17 analysis/cdr3_neighbourhoods/buckets.cpp -o /private/tmp/vhh-cdr3-buckets
clang++ -O3 -std=c++17 analysis/cdr3_neighbourhoods/select_pairs.cpp -o /private/tmp/vhh-cdr3-select-pairs
```

Native full-catalogue search and buckets:

```bash
/private/tmp/vhh-cdr3-neighbours data_library/derived/cdr3-neighbourhoods-v1/nodes.tsv data_library/derived/cdr3-neighbourhoods-v1/full_edges_r2.bin 2 data_library/derived/cdr3-neighbourhoods-v1/blosum62.txt
/private/tmp/vhh-cdr3-buckets data_library/derived/cdr3-neighbourhoods-v1/full_edges_r2.bin data_library/derived/cdr3-neighbourhoods-v1/node_weights.txt data_library/derived/cdr3-neighbourhoods-v1/full_buckets_r
.venv/bin/python analysis/cdr3_neighbourhoods/context_catalogue.py
.venv/bin/python analysis/cdr3_neighbourhoods/export_verify_full.py
.venv/bin/python analysis/cdr3_neighbourhoods/source_coverage.py
```

Panel search and directed comparison selection (354355 is the verified panel-node count, not the full-catalogue count):

```bash
/private/tmp/vhh-cdr3-neighbours data_library/derived/cdr3-neighbourhoods-v1/panel_nodes.tsv data_library/derived/cdr3-neighbourhoods-v1/panel_edges_r4.bin 4 data_library/derived/cdr3-neighbourhoods-v1/blosum62.txt
/private/tmp/vhh-cdr3-select-pairs data_library/derived/cdr3-neighbourhoods-v1/context_representatives.tsv data_library/derived/cdr3-neighbourhoods-v1/panel_edges_r4.bin data_library/derived/cdr3-neighbourhoods-v1/selected_pairs.bin 354355
.venv/bin/python analysis/cdr3_neighbourhoods/pair_features.py
.venv/bin/python analysis/cdr3_neighbourhoods/alignment_check.py
.venv/bin/python analysis/cdr3_neighbourhoods/context_statistics.py
.venv/bin/python analysis/cdr3_neighbourhoods/substitutions.py
.venv/bin/python analysis/cdr3_neighbourhoods/site_associations.py
.venv/bin/python analysis/cdr3_neighbourhoods/severity.py
.venv/bin/python analysis/cdr3_neighbourhoods/length_strata.py
.venv/bin/python analysis/cdr3_neighbourhoods/validate_controls.py
.venv/bin/python analysis/cdr3_neighbourhoods/verify.py
.venv/bin/python analysis/cdr3_neighbourhoods/examples.py
.venv/bin/python analysis/cdr3_neighbourhoods/figures.py
.venv/bin/python analysis/cdr3_neighbourhoods/build_report.py
```

## Data dictionary

- `nodes.parquet`: full-catalogue node IDs, exact CDR3, length, full-domain and distinct context counts. IDs sorted by length and sequence, 0-based.
- `full_edges_r2.parquet`: unordered full-catalogue IDs `node_a,node_b`, exact Hamming `substitutions`, integer `blosum_penalty2` (divide by two for the report's BLOSUM penalty). These portable column names differ from the abbreviated native binary fields.
- `bucket_assignments.parquet`: each node's centre, distance and penalty at radius 1 and 2. Centre selection is greedy by full-domain support; not globally optimal and not necessarily the nearest of all eventual centres.
- `exact_context_diversity.parquet`: exact framework count and CDR1/2 length ranges for each CDR3; source bitmask retains original source union.
- `cdr3_study_coverage.parquet`: original-study and merged-programme counts. No row means no recovered study link, not proof of zero studies.
- `catalogue.duckdb`: convenient local views over those Parquet files. Absolute view paths need remapping after moving data.
- `domains.parquet`: detailed panel with original sequence IDs, source study/programme, species/donor/provider metadata, tied V/J protein proxies and full sequences.
- `panel_nodes.parquet`: **separate node namespace** for the 354,355 detailed-panel loops. Do not join panel node IDs directly to full-catalogue IDs; join by CDR3 sequence.
- `pair_features.parquet`: directed anchors/neighbours and matched controls, CDR1/2 edit similarity and lengths, framework context, study labels and component blocks. Pair columns `a,b,null` reference panel domain row indices, not node IDs.
- `substitution_features.parquet`: one-difference comparisons, lexical AA exchange, stem/middle region, context deltas, strict provider/donor flags. Arrows are bookkeeping, not evolutionary direction.
- `exact_residue_associations.parquet`: entire primary/provider site-state screen, including failed and uninformative tests.
- `raw.npz`: encoded 128 base IMGT positions; 0 means gap/missing. CDR3 base positions are zeroed and must never be used to reconstruct loops. Full loop strings and numbered examples retain insertions.

Intermediate binary formats are packed little endian: edge `(u32 a,u32 b,u8 distance,i16 penalty2)` = 11 bytes; pair `(u32 a,u32 b,u8 distance,u8 relation,i16 penalty2)` = 12 bytes; bucket `(u32 centre,u8 distance,i16 penalty2)` = 7 bytes. Relation 0 means same programme, 1 different programmes. Portable Parquet is preferred for reuse.

## Interpretation boundaries

No sequence pair is a verified ancestor–descendant pair. Clone identifiers are not established. The broad source-study proxy and inferred germline matching reduce but do not remove lineage, species, assay, synthetic-library, antigen and sequencing confounding. Graph components are dependence blocks, not biological clone calls. Variability in repositories does not establish functional tolerance. The largest single-source sequence count does not determine the uncertainty; independent programmes and backgrounds do.

The standalone HTML has embedded SVGs and example data. CSV/Parquet download links remain local. Six SVG/PNG figures can be reused separately with their captions and denominators intact.
