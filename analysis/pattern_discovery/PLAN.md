# Framework pattern discovery — frozen first-pass protocol

Date: 2026-11-21. This protocol is written before inspecting new association matrices. It is exploratory research with a locked validation partition, not a preregistered clinical study.

Discovery-only amendment, before opening validation results: require observed positions in at least 50% of eligible conditional discovery records for the primary shortlist. IMGT10/73 are usually unoccupied and produced inflated raw MI from 53/958 observed records. The first selection run was stopped before its locked-state file or validation results existed. All matrix cells remain available with support; low-coverage cells are masked in the main heatmaps. Also examine the top ten hallmark/CDR signals with study-only conditioning, keeping those between-tetrad hypotheses separate from within-tetrad results. The exact-CDR3 redundancy proxy additionally includes CDR1/2 lengths. Study balancing is a 50,000-proxy cap, not identical final counts. Conditional regressions use equal study weights.

## Data and counting

Use all eight migrated full-IMGT CSV shards. Re-number their original complete amino-acid sequences with AntPack IMGT; do not trust the historical CDR strings, which omit insertion-coded residues. Require canonical amino acids, heavy-domain assignment, numbering identity ≥0.8, a contiguous annotated domain, and canonical cysteines at IMGT23/104. Report excluded rows and annotation changes. Do not infer folding success from natural occurrence.

Extract all framework positions (IMGT1–26,39–55,66–104,118–128), full insertion-aware CDR1/2/3, explicit missing-position masks, study/accession provenance, sequence hashes and exact-CDR3 proxy groups. Framework insertions are retained in provenance but base-position matrices do not merge them into another position. Count amino-acid sequences once for discovery/validation leakage control; exact identical sequences cannot appear in both partitions.

No donor/true lineage identifiers are assumed. One representative per study × hallmark tetrad × exact CDR3 is a redundancy sensitivity analysis, not validated clonotyping. Replication units are studies, never arbitrary file shards. Unknown-provenance data support description only. Source names and group sizes will be audited before group splitting, without viewing association outcomes.

## Matrix stack

1. Per-study/per-hallmark position × residue frequencies, valid support, entropy and dominance.
2. Framework position × framework position MI, within-study/within-hallmark MI, and enrichment; intra-FR and inter-FR annotations.
3. Full-CDR characteristic × framework residue effects: length, integer charge proxy (K+R−D−E, histidine separate), cysteine, aromatics, glycine/proline, hydrophobicity, terminal motif. Show continuous effects and prespecified bins; correct lengths before comparisons.
4. Cross-region charge/hydrophobicity matrices. Never regress a component on a total containing that component: this can create artificial compensation. Compare unconditional, length-adjusted, and study/hallmark-stratified associations.
5. Focused three-variable tables for discovery-selected pairs and CDR interactions. Compare the joint distribution against all pairwise terms via iterative proportional fitting. Add a fourth variable only if validation supports incremental structure and enough cells remain populated.
6. Structure-contact triangulation using the 33 experimental VHH references, with mapped positions and missing coverage; physical proximity is supporting evidence, not proof of functional coupling.

## Selection, validation and uncertainty

Choose deterministic whole-study discovery/validation groups after provenance census; keep the validation group fixed before looking at association results. Balance discovery across studies. Rank effect sizes with support and coverage, not raw p-values from millions of related reads. Avoid family-defining positions as outcome signals within their own defining family. Do not interpret CDR cysteine associations conditioned on a total-cysteine-defined C2/C4 class as independent biology.

For shortlisted pairs, report signed enrichment/odds ratios and counts separately by study and hallmark, with leave-study-out consistency. Require substantial occurrence of both states, at least two distinct studies for a cross-study claim, and the same direction in untouched validation. Report multiplicity for every tested shortlist and distinguish screening from confirmation. Study-block intervals require enough study units; otherwise show individual study estimates rather than falsely precise intervals.

Higher-order effects must improve held-out prediction or discrepancy beyond lower-order terms. Stop at insufficient independent support, unstable signs, or no held-out improvement. Do not search until a desired positive finding appears. Natural-sequence association is not functional epistasis; expression/stability/binding labels and designed perturbations are required for that claim.

## Research comparison

Compare interpretable conditional models and sparse Potts/pseudolikelihood with recent antibody-specific, evolution-aware and region-aware approaches. Neural attention/MI scores are hypotheses unless benchmarked with negative controls and held-out outcomes. Record publication/preprint status, required data, computational feasibility and VHH transfer limitations. No remote model submission or paid prediction is required.
