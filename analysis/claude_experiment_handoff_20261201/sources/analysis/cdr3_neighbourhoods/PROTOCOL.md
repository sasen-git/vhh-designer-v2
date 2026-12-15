# Fixed-length CDR3 neighbourhoods and sequence-context associations

27 November 2026. Freeze before fitting new association outcomes. This is exploratory follow-up of an already studied database, not independent replication.

## Questions and scope

1. Exhaustively group every usable annotated full-domain inventory sequence by exact CDR3 length and sequence; retain all distinct non-CDR3 backgrounds. Do not use the older one-CDR3 representative sample to measure exact-CDR3 diversity.
2. Find exact fixed-length Hamming neighbours at distances one and two across the full distinct-CDR3 catalogue. Compare same-length sequences in register; compensating insertions/deletions are a separate gapped-alignment sensitivity, not silently relabelled substitutions. Use centre-based buckets with explicit distance shells, not connected components whose endpoints may be very dissimilar.
3. Rank first by substitution count and then by the symmetric BLOSUM62 substitution penalty, sum of (self-score(a)+self-score(b))/2−score(a,b) at changed positions. This ranks conservative substitutions before more dissimilar substitutions. It is a similarity score, not a folding-energy or causal-impact prediction. Separate charge changes, cysteine changes, proline/glycine changes, and hydrophobic/polar/aromatic group changes.
4. Use the existing study-balanced full-domain sample for detailed controlled inference; retain repeated CDR3s with different full sequences. Extend its exact neighbour search through distance four. Full-catalogue and sampled-inference denominators must be explicit.

## Sequence context

Compare framework identity at matched IMGT positions, and CDR1/2 length differences, gapped edit distance, sequence identity, charge and cysteine differences. Preserve insertion-containing loop strings. Treat CDR1/2 length changes as outcomes and as covariates in separate models, not interchangeable. Summarize within-study, across-disjoint-programme, same-ancestry and same-tetrad comparisons separately.

The primary descriptive comparison is distance 0/1/2/3/4 versus length-matched more-distant CDR3 controls. Match study/programme context, inferred ancestry and length where possible. Generate control pairs using only those covariates, never non-CDR3 similarity outcomes. Report reduced support when exact matching fails. Bound per-anchor contributions, and use independent programme/neighbourhood summaries rather than pretending every graph edge is independent.

## Specific substitutions

For single-substitution CDR3 neighbour pairs, orient amino-acid exchanges lexically (not as an evolutionary direction). Keep exact length and mutation coordinate. Pool across lengths only with explicitly labelled N-terminal, middle and C-terminal positions. Ask which framework states, CDR1/2 lengths, charges or sequences accompany the exchange. Use matched CDR3-background comparisons, source-study/germline controls and independent-neighbourhood weighting. Verify any strongest screen hits across multiple programmes and under alternative germline controls; apply multiplicity correction over the complete tested family. Keep same-CDR3/background controls and null/permutation checks.

Shared ancestry, somatic hypermutation, donor/clone structure, antigen selection, synthetic libraries and study overlap may explain correlations. Reliable true clone identities remain unavailable. Fixed length removes length confounding but does not establish causation. An observed substitution cannot be said to cause compensatory changes elsewhere without intervention or lineage/time-resolved evidence.

## Verification and outputs

Validate indexed neighbour search against brute force, all edge distances/lengths, biochemical ranking and no transitive bucket inflation. Use deterministic seeds/identifiers and bounded disk use preserving at least 170 GiB free. Export complete fixed-length/exact-group tables, full neighbourhood/bucket assignments, study-aware statistical tables, representative aligned sequences and a visual report with searchable examples. Separate exhaustive census, exact neighbour search, sampled comparisons and inferential evidence.

## Methods sources

- Henikoff & Henikoff (1992), BLOSUM: https://doi.org/10.1073/pnas.89.22.10915
- Biopython pairwise alignments: https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html
- Phylogenetic weighting limitations: https://pmc.ncbi.nlm.nih.gov/articles/PMC6818970/

## Completion record and exploratory additions — 28 November 2026

The full catalogue search completed at distances 1–2; the detailed panel search completed at distances 1–4. Inference uses CDR3 length ≥8, with all shorter loops retained in census outputs. At most two min-hash full domains per exact CDR3 × programme × V/J proxy × species context enter neighbour selection. Provider annotations, species, original study links and full ancestry tie sets are retained.

Within-programme summaries require ≥20 near-CDR3 components per programme and ≥5 programmes for inference. Programme t tests and score-sign-flip tests are combined conservatively with the larger p value. Components are weighting/uncertainty blocks, not verified clones. Across-programme intervals use programme-node resampling and remain descriptive without independent-edge p/q claims.

Outcome families: 45 global context tests per variant; 25 exact-length-mixture-standardised tests; 575 site-conservation tests; 48 chemical-property tests; 2,688 primary specific-exchange/property tests; 263,900 primary specific-exchange/residue-state tests; 8 primary biochemical-severity tests. FDR correction is separate for each explicitly named family. Rare/gappy site tests without five supported programmes are not treated as inferential.

During the audit, additional sensitivities were added to address identified weaknesses: control-loop abundance balancing, fixed exact-length mixture (180 common programme × length cells), gapped-CDR3 alignment preference, synthetic-source exclusion, exact same V/J and study restriction, matching tetrad in anchor/neighbour/control, and fixing CDR1/2 lengths in all three sequences. These are exploratory sensitivity checks, not independent confirmation. The random-versus-random negative control was separately seeded and fixed before viewing its outcomes. Representative alignment examples were selected for explanatory contrasts and must never be treated as independently selected discovery evidence.

All full-catalogue edge distances and both centre-radius assignments passed validation. Full controls were checked for exact matching and CDR3 distance ≥5. No original data or designer rules were altered. Complete code, outputs, methods and limitations are in the accompanying visual/narrative report.
