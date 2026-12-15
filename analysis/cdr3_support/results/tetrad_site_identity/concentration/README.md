# Which tetrads have the least spread within a length bin?

Using the broader sequence atlas, compare the amino-acid distributions at IMGT 55/57/66 within each of the six three-residue CDR3 bins. Every bin and position gets equal weight. Every study within a bin gets equal weight. Require at least 100 observations and five studies in **every** bin/site cell; six tetrads qualify.

FERG has the highest mean share belonging to the dominant amino acid: 54.5%, followed by FERA 52.1%, YQRL 45.2%, FERW 44.1%, FERF 42.3%, VGLW 37.4%. These are descriptive concentrations, not prediction accuracies.

Full-distribution Shannon entropy gives FERA and FERG an effective tie: 2.543 versus 2.546 bits. Their paired entropy difference is -0.002 bits, with a programme-bootstrap 95% interval of -0.232 to +0.137. Do not interpret the tiny numerical difference as a reliable winner. FERG has considerably more data (83,027 sequences versus FERA 10,335) and at least 1,768 observations in its smallest bin/site cell versus 180 for FERA.

By position, FERA/FERG are most concentrated at 55; YQRL is most concentrated at 57 and 66. YQRL is much more diverse at 55. In FERG and FERA, C55, S57 and Y66 remain the modal identities across all six bins. The distributions are relatively concentrated, but the bins do not form distinct amino-acid categories.

Sparse tetrads can appear artificially concentrated. With the looser 20-observation/three-study threshold, FQRL ranks first by entropy, but some bins have only 28 observations. This is not a robust replacement for the primary comparison. No experimental-structure tetrad has enough coverage for a fair comparison over all six bins using these thresholds.

Sensitivity: removing CeVICA leaves FERG/FERA at the top under the primary definition. Excluding study/bin cells with fewer than five or 20 sequences changes the entropy ranking, with YQRL then lowest; FERG still has the highest average dominant-AA share. Rankings therefore depend on which aspect of spread is measured and the source-support requirement. These are not germline-adjusted or causal comparisons.

Files: `supported_tetrad_ranking.csv` (overall metrics and programme-bootstrap intervals), `supported_tetrad_by_position.csv` (per-site spread, modal identities and between-bin information), `all_tetrad_concentration.csv` (all tetrads including sparse ones), `concentration_sensitivity.csv` (source-support sensitivity), and `methods.json` (definitions and limitations). Shared programme resampling was used across all tetrads, bins and sites. Bootstrap intervals condition on the observed programmes and do not include annotation/selection uncertainty.
