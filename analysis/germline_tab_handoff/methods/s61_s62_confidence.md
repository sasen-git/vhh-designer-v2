# S61/S62 reference evidence and assignment uncertainty

Checked 27 November 2026. This note qualifies exact-gene interpretations; no designer rules or existing association estimates were changed.

The preserved IMGT references IGHV3S61*01 (AM939757) and IGHV3S62*01 (AM939758) are identical across their available 288 DNA bases except one base: ACG versus CCG at IMGT codon 99, encoding T versus P. There are no additional synonymous differences in these reference fragments. Masking that codon makes the two available reference fragments identical. This statement concerns the partial deposited V regions, not unknown flanking genomic DNA.

The original ENA records identify both as genomic DNA from testis, mark them `/germline`, and link them to Achour et al., Journal of Immunology 181:2001-2009 (2008), PMID18641337. They were originally named VHH3-S3 and VHH3-S4. This supports inherited variation rather than differences inferred solely from somatically mutated antibody transcripts. The records are partial coding-region sequences; they do not themselves establish distinct genomic coordinates for the two references. IMGT's S designation is used for unmapped genes. Separate catalogue names must not be equated with proof, from these records alone, of two separate phased loci rather than alleles or another unresolved genomic relationship.

The original study describes amplification of genomic V segments from two alpacas, repeated cloned reads and retention of overlapping candidate genes. These are supporting historical evidence, not modern phased long-read validation of this exact pair. The archive records have been preserved under `../sources/AM939757.embl` and `../sources/AM939758.embl`.

For a mature VHH, a mutation at the distinguishing nucleotide can change its best reference label from S61 to S62 or the reverse. A best hit is not proof of ancestry. Percent sequence identity and IgBLAST E-values are not calibrated probabilities of correct exact-gene assignment.

Our `consistent_primary_VJ` flag checks agreement of primary labels across linked source observations and excludes compound primary labels. It does not establish that there are no second/third plausible candidates, nor that the donor genotype is known. In the selected 31,720-sequence species-matched residue-switch cohort, 7,036 of 9,042 S61 calls also list S62 among their top three provider candidates; 108 of 132 S62 calls also list S61. These are descriptive candidate-overlap rates, not error rates or equal-likelihood claims. Counts and scope are preserved in `s61_s62_assignment_audit.json`.

No genotype-labelled calibration set has established a numerical exact-germline accuracy for this project. Broad reference neighbourhoods are more defensible than fragile exact labels; cross-species assignments are reference similarities rather than proof of species-matched alleles. Prior target-masked analyses explicitly used ancestry proxies and retained tied best-reference sets. Provider gene-adjusted follow-ups remain sensitivities using target-containing nucleotide calls, not verified genotype controls.

Recommended interpretation: retain S61/S62 as catalogued reference names, represent their ambiguity where appropriate, and describe residual associations as surviving specified ancestry-proxy controls. For confirmatory analysis, use target-masked assignments, compare collapsed closely related reference groups and candidate-aware models, and obtain donor genotype or independent genomic evidence where exact ancestry matters. A tested residue must not determine its own germline adjustment.

Sources:

- https://www.ebi.ac.uk/ena/browser/view/AM939757
- https://www.ebi.ac.uk/ena/browser/view/AM939758
- https://pubmed.ncbi.nlm.nih.gov/18641337/
- https://www.imgt.org/IMGTScientificChart/Nomenclature/IMGTnomenclature.php
