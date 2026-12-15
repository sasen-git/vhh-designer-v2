# Seventeen alpaca VHH germline references

Prepared 26 November 2026. These are inherited V-gene reference alleles, not mature VHH sequences or a census of every possible VHH origin.

Membership was read directly from Wang et al. (2024), supplementary Table S3 in Presentation1.pptx, slide 3: IGHV3-3*01 and IGHV3S53*01 through IGHV3S68*01. All 17 accessions and FR2 amino-acid strings match the table. The complete comparable alignment was translated independently from the preserved IMGT alpaca IGHV DNA snapshot dated 21 November 2026. All 17 translations match the existing reference translations and fresh AntPack IMGT numbering at every displayed residue.

The comparison stops at IMGT104, the conserved FR3 cysteine. Many records are partial at the V segment's 3-prime end. CDR3 and FR4 are therefore not imputed. Eight globally empty IMGT columns are omitted from the visual, leaving 96 occupied columns. Five references have a gap at position 62; this is retained, not filled with a guessed amino acid.

Of the 96 occupied columns, 65 have the same amino acid in all 17 references and 31 vary. Across all 136 unordered pairs, exact amino-acid identity ranges from 79.1667% to 98.9583%, with median 86.4583%. The denominator is the number of columns occupied in either member of the pair. Shared gaps are excluded and one-sided gaps count as differences. This is sequence identity, not a calibrated measure of functional interchangeability.

The closest pairs are IGHV3S61*01 versus IGHV3S62*01 (T99/P99) and IGHV3S61*01 versus IGHV3S63*01 (P15/A15): each differs at one of 96 positions. Reference similarities do not establish that an observed mature sequence can be assigned uniquely after mutation.

Tetrad positions are IMGT42/49/50/52. The project vernier set is 2, 4, 41, 47, 52, 66, 67, 68, 69, 71, 76, 78, 82, 87, 89, 91, 94. This is an explicitly defined operational set; other vernier definitions exist. IMGT52 belongs to both sets. FR/CDR definitions are IMGT: FR1 1-26, CDR1 27-38, FR2 39-55, CDR2 56-65, FR3 66-104.

Files: `alignment.json` contains reference sequences, column counts, all pairwise differences and source hashes; `aligned_references.csv` contains all 104 numbered columns; `aligned_references.fasta` preserves the aligned gaps; `pairwise_identity.csv` includes all 136 comparisons. The interactive display permits a different baseline and positional subset. The two-page PDF contains variable-site and full comparable alignments against IGHV3S65*01.

Primary sources: https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2024.1447212/full and https://www.imgt.org/download/V-QUEST/IMGT_V-QUEST_reference_directory/Vicugna_pacos/IG/IGHV.fasta . Supplement retrieved from the public Europe PMC supplementaryFiles endpoint for PMC11588638.

Validation: DNA translations, published membership/accessions/FR2 strings and all 17 AntPack mappings checked. Interactive JavaScript checked for all nine position views, closest/farthest pair comparisons, dot toggle and saved-state restoration. These are runtime/static checks; browser rendering was not inspected.
