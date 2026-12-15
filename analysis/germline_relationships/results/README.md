# Germline, tetrad, vernier and CDR-length crosswalk

Prepared 26 November 2026. This is a descriptive explanation and crosswalk, not a new compatibility model or a full-repertoire census. No designer rules or previous analyses were changed.

Germline names identify inherited gene segments/alleles. Tetrad and vernier signatures describe selected positions in an antibody sequence. An exact unmutated V allele encodes one starting tetrad, one starting vernier signature and its CDR1/CDR2 sequences. Mature antibodies assigned to that ancestry can have mutations at those positions, and different V alleles can share the same subset of residues. CDR3 is formed from V, D and J contributions plus junction processing; its complete sequence and length are not fixed by a V allele alone.

## Reference examples

Five alpaca V-allele translations from the preserved IMGT reference snapshot were freshly numbered with AntPack and checked against the original gapped positions 1–104. All positions agreed in these five examples. These checks do not validate all other reference records or provider assignments.

| Alpaca V reference | Starting tetrad | 55 | CDR1 length | CDR2 length | Vernier 2 / 66 |
|---|---|---|---:|---:|---|
| IGHV3-3*01 | FERF | A | 8 | 8 | V / Y |
| IGHV3S53*01 | YQRL | A | 8 | 7 | V / N |
| IGHV3S61*01 | FERG | C | 8 | 8 | V / Y |
| IGHV3S65*01 | FERG | C | 8 | 8 | L / N |
| IGHV3S66*01 | FERG | C | 8 | 8 | V / Y |

IGHV3S61*01 and IGHV3S66*01 also have identical signatures at all 17 project vernier positions, but different CDR1 sequences. Thus even tetrad + this vernier signature does not uniquely identify a germline allele. The corresponding CDR1 strings are GFTLDYYA and GFTFDDYA. IGHV3S65*01 has the same tetrad/C55 but differs at vernier positions 2 and 66 relative to those two references.

The 17 operational vernier positions are 2, 4, 41, 47, 52, 66, 67, 68, 69, 71, 76, 78, 82, 87, 89, 91 and 94. Tetrad positions are 42, 49, 50 and 52. Position 52 overlaps, so their union has 20 positions. Position 55 and CDR2 position 57 are not in this particular vernier list.

## Observed inferred ancestry across tetrads

![Observed overlap](germline-tetrad-overlap.png)

The existing residue-switch cohort contains 91,705 distinct representative IDs from selected tetrads. Of these, 74,376 have consistent primary provider V/J calls under the previous filtering definition. Requiring the V-reference species to match every available source-organism annotation leaves 31,720 representatives from six programme groups. All are alpaca; the retained set contains 39 V-allele call labels and 34 tetrads.

The chart displays ten selected tetrads and five focal V-allele calls. A colored cell requires at least 30 representatives across at least three programme groups. These thresholds are descriptive display filters, not a statistical significance test. Gray cells can contain fewer observations, or none; gray does not mean incompatibility. Color intensity is logarithmic count, not probability or confidence.

Examples within that selected species-matched cohort:

- IGHV3S65*01 calls occur with FERG (13,060; six studies), FARG (607; five), FGRG (706; six), FERA (1,562; six), FQRG (108; four), and LERG (193; four).
- IGHV3-3*01 calls also occur with FERG (103; five), illustrating that an observed FERG tetrad does not uniquely imply a FERG starting reference.
- IGHV3S53*01 calls occur with FQRL (620; six) and YQRV (313; five), although its starting reference tetrad is YQRL.

The original follow-up deliberately selected certain tetrads. Common unselected tetrads, including FERF and YQRL, are absent from this cohort. Consequently these counts cannot estimate each germline's natural tetrad proportions, all possible subfamilies, or the relative prevalence of the germlines in the complete database.

The exact tetrad + vernier table retains all observed complete signatures. At the same display threshold (at least 30 representatives and three programmes), IGHV3S65*01 has 21 recurrent combined signatures in this selected cohort, and IGHV3S61*01 has 12. These are illustrative lower bounds within the selected cohort, not counts of biological possibilities. Programme recurrence does not establish independent donor or clone replication.

## CDR lengths and support

The exported CDR-length summaries are 5th/50th/95th percentiles within this selected cohort. For example, IGHV3S65*01 calls have CDR3 5th–95th percentiles of 15–25 residues; IGHV3S53*01 calls have 9–20. These illustrate within-call variation only. They are neither physical length limits nor unbiased natural germline distributions. In particular, the selection omits common baseline tetrads and changes the germline-specific length distributions.

CDR1 and CDR2 start as V-encoded sequences with allele-specific lengths. Point mutations change their residues without changing length; insertions/deletions, engineering and annotation errors can yield different observed lengths. CDR3 receives contributions from V/D/J segments and nucleotide trimming/addition, so one V ancestry can yield many CDR3 lengths and sequences. Selection then changes which combinations are observed. Observed sequence compatibility is weaker evidence than experimental expression/folding, which is itself distinct from stability or binding.

An observed germline–subfamily–length combination can be called observed, recurrent, enriched or experimentally supported, depending on its evidence. An absent combination should remain unobserved or insufficiently sampled; establishing incompatibility requires controlled perturbations or equivalent experimental evidence.

## Species and assignment limitations

Organism species and reference species are separate fields. Among consistent calls in this cohort, many llama sequences were assigned against alpaca references and many Bactrian sequences against dromedary references. The species-matched subset is therefore entirely alpaca and cannot establish a residual llama–alpaca difference. A llama sequence's alpaca reference match does not change the animal's species or prove that its inherited allele is identical to the named alpaca allele.

Provider calls were inferred from nucleotide sequences containing the tested residues. They are not verified donor genotypes and are not target-masked predictors. Multiple possible references, unrepresented alleles, mutation, source errors and reference-species coverage can affect calls. The same V call is also not a clone identifier: unrelated B cells can independently use the same V gene with different rearrangements.

## Files

- `alpaca_reference_features.csv`: five focal reference alleles, tetrads, CDR1/2 strings and lengths, complete vernier strings.
- `gene_tetrad_counts.csv`: all observed gene/tetrad cells, species fields, study counts and display thresholds, for both cohorts.
- `gene_tetrad_vernier_counts.csv.gz`: exact combined signatures with source-study support.
- `gene_cdr_length_summary.csv`: descriptive length percentiles, explicitly conditioned on this selected cohort.
- `organism_reference_species_counts.csv`: separates organism from reference labels.
- `summary.json`: provenance, denominators and limitations.
- `germline-tetrad-overlap.png/.svg/.pdf`: exportable descriptive figure.

Reproduce with `analysis/germline_relationships/crosswalk.py` using the existing project environment.

## Primary documentation and literature

- [IMGT gene and allele nomenclature](https://www.imgt.org/IMGTScientificChart/Nomenclature/IMGTnomenclature.php): names are species-qualified; an identical symbol across species need not establish homology; S denotes a provisional unmapped designation; *01 is an allele identifier.
- [IMGT region definitions](https://www.imgt.org/textes/IMGTScientificChart/Nomenclature/IMGT-FRCDRdefinition.html): CDR/framework boundaries and junction numbering.
- [IMGT/V-QUEST documentation](https://www.imgt.org/IMGT_vquest/user_guide) and [NCBI IgBLAST](https://www.ncbi.nlm.nih.gov/igblast/): sequence-to-germline comparison and assignment.
- [Dizicheh et al., 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10439903/): germline-associated CDR3 length/conformation and framework effects in the studied structural/repertoire cohorts; population tendencies do not establish absolute capacity limits.
- [Zhang et al., 2025](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1647230/full): germline/species/CDR3-length associations; llama sequences were compared against alpaca references.

The reference values in our table were computed directly from the preserved reference translations; the observed crosswalk was computed from our existing inferred-call data. Neither is a new experimental validation.
