# Length × position × chemistry contact atlas

This is a reference distribution of contacts observed in solved VHHs, not a minimum folding requirement. A successful-structure-only dataset has no information about which absent contacts cause folding failure.

Reuse the independently numbered complete, exact-domain-deduplicated experimental cohort. Primary summaries use lengths 9–26 to align with the midpoint analysis. Define a nonlocal CDR3-to-rest edge by minimum observed non-hydrogen atom distance <=4.5 Å and sequence-index separation >=4. Store edges to 5 Å for sensitivity. Count separately: distinct supporting residues outside CDR3, distinct contacted CDR3 residues, and residue-pair edges. They are not interchangeable counts.

Map CDR3 both by exact numbered residue and by ten bins of fractional sequence position. Report per-domain contact probability at each outside position and CDR3-relative bin, conditioning on both positions being observed. Do not sum cell probabilities as independent events. Separate IMGT CDR1, CDR2, framework and FR2 edge. Adjacent peptide-chain contacts are excluded from this atlas.

Residue chemistry: K/R positive, D/E negative; histidine separate because its protonation depends on environment/pH. An opposite-charge residue pair is not automatically a salt bridge. A putative ionic contact additionally requires the charged side-chain atoms (Lys NZ; Arg NE/NH1/NH2; Asp OD1/OD2; Glu OE1/OE2) within 4.0 Å. Report geometry, not electrostatic energy. Classify minimum-distance atom pairs as backbone/backbone, mixed, or side-chain/side-chain. Do not call all N/O contacts hydrogen bonds without donor, acceptor and orientation analysis.

Learn a conditional median and 10th/90th-percentile contact-count curve against CDR3 length using a fixed quadratic spline quantile model. Validate median estimates holding out publication/identical-CDR3 groups. The bands describe observed variation, not confidence bounds, viability thresholds or guaranteed required contact counts. Charges cannot be assigned a causal necessity from these structures.
