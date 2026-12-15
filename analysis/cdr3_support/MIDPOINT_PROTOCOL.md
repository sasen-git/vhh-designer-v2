# Midpoint follow-up — 2026-11-23

User hypothesis: the centre of a long CDR3 may project beyond scaffold support, permitting partial independence from framework/CDR1/CDR2. Compare this with loops that fold back. Define these measurements before inspecting the midpoint results.

Primary window: residues whose zero-based index is within 2 of (length−1)/2: five residues for odd lengths, four for even lengths. Repeat with half-width 1, half-width 3 and the middle third. Primary midpoint comparison requires CDR3 length >=9; shorter loops remain separately described. All use the existing complete experimental cohort and exact-domain deduplication.

Contacts are minimum observed non-hydrogen distances <=4.5 Å, with 4 and 5 Å sensitivity. A midpoint is classified as substantially framework-contacting if >=50% of its residues contact framework, detached from framework if none do, and mixed otherwise. Repeat using any non-CDR3 residue, distinguishing CDR1/CDR2 support from framework contacts. These are explicit operational contact classes, not the published C-terminal kink-angle classification. Contact-free does not necessarily mean straight, fully solvent-exposed, independent, or autonomously folded.

Measure intraloop contacts only to CDR3 residues at least four sequence positions away. Measure contacts to annotated protein, peptide, DNA or RNA antigen chains, when present in the deposited coordinates and the chain/type mapping is unambiguous. Exclude ions, solvent and crystallization additives. Do not equate a contact with stabilization or a missing partner in a deposited structure with antigen-free experimental conditions. Crystal symmetry mates and missing side chains remain limitations.

Reach: maximum CDR3 C-alpha distance from the midpoint of flanking IMGT104/118 C-alpha atoms. Compactness is length/reach (residues/Å), following the published metric concept with this explicitly stated anchor implementation. Use continuous values and fixed length bins (<=12, 13–16, 17–20, >=21); do not select an apparent universal cutoff post hoc. Compare midpoint contacts, intraloop contacts, and reach at the same length and within long-loop groups.

Exploratory prediction target is now midpoint contact class, not CDR3 length. CDR3 midpoint sequence properties are legitimate inputs for this different target. Hold out connected groups sharing a primary publication or identical CDR3 sequence. Compare length, outside-CDR3 features, and midpoint composition with fixed regularized logistic models. No tuning on held-out outcomes; mixed-contact cases are excluded from this binary task. Describe this as a modest, selected structural cohort, not validation of a universal sequence requirement or a test of folding success.

Repertoire length-prediction errors by true length are descriptive: range restriction and regression toward the mean make these unsuitable alone for proving loss of scaffold dependence.
