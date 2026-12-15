# Add a Germline & ancestry tab to the existing VHH artifact

Prepared 27 November 2026. This is an implementation brief for Claude, supported by verified local data. Build the visuals described here; this handoff does not supply a new implementation or ask you to regenerate the scientific analyses.

## 1. The requested result

Add one top-level tab named **Germline & ancestry** to my existing VHH artifact. Make it a sequence-first, interactive explanation that a scientifically interested viewer can understand without prior immunogenetics training. Keep a representative sequence visible at the top and use it as the stable anchor for every explanation. I should be able to point to an amino acid and understand its structural region, genetic origin where assignable, membership in the tetrad or vernier set, and the strength of its ancestry evidence.

The central lesson is that several descriptions coexist on the same molecule:

- **Species** describes the source animal.
- **V/D/J germline references** describe inherited DNA segments against which ancestry is inferred.
- **FR/CDR regions** describe regions of the antibody variable domain.
- **Tetrad** describes the identities at four selected positions.
- **Vernier signature** describes identities at an explicitly defined set of selected framework positions.
- **Clone/lineage** describes descent from a particular rearrangement; sharing a V call is insufficient to establish clonality.
- **Study/database** describes provenance and sampling, not a biological family.

Do not draw these as one universal tree in which species divides into germlines, germlines divide into tetrads, and tetrads divide into verniers. Some relationships are nested by definition, but many sequence classifications overlap. A framework clustering label adds yet another analysis-dependent grouping.

The interface should make these distinctions visible before presenting statistical findings. Aim for an explanatory sequence of twelve short scenes, with an optional deeper evidence drawer, rather than twelve new top-level tabs or a long wall of prose.

## 2. Inputs, precedence and integration

Read `germline_tab_data.json` and this entire brief before implementing. The JSON is the main portable data source. Additional source files and audit notes are included for checking claims. Read the existing artifact and its local instructions when available; preserve its navigation, state, accessibility and verified data.

Known earlier artifact: `/Users/sasenefrem/Documents/Research/VHH_Designer/walkthrough/vhh-walkthrough.html`, with `AGENTS.md` and `verify.js` beside it. That version is a single-file, zero-dependency walkthrough using `TABS`, each containing `steps`. If that is the actual target, add a tab using its current step model. Keep `stage()` as pure markup; DOM-dependent work belongs in `after()`. Use the existing managed animation helpers so leaving a scene stops its animations. Preserve its fixed desktop controls, persistent domain-strip geometry, theme scopes and mobile document flow. Run its verifier and extend it to cover the new scenes.

If the target is the newer Structure and Evidence Explorer, use its existing shell and shared molecular/sequence selection state. Do not replace the whole artifact with an unrelated mini-app. The two known artifacts have different established CDR2 colors: the walkthrough uses amber, while the structure-explorer brief uses royal blue. Keep the actual target artifact's existing region palette consistent everywhere. Do not mix palettes between tabs.

An older walkthrough contains historical cohort counts and a twelve-position `VERNIER` constant. Those are not authority for the scope of the new seventeen-reference comparison. Do not silently rewrite older analysis counts or pretend that old and new analyses share a denominator.

The scientific qualifications in this brief supersede older simplified wording such as “a unique germline” or “the 17 distinct genes” when that wording would imply proven donor ancestry or independently mapped loci. Use **17 catalogued alpaca VHH reference sequences** where precision matters. The package does not contain evidence resolving every reference's chromosomal relationship.

Hosted Claude artifacts cannot read my local filesystem. Embed/import the supplied JSON in the runtime; local paths are integration guidance, not working browser URLs. Do not require live network calls to render essential content. Do not send sequences to external services as part of this tab.

## 3. Scientific vocabulary that the UI must distinguish

| Term | Explanation to communicate | Important boundary |
|---|---|---|
| Germline | Inherited DNA present before an individual antibody's rearrangement and somatic mutation | Not synonymous with framework, consensus sequence or an unmutated complete antibody |
| V gene/reference | An inherited variable-segment template encoding FR1–CDR1–FR2–CDR2–FR3 and potentially the beginning of CDR3 | Many stored V references end at C104 and omit the remaining V tail |
| D segment | An inherited diversity segment contributing within CDR3 | Not a fourth CDR; its retained length and reading frame can vary, and its assignment can be difficult |
| J segment | An inherited joining segment contributing to the end of CDR3 and FR4 | J is not confined to FR4 |
| Junctional diversity | Trimming and nucleotide additions associated with joining segments | Unassigned bases are not automatically proven nontemplated additions |
| Allele | An inherited sequence variant of a gene | Different from a somatic mutation acquired in a B-cell lineage |
| Reference gene call | A computational assignment to a stored reference | A best match is not verified ancestry or a donor genotype |
| Somatic mutation | A change acquired in the antibody lineage after rearrangement | A reference difference alone does not prove that this particular mutation happened |
| Tetrad/hallmark | Amino acids at IMGT42, 49, 50 and 52, written in that order | Four observations from one sequence, not four genes or a unique lineage identifier |
| Vernier signature | Amino acids concatenated in the order of a declared framework-position list | A selected feature set; several definitions exist |
| Framework group | A cluster or exact signature defined by an analysis | Not automatically a germline gene, clone, species or experimentally interchangeable scaffold |
| Reference species | Species from which the comparison template was obtained | Can differ from the species of the observed animal |

V, D and J are all germline gene segments. In much of our earlier analysis, “germline” was shorthand for the **inferred V-reference call**. Make that shorthand explicit.

Do not imply that CDR1 and CDR2 are wholly created during V(D)J recombination. Their starting sequences are already encoded in V, and can subsequently change through somatic mutation, occasional indels or engineering. CDR3 is assembled across the V/D/J junction and is not specified by V alone. The mature protein does not retain visible physical seams between these genetic contributions.

Use these IMGT ranges: FR1 1–26; CDR1 27–38; FR2 39–55; CDR2 56–65; FR3 66–104; CDR3 105–117 with insertion labels where needed; FR4 starts at 118. The supplied example ends at 128; that is not a universal maximum for every sequence. C104 and W/F118 are the flanking anchors, excluded from the CDR3 loop definition used here. The IMGT/AIRR junction includes those anchors and is two amino acids longer than CDR3.

Never use a sequence-array index as an IMGT label. Preserve insertion labels exactly as supplied, and explain their convention if another renderer uses decimal insertions instead of letter suffixes.

## 4. Persistent baseline: the exact sequence to use

Start with the real 123-amino-acid alpaca sequence in `worked_example`. Its provider calls are V `IGHV3S65*01`, D `IGHD3*01`, J `IGHJ6*01`; study `PRJNA642677`; original read `SRR12104911.4583079`. These are provider assignments, not verified donor genotypes. The D call is particularly tentative.

Full observed sequence:

```text
QVQLVESGGGLVQPGGSLRLSCAASGFTLDYYAIGWFRQAPGKEREGVSCISSSGGSTNYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAAAPSCGLDLWADFGSWGQGTQVTVSS
```

| Region | Observed amino acids | Length |
|---|---|---:|
| FR1 | QVQLVESGGGLVQPGGSLRLSCAAS | 25 |
| CDR1 | GFTLDYYA | 8 |
| FR2 | IGWFRQAPGKEREGVSC | 17 |
| CDR2 | ISSSGGST | 8 |
| FR3 | NYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYC | 38 |
| CDR3 | AAAPSCGLDLWADFGS | 16 |
| FR4 | WGQGTQVTVSS | 11 |

The assigned S65 reference translation through C104 is:

```text
QLQLVESGGGLVQPGGSLRLSCAASGFTLDYYAIGWFRQAPGKEREGVSCISSSGGSTNYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYC
```

The observed sequence matches that reference at **95 of 96 amino-acid positions through C104**. The sole amino-acid difference is reference L2 versus observed V2. Label it **difference from the assigned reference**, not a demonstrated somatic-mutation event. The DNA contains information not preserved by amino-acid identity; do not substitute 95/96 for a nucleotide identity or a confidence probability.

Always distinguish **Observed VHH** from **Inherited reference translation** when toggling between them. Do not animate the reference transforming into this observation as if the actual historical lineage were known. An explanatory transformation must say “illustration of the sequence differences.”

## 5. Visual grammar and motion

Keep the representative sequence in a stable top position, with stable FR/CDR boundaries. When attention shifts, move a bracket or spotlight to the relevant residues; avoid repeatedly moving the entire sequence, changing the scale or swapping specimens without a visible label.

Use separate visual channels:

1. **Structural regions:** the artifact's existing framework/CDR1/CDR2/CDR3 colors, used on both the sequence and any molecular view.
2. **Genetic origin:** a separate track below the sequence, explicitly labeled V, D, J or unassigned. A selected origin-color mode can recolor the sequence, but region labels must remain visible.
3. **Feature membership:** tetrad uses a T marker/border; vernier uses a V marker/underline. At IMGT52, show both rather than assigning one category priority.
4. **Differences:** a clearly distinct fill or outline whose meaning is always “different from the selected baseline,” not “mutation” or “bad residue.”
5. **Evidence:** written status tags with icons/patterns. Confidence and uncertainty must not be inferred only from hue.

Never give all seventeen references separate rainbow colors. Their row labels identify them; color should expose meaningful features and differences. Do not reuse a CDR color as a confidence rating in the same scene.

Animate meaningful operations on user action: extracting the four tetrad letters, collecting selected vernier residues, zooming into a codon, masking a tested site, expanding an ambiguous reference set, or changing the selected natural CDR3 example. Use short transitions, approximately 300–700 ms, and respect reduced motion. Avoid continuous motion unless the user explicitly turns on molecular rotation. An animation must never imply that a statistical association is a physical force or that a hypothetical mutation has been observed.

## 6. Scene-by-scene storyboard

### Scene 1 — One sequence, several descriptions

**Question:** What exactly is a germline, a tetrad or a vernier sequence?

Show the full observed sequence with FR/CDR headings. Under it, align three tracks: genetic origin, selected feature positions, and provenance. Keep the top left label “Observed alpaca VHH”; show the inferred V/D/J calls nearby with an **Inferred** tag.

Provide three focus buttons: **Regions**, **Tetrad**, **Vernier**. Regions illuminates complete FR/CDR spans. Tetrad illuminates 42/49/50/52 and draws their F/E/R/G letters into a four-cell strip below. Vernier illuminates the seventeen declared sites and draws their letters into a separate ordered strip. Neither operation changes the original sequence.

Clicking a residue opens one compact detail panel with actual letter, IMGT label, region, feature memberships, genetic-origin status and evidence. At 52, the panel must read FR2, tetrad and vernier, V-derived region. At 55 it must read FR2 and not a member of this seventeen-site vernier set; at 57 it must read CDR2; at 66 it must read FR3 and vernier.

**Takeaway:** These are different descriptions of the same sequence, not mutually exclusive molecule types.

### Scene 2 — How V, D and J become one domain

**Question:** Does V stop at FR3, D make CDR3, and J make FR4?

Build a two-level diagram: inherited DNA segments above, protein regions below. Show one selected V, one D and one J coming together, with small trimming/addition symbols at the junctions. Align a long V-origin bracket over FR1/CDR1/FR2/CDR2/FR3 and a possible CDR3 beginning; a short D contribution inside CDR3; and J over the CDR3 end and FR4. Do not make the V/D/J boundaries coincide artificially with every FR/CDR boundary.

Use a **Conceptual assembly** label on the schematic. N/P junction contributions can be shown schematically, but their widths must not pretend to be measured for the worked example. Explain P as palindromic sequence associated with end processing and N as nontemplated nucleotide addition only in an optional detail view.

Then provide **Inspect this actual junction**, which replaces conceptual widths with the provider nucleotide alignment in `worked_example.cdr3_codons`. Display each amino acid above its three DNA letters:

- `AAAPSCGLD`: first nine CDR3 residues, unassigned between the available V and D alignments.
- `LW`: two complete codons aligned to the tentative D reference.
- `A` at IMGT113: codon GCT, with G aligned to D and CT aligned to J.
- `DFGS`: four complete J-aligned codons at the CDR3 end.
- FR4 `WGQGTQVTVSS`: the expected J-derived framework region.

The D alignment is only **7 DNA bases, CTATGGG**. Display that limit beside the D label. The unassigned 27 bases are not proven to be all new additions: the stored V reference ends at C104, so an unrepresented V tail may contribute. The boundary coloring is an inferred alignment, not experimentally traced ancestry. The supplied provider J nucleotide alignment also stops within the final FR4 codon; do not claim every displayed FR4 nucleotide has an independently complete match.

**Takeaway:** D contributes within CDR3, J also contributes within CDR3, and genetic boundaries can cross a codon.

### Scene 3 — Read a germline name and understand the counts

**Question:** What does `IGHV3S65*01` actually name?

Use an expandable name strip: IGH = heavy-chain locus; V = variable segment; 3 = V subgroup; S65 = catalogued unmapped/temporary gene designation; *01 = reference allele identifier. Keep “alpaca / Vicugna pacos” outside the name as a separate species field. Make clear that S65 does not mean sixty-five mutations, sixty-five amino acids, sixty-five known families or a known chromosomal coordinate. *01 is a catalog identifier, not proof of the ancestral or most common population allele.

Show a small count diagram with explicit scopes: the alpaca matching-reference snapshot contains 84 V entries, comprising 73 functional, 1 ORF and 10 pseudogene entries; 8 D and 7 J references are available. A broader count of 88 V genes includes four additional frameshift pseudogenes outside that matching set. Do not call all 84 functional. Do not imply all eight D or all seven J records have identical functionality status.

Within that V collection, highlight the literature's **17 classical VHH-associated references**. Label this as a useful published subset, not a complete limit on all VHH origins or a list of seventeen proven, separately phased genomic loci. Include a short note that other V references can give rise to VHH-like or non-classical heavy-chain-only antibody sequences.

Place historical **128 tetrad patterns** on a separate tile labeled “patterns observed in a particular project dataset.” Do not subtract 17 from 128 or interpret either as a fraction of all possible VHH sequence space. If the existing artifact uses another historical count, preserve its dated dataset scope.

### Scene 4 — Tetrad versus vernier: subsets, not separate origins

**Question:** How are these signatures derived?

Return to the representative sequence. Animate copying the letters at 42, 49, 50 and 52 into the string **FERG**, preserving their order. Show that all four lie in FR2 and therefore in the V-encoded portion.

Next copy the seventeen vernier letters, in this exact position order:

```text
2, 4, 41, 47, 52, 66, 67, 68, 69, 71, 76, 78, 82, 87, 89, 91, 94
```

These sites are distributed across FR1, FR2 and FR3, all within V. The signature is an analytical projection of the sequence, not a different genomic segment or something manufactured from J. The biological motivation is that selected framework residues can influence loop packing/conformation; the list is an operational definition, not a declaration that every member directly contacts every CDR3 or universally determines folding.

Explicitly visualize the overlap at **52**. Four tetrad positions plus seventeen vernier positions produce **20 distinct positions**, not 21.

**Important compatibility detail:** the older walkthrough uses a twelve-position FR3 set:

```text
66, 67, 68, 69, 71, 76, 78, 82, 87, 89, 91, 94
```

Our seventeen-position set adds **2, 4, 41, 47 and 52**. Offer a small “Earlier walkthrough set / Current analysis set” comparison with the added positions visibly appearing. Label both explicitly. Do not silently switch the underlying set while retaining the same legend or cite the full seventeen-site list as if all its positions came directly from one historical paper. Position definitions must travel with every derived signature.

### Scene 5 — Align all seventeen references

**Question:** How similar are the catalogued templates?

Build an interactive amino-acid alignment from `reference_alignment.references`, not from manually entered strings. Include all seventeen rows: IGHV3-3*01 and IGHV3S53*01 through IGHV3S68*01. Default baseline is S65 at the top. Let me select another baseline, show all letters or dots for matches, and switch between all occupied sites, variable sites, tetrad, vernier, FR1, CDR1, FR2, CDR2 and FR3.

Every column retains its IMGT label. Above the columns draw a region band and separate T/V feature tracks; 52 has both. Keep row labels readable and allow an aligned horizontal pan on small screens rather than shrinking amino acids into illegibility. A 31-variable-site view is a good starting view, but state explicitly that conserved sites are hidden, including any conserved tetrad/vernier positions. The full tetrad string should remain visible beside every row.

Verified summary: 96 occupied columns through IMGT104; 65 invariant across all seventeen; 31 variable. All 136 distinct reference pairs have amino-acid identities from 79.1667% to 98.9583%, median 86.4583%. Identity is exact matches divided by positions occupied in either member; shared gaps are excluded and one-sided gaps count as differences. Five references have a gap at IMGT62. Do not fill those gaps or count all 104 numbering slots as amino acids.

Selecting two rows shows a list of exact differing positions, before/after letters and regions. Include quick examples: S61 versus S62 differs only at T99/P99; S61 versus S63 differs only at P15/A15. Add an optional pairwise distance matrix if helpful, but do not present a clustering dendrogram as a reconstructed evolutionary tree or calibrated ancestry probability.

The seventeen references produce six distinct tetrads: FERF 4, YQRL 2, YERL 3, FERG 6, VERL 1, FERW 1. These are counts of reference entries, not natural repertoire proportions. An equal-weight bar chart is suitable; a population-frequency pie is not.

### Scene 6 — Same tetrad, different references; same call, different tetrads

**Question:** Why doesn't FERG identify one germline?

Use a linked comparison of S61, S65 and S66. Begin with their identical FERG tetrads and C55. Expand outward to show that other residues differ. Then switch to the vernier track: S61 and S66 have the same seventeen-site vernier signature but different CDR1 strings. Show their real values:

| Reference | CDR1 | CDR2 | Current seventeen-site vernier signature |
|---|---|---|---|
| S61 | GFTLDYYA | ISSSDGST | VLWGGYYADVFINVLML |
| S65 | GFTLDYYA | ISSSGGST | LLWGGNYADVFINVLML |
| S66 | GFTFDDYA | ISSSDGST | VLWGGYYADVFINVLML |

Use the second direction as a separate view: real observed sequences with provider V call S65 have FERG, FARG, FGRG and FERA tetrads. Load the exact records from `examples.variants`; highlight their observed letters. Use dashed or explicitly labeled **inferred assignment** connections between their sequence boxes and the reference. Do not draw them as experimentally established descendants of a known S65-bearing ancestor.

If displaying counts, retain the selected-cohort denominators: FERG 13,060 across 6 programme groups; FARG 607 across 5; FGRG 706 across 6; FERA 1,562 across 6. These are selected follow-up representatives, not an unbiased prevalence survey. Multiple programme groups are not automatically independent animals or clone families. Individual example study names need not equal all the studies contributing to an aggregate count.

**Takeaway:** An exact unmutated reference has a definite sequence, but a small feature signature does not uniquely identify it, and an inferred mature-sequence call does not fix every observed residue.

### Scene 7 — What a V reference does and does not tell us about CDR length

**Question:** Does one germline support only one CDR3 length?

Use the seven real records in `examples.loops`. All share the same complete amino-acid sequence outside CDR3, the same provider V call S65, the FERG tetrad, the same vernier signature, CDR1 GFTLDYYA and CDR2 ISSSGGST, and study PRJNA642677. Show their CDR3s:

| Length | Actual CDR3 |
|---:|---|
| 11 | NIRGPGLSFGS |
| 12 | NVYYYDVGRVDS |
| 15 | NADEYSDYDPLGGIS |
| 16 | AAAPSCGLDLWADFGS |
| 18 | AADDNPYGSSCYRWAFRS |
| 19 | AADYCVLGFQSDIEYGYDY |
| 21 | AADPRWCEAPNVPGSALKYDD |

Keep FR/CDR1/CDR2 fixed on screen while the user selects a different **observed record**. Replace the actual CDR3 letters; do not simulate an insertion into one molecule and imply it was measured. If depicting loops as arcs, label them schematic and do not infer folded-back/extended conformations from length alone.

Show two statements together: “Several CDR3 lengths are observed on this amino-acid background” and “This does not establish folding, stability or the maximum supported length.” These examples are not confirmed relatives, a matched grafting experiment, or a complete range of biological possibilities. V encodes starting CDR1/CDR2 architecture; D/J choices, junction processing, mutation and selection contribute to the observed CDR3 distribution. No universal cutoff at length X has been established here.

### Scene 8 — The one-base problem: S61 versus S62

**Question:** How can we distinguish a different inherited reference from a mutation of a similar one?

This is the central uncertainty demonstration. Show the S61 and S62 reference alignments, matched everywhere except IMGT99. Zoom that residue into its three DNA bases:

```text
S61 reference: ACG -> threonine, T99
S62 reference: CCG -> proline,   P99
              ^
         one DNA-base difference
```

The available sequences are each 288 DNA bases long. They differ at exactly one base, with no additional synonymous differences in these fragments. Do not extrapolate that statement to unsequenced flanking DNA or a complete chromosome.

Provide a three-state control: **Original references / Illustrate A-to-C change / Mask codon 99**. In the second state, label the change hypothetical: changing that base in the S61 reference fragment makes the displayed fragment match S62. In the third, exclude the three bases of codon 99 from both comparisons; the remaining 285 bases match exactly. If a mismatch chart is shown, its y-axis is DNA mismatches, not probability. A tie is not “50% S61 / 50% S62” without an explicit, justified probabilistic model.

Beside this demonstration, display two evidence questions separately:

1. **Are these catalogued variants supported as inherited DNA?** The deposited records AM939757 and AM939758 say genomic DNA, tissue testis, and `/germline`; they reference Achour et al. 2008. This is stronger evidence than discovering two different mature antibody transcripts. The paper's historical method used genomic amplification in two alpacas, repeated cloned reads and overlapping candidate sequences.
2. **Have we shown two distinct genomic locations for this exact pair?** No. The records we checked are short partial V segments. Their S names are unmapped designations. The materials checked here do not resolve two separate mapped loci versus allelic or other genomic relationships. Do not claim that the genes have been disproven either.

Use an evidence ladder with separate rows for “catalogued reference,” “genomic-source support,” “precise chromosomal mapping,” “donor genotype” and “ancestry of this mature sequence.” The first two have supporting evidence; the latter three are not established by these records alone. Do not collapse the ladder into a single green “validated” badge.

Below, illustrate two **possible histories**, not observed histories: an S62-like inherited segment with no change at this site, and an S61-like inherited segment with an A-to-C mutation. Both can produce the same displayed base at the discriminating site. Label the resulting limitation “One mature sequence may not identify its origin uniquely.”

**Takeaway:** Catalogued sequence differences are real comparisons; a best-matching reference is not a guaranteed ancestral label.

### Scene 9 — What our germline assignments actually mean

**Question:** How confident are the labels attached to our VHHs?

Draw the actual logic as a short workflow: observed nucleotide sequence -> comparison against an available reference collection -> primary and alternative calls -> quality/provenance filters -> retained assignment or ambiguous group. Label “provider gene call” separately from the target-masked amino-acid ancestry proxies used in other analyses. Do not imply our proxy analysis reconstructed donor genotypes.

Explain why nucleotide comparison is preferable when available: it retains synonymous differences and additional evidence lost at the protein level. Then refer back to S61/S62: in this particular available fragment, there are no extra synonymous differences to rescue the distinction. Relevant limitations include mutation burden, missing reference alleles, incomplete sequence coverage, primer/engineering effects, incorrect source annotation, close alternatives and cross-species reference matching.

Use a two-row horizontal bar chart from `assignment_audit`:

| Primary call | Sequences in the selected cohort | Other reference also in provider top three |
|---|---:|---:|
| S61 | 9,042 | S62 in 7,036, or 77.8% |
| S62 | 132 | S61 in 108, or 81.8% |

Always display the denominators. The cohort consists of 31,720 selected residue-switch representatives with consistent primary V/J calls and matching V-reference species. It is not the entire database, and the two rows are only subsets of it. The complement of each bar means **other reference not listed among retained top three**, not a confirmed correct call. Absence of an alternative in the retained list is not proof that it is impossible.

Place “Candidate overlap, not an error rate” directly on the chart. Do not call these percentages posterior probabilities, uncertain fractions, false assignment rates or equal-likelihood rates. The provider retained high-ranking alternatives; their relative likelihoods are not quantified by these bars.

The label `consistent_primary_VJ` means linked source observations agree on primary labels and compound primary labels are excluded. It does not mean there is only one plausible reference. Our project does not have a donor-genotype-labelled calibration set establishing overall exact-gene assignment accuracy. A sequence identity of 99% does not mean 99% confidence in a gene call; an IgBLAST E-value is not that probability either.

Visualize an unresolved assignment as a bracketed set, such as `{S61, S62}`, with no invented numeric weights. Preserve exact primary and alternative names in the details drawer. Broad reference groups can be a more defensible analysis level than a fragile exact name, but do not label broad-group assignments universally “high confidence” without a calibration.

### Scene 10 — Species is a separate axis

**Question:** Can a llama VHH have an alpaca germline label?

Show two real example records from `examples.species_examples` as parallel lanes. One has source species alpaca and one llama; both have provider V call IGHV3S65*01 against an alpaca reference. Each lane must have separate fields for **animal species**, **reference species**, **reference name**, **observed tetrad**, and **study**. Keep these fields separate in every tooltip and export.

Animate a connector from a llama sequence to its nearest available alpaca template. Do not morph the llama species label into alpaca or imply interspecies ancestry. The annotation means the algorithm used that comparison reference. An identical gene symbol across species is not sufficient evidence that it is the same homologous gene or allele.

Show reference coverage as a small inventory, with explicit source/date labels rather than a fabricated genome-completeness percentage. OAS-nano's 2026 methods report 84 alpaca V references and 74 dromedary V references in their matching collections, very few llama V references and no Bactrian V references in that source collection. Their camelid D/J reference sets are alpaca-derived. These are descriptions of the available matching collections used by that publication, not proof that the other animals lack these genes, and not a census of every database in existence.

Use “species-matched reference” as a provenance label. Do not turn it into “genotype verified.” For llama/Bactrian comparisons, emphasize reference similarity and unresolved ancestry. Differences between source species can reflect repertoire biology, reference availability, study design, donor sampling and library construction; do not attribute all differences to species genetics.

### Scene 11 — Why this changes interpretation of our patterns

**Question:** Is an association inherited, independently selected, or partly created by our annotation?

Build a conceptual dependency diagram with clearly labeled arrows: inherited V background influences several sequence features; species/donor and study/library sampling influence what is observed; a tested residue and other observed residues may influence a computational V call. Use a separate style for inferred relationships versus the documented computational dependence. This is an explanatory diagram, not a causal model fitted to the data.

Use the actual S61/S62 difference as a leakage demonstration. First, include codon 99 in reference assignment and show how its letter favors one label. Then ask whether comparing residue 99 after “controlling for that label” could be circular. Toggle **Exclude the tested site**: the pair becomes indistinguishable on its available reference fragment. This illustrates why a residue must not define the ancestry adjustment used to test that same residue.

Show our two analysis routes accurately:

- **Target-masked ancestry proxy:** excludes tested positions and other prespecified contextual positions; retains tied best-reference sets; sacrifices resolution to reduce circularity. Some prior screens also excluded CDR1/CDR2 and hallmark positions for the relevant tests. Details differ by analysis and must be read from the supplied methods.
- **Provider gene-adjusted sensitivity:** uses calls inferred from nucleotide sequences containing the tested residues; useful additional comparison, but neither leakage-free ancestry assignment nor measured donor genotype.

Show an analysis checklist as a workflow, with future work visibly marked: group close references when appropriate; propagate alternative assignments; repeat tests under target masking; retain study/donor/clone controls where metadata permit; assess cross-species and reference-coverage effects; validate function independently. Do not silently claim these additional checks have all been completed for every association.

A finding that survives these specified analyses is described as **survives ancestry-proxy controls**. It is not automatically independent of all germline effects, mechanistically causal, novel in the literature, or useful for improving folding. Conversely, a weak fine-grained germline assignment does not erase a direct experimental atom-to-atom contact or an observed sequence co-occurrence. Different claims need different evidence.

### Scene 12 — What is established, and what remains open

**Question:** What can I use as a premise for a hypothesis?

Create an evidence ledger with three visible columns: **What we observed**, **What it supports**, **What it does not establish**. Rows should be selectable and return the sequence spotlight to the relevant positions. Use the ledger below as the content source. Add an optional “Draft a hypothesis” action that records the selected references, positions, feature-set definition, species fields, evidence status and the unanswered question; it must not mark the hypothesis as validated.

| Observation or source | Supported statement | Still open / not established |
|---|---|---|
| V/D/J biology and region annotations | V contributes frameworks 1–3 and CDR1/2, D contributes within CDR3, J contributes CDR3's end and FR4 | Exact retained boundaries for every individual sequence |
| Verified seventeen-reference alignment | Exact displayed residues, similarities and differences within the compared partial V regions | Every physical locus, every donor allele, or the full natural VHH repertoire |
| S61/S62 one-base difference | Their available fragments differ only at the base encoding T99/P99 | An observed T/P state uniquely determines ancestry |
| Genomic/testis annotations for S61/S62 | Support for inherited reference variation | Independent phased genomic locations and genotype of our sampled animals |
| Shared FERG/C55 across multiple references | Tetrad and C55 do not uniquely identify a reference | All FERG sequences share one ancestry or have equivalent behavior |
| Same S61/S66 vernier signature | This selected vernier set does not distinguish those two references | Equality at all other positions or interchangeable folding/loop support |
| Seven observed CDR3 lengths on identical outside-CDR3 amino acids | Multiple loop sequences/lengths occur on this background | Experimental stability, a maximum supported length, or direct lineage relationships |
| Provider top-three candidate overlap | Close alternatives are often retained in the selected cohort | Calibrated assignment error or probability |
| Llama sequence assigned to alpaca reference | Cross-species reference matching occurs | The sample was alpaca or its inherited allele is identical to the alpaca reference |
| Short seven-base D alignment in the example | The provider proposed a D alignment and call | Secure D ancestry or uniquely reconstructed junction history |
| Associations surviving ancestry-proxy controls | Conditional signals remain under those specific analyses | Elimination of all confounding, causality or biological novelty |

The open questions should include: which near-identical references are distinct loci versus allelic relationships; which references/alleles each donor actually carries; how many mature calls change under uncertainty-aware analysis; which residual associations remain stable under grouping and masking; whether any pattern improves measured expression, stability or loop conformation; and how much species/reference incompleteness affects the findings.

Make clear what evidence would address each question: phased genomic sequence and flanking context for locus relationships; donor genotyping or validated repertoire-based genotype inference for donor alleles; sensitivity/calibration studies for assignment reliability; held-out studies/donors/clones for replication; and controlled perturbation/functional experiments for biological benefit.

## 7. Optional structural companion

If the current artifact already contains the verified molecular explorer, link selected sequence positions to its molecular selection system. A suitable existing FERG example is experimental **5IVN chain A**, with its established sequence/atom map, C55 and observed disulfide evidence. Use the existing source files rather than constructing a new fold from an amino-acid string.

Label it **example mature FERG VHH**, not “the S65 germline structure.” Shared tetrad or C55 does not assign its exact germline. Do not transplant the 123-residue worked-example labels onto 5IVN's different sequence, and do not imply that a structure is available for all seventeen inherited references. Switching between a reference alignment and an experimental structure must visibly switch the specimen label and selection map.

Show framework ribbons neutrally, CDRs in their existing colors, tetrad sidechains with feature markers and vernier positions with a separate selection outline. A direct structural contact is a property of the selected structure, not evidence that every reference or all CDR3 lengths share that contact. If no real structural asset is available in the target artifact, use a clearly labeled schematic sequence-to-region diagram; do not generate a fake molecular ribbon and call it experimental.

## 8. Data contract

`germline_tab_data.json` is self-contained for the required scenes. Its top-level fields are:

| Field | Contents / intended use |
|---|---|
| `metadata` | Date, scope and package version |
| `definitions` | IMGT ranges, tetrad, current 17-site and older 12-site vernier lists |
| `worked_example` | Actual sequence, region sequences/residue maps, inferred V/D/J calls and per-base CDR3 origin annotations |
| `worked_example_provider` | Preserved provider nucleotide annotations, with actual coordinates and alignments |
| `reference_alignment` | All 17 gapped translations, accessions, features, column counts, 136 pair comparisons, source hashes and validation record |
| `reference_counts` | Carefully scoped catalog counts, functionality categories and source statements |
| `s61_s62` | Available genomic fragments, exact nucleotide difference and original record annotations |
| `assignment_audit` | Cohort definition and primary/alternative candidate-overlap counts |
| `examples` | Real sequences illustrating tetrad, vernier, species and CDR-length relationships |
| `sources` | Human-readable source registry with URLs, dates/scopes and uses |

Residue labels must be string keys, not integers inferred from arrays. In the gapped `aligned` reference strings, character index p-1 corresponds to integer IMGT position p, for this deliberately limited 1–104 alignment. In observed sequences, use `numbered` or `regions[].residues` in their supplied order; insertion labels make arithmetic indexing invalid. For example, the worked CDR3 includes 111A, 112B and 112A; these are labels, not ordinary sortable numbers.

`worked_example.cdr3_codons[].origins` contains one code per nucleotide: V, D, J or U. **U means unassigned**, not “definitely random” or “definitely N-added.” A mixed list such as `[D,J,J]` must remain mixed in the DNA display. Do not force the entire amino acid into a single gene-origin bucket.

Do not infer a continuous 0–100 confidence scale from an evidence status string. Use separate fields/labels for reference identity, source provenance, assignment ambiguity and empirical validation. If a future genuine calibrated probability is added, display its model, calibration population and scope separately.

No large database scan is needed to implement the tab. All required illustrations use the supplied small, bounded data. Do not refresh scientific numbers silently; a new reference snapshot or analysis requires a new date and provenance record.

## 9. Wording and claim safeguards

Use “catalogued V reference” for the seventeen-row comparison, “inferred V call” for an observed sequence label, “reference-compatible” for an inherited pattern match, and “potentially new association” only where the actual analysis and literature review support that wording.

Do not write any of these:

- “These seventeen references are proven to be seventeen independently mapped loci.”
- “FERG means S65,” “C55 proves S65,” or “same vernier means same germline.”
- “J starts at FR4,” “D is all of CDR3,” or “CDR3 is entirely random.”
- “Every unmatched junction base is an N insertion.”
- “77.8% of S61 calls are wrong,” “81.8% uncertainty,” or “a tie means 50/50.”
- “99% sequence identity means 99% ancestry confidence.”
- “A matching reference species verifies the donor genotype.”
- “Identical frameworks prove all these CDR3s fold equally well.”
- “A reference pattern absent from our limited catalog is necessarily novel.”
- “A germline-adjusted association is automatically causal.”

The one-base S61/S62 finding is our verified comparison and an important explanatory example; do not market it as a newly discovered biological germline or a new mutation mechanism. Likewise, the alignment statistics are calculations on published references. The new contribution of the tab is clarity and careful synthesis, not experimental discovery.

Keep numerical denominators adjacent to claims. Put short interpretation limits beside the relevant visual, not exclusively in a final disclaimer. Put detailed provenance and methods in drawers so the main lesson stays legible.

## 10. Acceptance checks

Before declaring the tab complete, verify:

1. All seventeen names, accessions and reference strings match the supplied data; no synthetic consensus replaces an individual reference.
2. The full worked sequence has 123 amino acids; concatenating its seven regions reproduces it exactly.
3. The V-reference comparison is 95/96 amino-acid matches through C104, with L2/V2 highlighted and not called a proven mutation.
4. Tetrad extraction gives FERG at 42/49/50/52; all four are FR2/V-region positions.
5. The current vernier extraction uses exactly seventeen ordered sites; the earlier set has twelve; their five additions are 2/4/41/47/52.
6. Position 52 is visibly both tetrad and vernier; their union has twenty positions. Positions 55/57/66 have the correct regions.
7. The reference alignment has 96 occupied columns, 65 invariant and 31 variable; one-sided gaps remain visible. Similarity denominators are calculated rather than hardcoded as 104 or 96 for every possible pair.
8. The S61/S62 comparison shows only T99/P99 and ACG/CCG; masking codon 99 leaves 285 identical available DNA bases. S61/S63 differs only at P15/A15 in the compared amino-acid region.
9. Changing baseline recalculates highlights and exact differences; matching dots never hide what the baseline letter actually is.
10. The worked CDR3 reads AAAPSCGLDLWADFGS, its D match is seven bases, and its alanine at IMGT113 uses the mixed G/CT D/J coloring. U remains explicitly unassigned.
11. The seven CDR3 examples preserve exactly the same outside-CDR3 amino-acid sequence; switching them is labeled as switching observed records.
12. Both the llama and alpaca examples keep source species separate from their alpaca reference species.
13. Candidate-overlap bars use the exact 9,042/7,036 and 132/108 counts and never imply calibrated error probabilities.
14. No “validated genotype,” proven separate locus, donor identity, clone identity, phylogenetic branch length, confidence percentage or folding limit is invented.
15. Every figure has its data/source scope accessible and a readable textual explanation.
16. Sequence selections, tooltips and labels work on mouse, keyboard and touch; information is not hover-only.
17. Both color themes are legible, reduced motion works, long alignments remain readable, and existing tab navigation/controls do not regress.
18. If using the walkthrough, run its existing verifier on all old and new steps. Inspect real layout at desktop and mobile widths; a static verifier cannot certify typography or animation.
19. If using a molecular view, residue selection follows the selected structure's own map; it never transfers a reference or unrelated sequence's numeric indices blindly.
20. Existing scientific analyses, active designer rules and model scores are not updated as a side effect of adding this educational tab.

Deliver a working integrated tab and a short implementation note listing the checks actually run, any remaining runtime limitations and the data snapshot used. Do not describe unrun browser tests as completed.

## 11. Source registry and evidence priority

Use the included `sources` registry for links. The most important sources are IMGT nomenclature and region definitions; the preserved alpaca IGHV DNA references; Wang et al. 2024 supplementary Table S3 for membership in the classical seventeen-reference set; ENA AM939757/AM939758 plus Achour et al. 2008 for genomic provenance; AIRR definitions for coordinates and junction versus CDR3; and OAS-nano's 2026 methods for reference coverage and provider calls.

Our own evidence consists of the validated reference alignment, the explicit sequence examples, the provider-annotation extraction and the selected-cohort assignment audit. These do not acquire independent experimental status by being shown beside literature. Preserve this distinction in badges and source drawers.

Local source filenames in the package are included so that every important number can be checked without relying on a narrative summary. Existing structural assets are referenced as optional integration inputs; no new experimental structure or predicted model is supplied by this germline-tab package.
