# First experiment: Nb119 IMGT57–110 mutation cycle

Prepared 30 November 2026. **Local preparation complete; no lab quote or order submitted.** Tamarind is connected, but the live assay catalog reports `wetLabAccess: false`. Access can be requested at [Tamarind Assay Portal](https://app.tamarind.bio/app/assays). The draft request has not been validated by Tamarind; only local sequence/schema checks have run.

## The specific question

Does changing the combination of residues at IMGT57 in CDR2 and IMGT110 in CDR3 affect the measured thermal behavior of a fixed Nb119 sequence background? A later thermodynamic experiment can ask whether the positions are energetically coupled in folding.

The four-state comparison holds all other residues, CDR lengths and canonical cysteines fixed. It avoids comparing Nb119 with the multiply changed, engineered 9EZU sequence. That optional reciprocal experiment is outside this first panel.

| Named construct | IMGT57 | IMGT110 | Purpose |
|---|---|---|---|
| 5IMM_B_parent | R | D | Experimental parent sequence |
| 5IMM_B_R57G | G | D | Change the CDR2 position alone |
| 5IMM_B_D110N | R | N | Change the CDR3 position alone |
| 5IMM_B_R57G_D110N | G | N | Change both positions together |

All domains are 125 residues with an 18-residue CDR3 and two canonical cysteines. IMGT57 is sequence index52; IMGT110 is sequence index102. These are **different numbering systems**: the mutation names use IMGT, not raw sequence indices. The validated files contain the exact domain sequences, without production tags or a signal peptide.

## Structural checks completed before spending

We re-read the archived experimental atom coordinates for 5IMK, 5IML, 5IMM and 5IMO and confirmed the same Nb119 domain sequence in all four. The nearest R57/D110 heavy-atom distances are 2.641, 2.947, 2.810 and 2.771 Å, respectively. These are compatible with an ionic contact and persistent across crystal forms. They are four structures from one sequence and publication, **not four independent biological discoveries**.

Two features change the experimental interpretation:

1. Both R57 and D110 also contact antigen in all four complexes. The closest antigen distances are 3.45–3.91 Å for R57 in the human complexes and 2.86–3.03 Å in the mouse complexes; D110 is within 2.58–2.74 Å across all four. These are closest heavy-atom distances, not interaction energies. An affinity change alone cannot establish an internal folding effect.
2. D110 also contacts W58 at 2.88–2.93 Å. A two-position mutation effect can involve rearrangement of this local network; it should not automatically be assigned entirely to the R57–D110 salt bridge. R→G also changes backbone flexibility/packing, while D→N changes charge but can preserve some hydrogen-bonding opportunities.

5IMM and 5IMO contain mouse Vsig4, whereas 5IMK and 5IML contain human VSIG4. Any later binding request must specify the species and antigen construct. The primary stability pilot uses **no antigen**. [5IMM](https://www.rcsb.org/structure/5IMM), [5IMK](https://www.rcsb.org/structure/5IMK), [5IML](https://www.rcsb.org/structure/5IML), [5IMO](https://www.rcsb.org/structure/5IMO)

## First-stage assay choice

**Recommended small-panel pilot:** Adaptyv nanoDSF through Tamarind, subject to access, lab feasibility and a reviewed quote. The current catalog permits one or more sequences, and its documented outputs include Tm, onset temperature and transition width. The public service page says thermostability includes expression. Confirm actual construct format, purification, yield/QC reporting and raw-data delivery in the quote; do not assume all extra measurements are included. [nanoDSF service documentation](https://docs.adaptyvbio.com/docs/experiment-types/thermostability), [public service listing](https://www.adaptyvbio.com/services)

The live Ginkgo developability offering requires at least20 distinct sequences; it is a poor match for this four-sequence first question. A-Alpha's available offering is binding-focused, and would not by itself test antigen-free thermal stability. We will not pad the panel with irrelevant sequences or duplicate sequences to satisfy a service minimum.

The catalog lists1–2 weeks for nanoDSF, while Adaptyv's public site says2–3 weeks. The public starting price is $99/protein: four unique sequences imply a **$396 advertised starting-price arithmetic floor, not a quote**. Independent preparations, additional QC, minimum charges, shipping or other work may alter the total. No cost has been accepted or incurred.

## Requested pilot design

- Four unique constructs; request **three independently expressed and purified preparations per construct**, grouped into three matched preparation blocks. This is twelve protein preparations, not twelve different sequences. Each block contains all four variants.
- Request two technical nanoDSF repeats per preparation. These provide measurement QC and are averaged within a preparation; they do not make the biological sample size24.
- Use the same monomeric VHH format, tags, expression/purification workflow, buffer, concentration and temperature ramp for all variants. Do not substitute an Fc fusion. The exact produced sequence, including tags, must be reviewed. Production conditions remain lab-confirmation items rather than invented API settings.
- Measure antigen-free proteins. Randomize variant assay order within blocks and keep analyst labels blinded where practical. The supplied template gives a proposed reproducible run order, not a vendor plate allocation.
- Request raw fluorescence-temperature traces, transition/fit QC, Tm, onset and transition width per preparation. Record expression failures as outcomes, not silent omissions.
- Ask separately whether SEC monomer recovery, aggregation/scattering and heating/cooling reversibility can be added and how they are priced. These are scientifically useful, but are not promised by the present API offering.

The draft uses four unique named sequences and requests biological preparations in the notes. The lab must explicitly confirm this; repeated aliquots or technical scans are not substitutes. Three blocks are a pilot for feasibility and variance estimation, not a claim of adequate confirmatory power.

## Analysis specified before mutant measurements

Let T(R,D), T(G,D), T(R,N) and T(G,N) denote the Tm estimates for the four variants within one matched preparation block. The primary pilot contrast is:

**Interaction in Tm = T(G,N) − T(G,D) − T(R,N) + T(R,D).**

Compute it separately in each complete preparation block, after averaging valid technical repeats within a preparation. Summarize the mean, all individual block contrasts and a pointwise t interval across independently prepared blocks. With three blocks, the interval has only two degrees of freedom and may be wide. Do not treat technical repeats, temperature points, or separate crystal structures as independent replicates.

Report the single-mutant and double-mutant changes from the parent as well. A nonzero interaction means the thermal effects are nonadditive on the Tm scale. It does not, by itself, establish rescue, the energy of one salt bridge, loop conformation or a universal VHH rule. A result consistent with zero is inconclusive unless the interval excludes a predeclared biologically meaningful effect.

If a construct fails expression, lacks a usable transition, aggregates severely or shows ambiguous multiple transitions, flag that outcome. Do not pick a different peak or discard a poorly performing construct to make the cycle complete. If fewer than three complete independent preparation blocks remain, keep the result descriptive and report the missingness. Repeated measurements of one preparation do not repair missing biological replication.

Tm is a thermal-transition phenotype, not an equilibrium folding free energy. To estimate energetic coupling, a second stage must establish reversible unfolding under common conditions and measure the four folding free energies at the same temperature. A corresponding free-energy cycle can then be evaluated with uncertainty and structural checks. [Experimental double-mutant-cycle example](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0021624)

## Follow-up decisions

1. **Coherent thermal interaction and acceptable QC:** confirm with more independent preparations; choose their number from pilot contrast variance and a predeclared meaningful effect. Add reversible equilibrium unfolding and structural/solution measurements. Consider an R57Q series to separate charge-related effects from the special consequences of glycine.
2. **Binding changes without a thermal effect:** test direct antigen-contact changes as a leading explanation. Do not relabel this as improved folding. Mouse and human targets should be analysed separately.
3. **Little thermal difference with wide uncertainty:** improve precision before concluding the contact is dispensable.
4. **Expression/aggregation or irreversible-unfolding problems:** these may be useful compatibility findings, but they prevent a simple equilibrium coupling-energy interpretation.

## Handoff files and current limit

- `results/four_variant_panel.csv` and `.fasta`: exact four domains.
- `results/sequence_validation.csv` and `parent_numbering.csv`: mutation and numbering audit.
- `results/internal_contact_audit.csv` and `antigen_contact_audit.csv`: original-coordinate checks.
- `results/pilot_result_template.csv`: blank results sheet with preparation blocks and technical-repeat IDs.
- `results/tamarind_validation_request_DRAFT.json`: proposed request for validation only; not sent.
- `results/status.json`: access, quote and submission status.

The next external step is to enable Tamarind Assay Portal access. Then the exact request can be validated; a lab quote requires approval to disclose these four sequences to Adaptyv. The lab, sequence list, actual preparation count, settings and final price must be concrete before an order is approved. No lab messages, sequence disclosure, paid compute, quote requests or orders were made during this preparation.
