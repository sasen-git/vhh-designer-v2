# Independent VHH validation: frozen pilot

Status: **design package only**. Tamarind authentication works. The account reports `wetLabAccess=false`; no validation request, quote, lab disclosure or order has been submitted. Request access at https://app.tamarind.bio/app/assays. Prices and provider acceptance are unknown.

## What this experiment can resolve

The first question is whether the selected VHH sequences produce soluble, predominantly monomeric proteins with reproducible unfolding behaviour. The separate structural question is whether the CDR3 adopts the conserved or divergent geometry predicted within a matched pair. Neither expression yield nor a melting temperature answers that structural question by itself.

The core panel is **12 distinct sequences**: five repertoire pairs from five exact framework backgrounds plus two published assay controls. An optional 20-sequence panel adds four pairs from four further backgrounds. Every pair has identical four-part framework sequence and equal CDR3 length; at least one of CDR1 or CDR2 is identical. P04 and P05 are identical everywhere outside CDR3. The original sequencing study and broader programme are retained. Different sequence IDs or studies do not establish different donors or clones.

The 18 repertoire candidates in the expanded panel have no close hit detected in either audited structure-supervision pool at the specified thresholds. Language-model pretraining overlap, incomplete training records, source sequence accuracy and germline/clone ancestry remain unresolved. The control pair is intentionally training-overlapping and includes an engineered mutant; it must never be counted as a new natural pattern.

## Frozen primary contrasts

| Pair | Matching | NBB2 within-pair CDR3 RMSD | IgFold within-pair CDR3 RMSD | Question |
|---|---|---:|---:|---|
| P01 | Framework + CDR2; CDR3 length 17 | 2.06 Å | 11.37 Å | Which model, if either, captures the large difference? |
| P02 | Framework + CDR2; length 21 | 0.31 Å | 0.30 Å | Is the predicted preservation of loop shape real? |
| P03 | Framework + CDR1; length 19 | 2.16 Å | 5.84 Å | Does changing CDR2/CDR3 coincide with a large shape change? |
| P04 | Identical everywhere outside CDR3; length 19 | 4.18 Å | 4.70 Å | Can different CDR3 sequences produce different shapes on an identical outside sequence? |
| P05 | Identical everywhere outside CDR3; length 10 | 0.63 Å | 0.53 Å | Does a second, shorter-loop background preserve shape? |

These are comparisons between two predicted structures within a pair, not errors against experiment. Even a very small within-pair difference can occur when both predictions have the same systematic error. Observational sequence pairs do not isolate which individual substitution causes an effect.

Exact sequence names, hashes, CDRs, IMGT55 identity, cysteine counts and source studies are in `experimental_panel.csv`; use `core12.fasta` or `expanded20.fasta`. The sequence strings are mature variable domains, without a manufacturing tag or signal peptide. Do not silently add provider-specific formats to the analysis sequence.

## Step 1 — provenance and manufacture readiness

1. Resolve source reads, donor/clone metadata where available, and potential sequencing artefacts for the selected repertoire sequences. Keep missing donor/clone fields explicitly missing. Confirm study independence separately from database independence.
2. Agree a common expression construct, secretion strategy, purification tag and any tag-cleavage plan with the laboratory. Use the same format, host, buffer and handling within each pair. Keep canonical cysteines intact. Do not infer extra disulfide topology from cysteine counts.
3. Blind sample identities and model preference for measurement and analysis. Randomize plate and production order, with controls on each batch. Record batch, concentration, purity, monomer fraction and all failed expressions; failures are outcomes, not exclusions to discard.
4. Confirm three independent expression/purification preparations per construct if feasible. Repeated wells from one preparation are technical replicates and do not give three independent biological observations. This is a feasibility and effect-size pilot, not a powered population-wide test.

## Step 2 — target-independent biophysical measurements

Primary deliverables: soluble purified yield, identity/purity checks, monomer versus aggregate assessment, thermal unfolding curves, transition temperature/onset/width, and a cooling/reheating or equivalent refolding assessment agreed with the lab. SEC-MALS, non-reducing/reducing analysis and disulfide mapping are useful additions, but they are **not promised by the current Tamarind catalog**.

The published R303 / C33A-C102A control pair (IMGT C38A-C110A; structures 6DBA and 6U14) has a reported approximately 12 °C melting-temperature decrease and impaired refolding despite a similar crystal structure. Use it to check whether the workflow distinguishes structural similarity from stability. Directional replication is more realistic than expecting the same absolute temperatures under a different method, buffer or production format. Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC7096713/

Current catalog options, verified 28 November 2026:

- **Ginkgo developability:** minimum 20 sequences; VHH format and E. coli host are explicit options. Lists titer, nanoDSF, AC-SINS in PBS, HIC and PSP CHO; estimated catalog turnaround 4–6 weeks. This accommodates the optional expanded20 panel, subject to lab acceptance. AC-SINS is not SEC-MALS and the format/interpretation for VHH needs confirmation.
- **Adaptyv thermostability:** minimum one sequence, nanoDSF; estimated catalog turnaround 1–2 weeks. The core12 is within the count range, but purified protein supply/production, replicates, buffer and refolding measurements need confirmation. https://docs.adaptyvbio.com/docs/experiment-types/thermostability
- **Adaptyv expression:** minimum 20 sequences, cell-free workflow; estimated catalog turnaround 1–2 weeks. This may provide an initial expression screen. Expression is not proof of correct loop geometry.

No target binding assay is needed for this primary question. Known affinities are not substitutes for fold/contact measurements. The local `ginkgo_draft_validate.json` is a draft, not a validated or accepted order. Provider-specific sequence and replicate handling must pass validation once access is enabled. Sending even an estimate request will disclose the named sequences to the lab and requires approval of that concrete request.

## Step 3 — direct validation of decisive geometry

Prioritize both members of **P01** and **P04** for direct structure determination, with P02 as a predicted-conservation comparator if capacity allows. NMR in solution or experimentally solved structures can distinguish the alternatives; the appropriate method depends on achievable sample quality and partner-lab expertise. Include apo measurements where possible. Antigen binding and crystal packing can change CDR3 conformations; predictions of an isolated VHH should not be evaluated against a bound conformation without documenting that context.

Disulfide mapping validates covalent connectivity. Residue-resolved NMR restraints or a sufficiently resolved structure validate particular intramolecular contacts. HDX, scattering or cross-linking can constrain hypotheses but should not be presented as atomic-resolution proof of a specific CDR3 side-chain contact.

Prespecify framework-aligned CDR3 Cα RMSD, identical residue mapping, CDR3 completeness, independent chain/assembly checks and contact definitions. Report both all-heavy-atom experimental contacts and the backbone/Cβ subset used for predictor comparability. Examine 4.0, 4.5 and 5.0 Å contact cutoffs. Keep unsupported or heterogeneous loop conformations as such rather than forcing a single class.

## Analysis and progression decision

Analyze each pair first. Report independent-preparation variation and confidence intervals; do not treat every residue, model member or repeated well as an independent biological replicate. This selected pilot can test feasibility and specific contrasts, but five core backgrounds cannot establish a universal germline or framework rule. Determine the next sample size from measured variance and a prespecified practically meaningful effect rather than claiming power from the number of available sequences.

If a pair supports a proposed mechanism, a later reciprocal, controlled substitution experiment can distinguish the contribution of CDR3 from the changing other CDR, with rescue controls where appropriate. That is a follow-up design, not an inference already established by these comparisons.

Maintain the pause on expanded prediction and designer scoring until the overlap audit, decisive measurements and context/provenance review support a defensible use. Experimental results, provider approval and budget approval are all still pending.
