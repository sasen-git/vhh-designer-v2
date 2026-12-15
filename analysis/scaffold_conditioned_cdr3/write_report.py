"""Render findings from frozen numerical outputs; no model selection or inference."""
from common import *
import shutil
s=json.loads((R/'summary.json').read_text());n=pd.read_csv(R/'native_comparison.csv');r=pd.read_csv(R/'refined_comparison.csv');t=pd.read_csv(R/'template_selection.csv')
primary=r[~r.extra_bond];extra=r[r.extra_bond];passed=primary[primary.refinement_accepted.fillna(False)]
native_table='\n'.join(f"| {k.replace('_',' · ')} | {v['mean_rmsd']:.2f} | {v['median_rmsd']:.2f} | {v['under2_n']}/{v['n']} | {v['category_correct_n']}/{v['n']} |"for k,v in s['primary'].items())
ref_table=[]
for g in s['refinement']:
 if g['extra_bond']:continue
 median='—'if g['valid_median_rmsd']is None else f"{g['valid_median_rmsd']:.2f}"
 ref_table.append(f"| {g['method']} | {g['condition']} | {g['mode']} | {g['accepted_n']}/{g['attempted']} | {median} | {g['under2_and_valid_n']}/{g['attempted']} |")
effects='\n'.join(f"- **{e['condition']}**: framework-weighted mean error change {e['framework_weighted_delta']:+.3f} Å, descriptive 95% framework-bootstrap interval [{e['framework_bootstrap_95_low']:+.3f}, {e['framework_bootstrap_95_high']:+.3f}] Å. {e['cases_improved']}/9 improve numerically; the native winner changes for {e['native_winner_changes']}/9. Comparing the same ensemble members gives mean change {e['same_member_mean_delta']:+.3f} Å."for e in s['paired_effects'])
successes=passed[passed.cdr3_rmsd<=2].instance.unique().tolist()
txt=f'''# CDR3 prediction with known surroundings

The template experiment is complete: 43 existing experimental reference targets, 86 own/matched template conditions and four IgFold members per condition. A separate sequence-only control reproduces all four original models. The physical follow-up covers nine screened targets in **88 fixed/local-refinement runs**: 72 canonical-disulfide settings plus 16 additional-disulfide sensitivity settings.

**Providing the surrounding structure does not reliably solve the difficult CDR3 loops with this workflow.** IgFold's mean CDR3 error changes from 5.92 Å to 5.75 Å with actual surroundings and 5.98 Å with another matched VHH. The same 2/9 screened references are within 2 Å in all three conditions. The small favourable average change has an uncertainty interval crossing zero when the five framework groups receive equal weight.

This is a diagnostic reconstruction study, not a new folding model or evidence that CDR3 is biologically independent of its surroundings. The target loop sequence was supplied throughout. The new information was the **3D coordinates outside CDR3**.

This implementation is not a dedicated CDR3-only neural predictor: IgFold still predicts the entire domain under template guidance. NBB2 supplies a sequence-only starting loop. The physical follow-up then fixes or restrains the outside backbone. No computational speed-up has been established; the extra physical work adds cost.

## Template guidance

| Method · input | Mean CDR3 error, Å | Median error, Å | CDR3 ≤2 Å | Coarse contact category correct |
|---|---:|---:|---:|---:|
{native_table}

All errors are CDR3 Cα RMSD after framework alignment. Own = the target's actual outside structure with CDR3 removed. Cross = a different full sequence with exactly the same framework, selected by CDR1/2 similarity and metadata. Donor CDR3 sequence and geometry do not enter template selection. Every target/donor CDR3 coordinate, including IMGT insertion positions, is absent from inference inputs.

{effects}

The own-template median improves substantially, but that is not a corresponding broad improvement across cases: a small number of changes near the middle of this nine-case distribution move the median. The paired mean effect is the more transparent primary comparison here. Templates are soft guidance in IgFold, not frozen coordinates: supplied outside Cα atoms still differ by a median of approximately 0.44 Å after framework alignment.

Loop-only fitting removes the loop's placement relative to the scaffold. Median internal-shape error remains about 3.4 Å, so rigid placement is not the whole problem. The broad midpoint-contact label is still 8/9 correct for IgFold in all three conditions. Seven of the nine measured loops are in the detached class; always predicting detached already gives 7/9. This coarse label is not a formal kink/extended architecture classification or validation of detailed residue contacts.

The other 34 references are diagnostic controls with detected supervision similarity. Across all 43, IgFold median errors are 2.03 Å sequence-only, 2.34 Å own-template and 2.35 Å cross-template; mean errors are 2.86, 2.89 and 2.96 Å. These are not clean independent performance estimates.

## Fixed outside backbone versus local flexibility

The selected IgFold template loop or selected NBB2 sequence-only loop was grafted into the supplied outside backbone. Side chains were rebuilt using the target sequence. Fixed mode keeps outside N/CA/C/O stationary. Local mode permits restrained motion near the predicted loop and at its anchors. Both use the same bounded local minimization, without experimental CDR3 restraints.

| Starting loop | Surroundings | Mode | Pass quality screens / attempted | Median error among passes, Å | Pass and ≤2 Å / attempted |
|---|---|---|---:|---:|---:|
{chr(10).join(ref_table)}

Primary canonical-disulfide runs: **{len(passed)}/{len(primary)}** pass the geometry and residual-force screens. The unique targets represented among passing ≤2 Å outputs are {', '.join(x.replace('pdb_0000','').upper()for x in successes)or 'none'}. These repeated refinements are not independent biological observations. Medians among passing outputs can use different case subsets; they must not be read as a fair head-to-head ranking by themselves. Every attempted case remains in the success denominator.

The file `refined_comparison.csv` also contains the unrelaxed graft error, final loop error, internal-shape error, contact overlap, actual backbone movement, peptide distances, stereochemistry and failure reasons. This separates an improved placement from an improved internal loop shape or an invalid mechanical fit.

Missing experimental outside positions are filled from prediction. In the primary panel, outside residue coverage is at least {100*s['template_coverage']['primary_min']:.1f}%; a high overall percentage can still hide an important local gap. Fixing those filled positions can leave broken or shortened peptide connections elsewhere in the chain. Such reconstructions fail the whole-chain screen, even if CDR3 itself closes properly. They are not accepted as valid successes.

Passing the basic screens means finite coordinates, L Cα chirality, peptide C–N distances 1.15–1.55 Å throughout the chain, prescribed disulfides 1.85–2.25 Å, no heavy-atom nonbonded distances below 1.5 Å after excluding pairs within three covalent bonds, verified freezing of designated atoms, and residual movable-atom RMS forces no larger than 10 kJ/mol/nm. A run can pass the geometric checks yet fail this residual-force screen. It does **not** establish complete stereochemical quality, favourable folding energetics or experimental stability. The minimizer is capped at 1,500 iterations; no exhaustive loop search or molecular dynamics was performed.

## Additional cysteine pair

The two four-cysteine targets, 9Y3I-F and 9Y3J-C, are both FERG VHHs with the same framework and CDR1/2 sequences. They receive paired canonical-only versus additional C55–C112B bond settings (IMGT). The extra disulfide is a **sequence-derived topology hypothesis** connecting the two cysteines remaining after the conserved IMGT23–104 pair. It is not chosen from the target loop geometry. All 16 extra-bond runs are reported separately; they are not combined with the uniform primary setting or selected as winners by reference agreement. Even a reduced RMSD under an imposed bond would not demonstrate that the protein naturally forms that bond.

Of {s.get('extra_bond_pairs',{}).get('pairs',0)} matched canonical-versus-extra-bond comparisons, only **{s.get('extra_bond_pairs',{}).get('both_accepted_pairs',0)} pass the quality screens in both settings**, spanning {s.get('extra_bond_pairs',{}).get('targets_with_both_accepted',0)} unique target. This is too little usable replication to estimate a general extra-bond effect. The per-residue plot separates changes near the cysteine from errors remaining in the loop's middle; failed runs are drawn as dashed curves. See [paired extra-bond results](extra_bond_effects.csv).

## Independence and limitations

The protocol was amended during setup and quality review; it was not registered. Case and template inputs retain verifiable hashes. The earlier draft protocol hash was recorded, but a byte-identical copy of that initial document was not retained; the final manifest hashes the current amended document.

The nine primary targets passed the earlier screen for close domain/CDR3 similarity to the audited structural-supervision pools and span only five exact framework groups. This is not proof of unseen data: language-model pretraining is incompletely audited, NBB2's training sequences were reconstructed from public PDB entries, and some training records remain unresolved. Using the target's own surroundings is deliberately optimistic because that geometry already reflects the original loop, binding state and possible crystal context.

Cross templates are not automatically independent of training or biological lineage. Some donors share a study, and a different PDB label is not evidence of a different publication. There is no claim that template donation, model calibration or this small selected panel estimates broad prospective VHH accuracy. No antigen, crystal partners or solvent waters were supplied, even where experimental references may contain them. Synthetic-library 9G13 remains excluded; this does not mean every other construct has been certified natural.

## Practical conclusion

This workflow is useful as a controlled test of local compatibility and as a way to generate hypotheses. It does not yet justify using detailed predicted contacts or predicted loop buckets as ground-truth labels in the designer. A subsequent loop-reconstruction comparison should explicitly sample multiple CDR3 conformations on complete, carefully repaired scaffolds, benchmark without using the native loop to select candidates, and retain both own-context and donor-context conditions. Direct structural validation is still required for the decisive biological contrasts.

No new wet-lab measurement or assay order was made. No designer scoring changes or large prediction rollout were introduced.

## Files

- [Interactive visual report](report.html): template effects, fixed/local comparison, extra-bond sensitivity and a rotatable Cα explorer with clickable IMGT sequence positions.
- [Native selected models](native_comparison.csv), [all native members](native_members.csv), [donors and coverage](template_selection.csv).
- [All refinements](refined_comparison.csv), [paired effects](paired_effects.csv), [summary](summary.json), [verification](verification.json).
- [Protocol and amendments](PROTOCOL.md). Exact inputs and model coordinates are retained locally under `data_library/derived/scaffold-conditioned-cdr3-v1`.

Sources: [IgFold implementation](https://github.com/Graylab/IgFold), [ImmuneBuilder/NanoBodyBuilder2](https://github.com/oxpig/ImmuneBuilder), [OpenMM local minimization](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.LocalEnergyMinimizer.html).
'''
if len(r)<88:txt='**WORK IN PROGRESS: '+str(len(r))+'/88 physical refinements evaluated. Refinement findings and verification are incomplete.**\n\n'+txt
(R/'report.md').write_text(txt);shutil.copyfile(HERE/'PROTOCOL.md',R/'PROTOCOL.md');log('Written interpretation and protocol copy updated')
