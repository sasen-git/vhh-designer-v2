"""Assemble the reviewable analysis, without modifying designer rules."""
import json
import numpy as np
import pandas as pd
from common import OUT,RESULTS

def main():
    read=lambda name:json.loads((RESULTS/(name+'.json')).read_text())
    st=read('structural_summary');bm=read('benchmark');mid=read('midpoint_summary');models=read('midpoint_models');atlas=read('contact_atlas');rob=read('robustness');seq=read('sequence_summary');qa=read('verification')
    table=lambda headers,rows:'| '+' | '.join(headers)+' |\n| '+' | '.join(['---']*len(headers))+' |\n'+'\n'.join('| '+' | '.join(map(str,r))+' |'for r in rows)
    at={s['group']:s for s in atlas['summary']};ms={s['group']:s for s in mid['summary']};order=['9–12','13–16','17–20','21–26']
    counttable=table(['CDR3 length','Domains','Median outside sites','10th–90th percentile','Mean CDR1 / CDR2 / framework sites'],[[k,at[k]['n'],f"{at[k]['supporting_sites']['median']:.0f}",f"{at[k]['supporting_sites']['p10']:.0f}–{at[k]['supporting_sites']['p90']:.0f}",' / '.join(f"{at[k][c+'_sites']['mean']:.1f}"for c in ['CDR1','CDR2','framework'])]for k in order])
    midpointtable=table(['CDR3 length','≥half of midpoint touches framework','≥half touches any non-CDR3 residue','Mean midpoint fraction contacting nonlocal CDR3'],[[label,f"{ms[key]['framework_contacting_fraction']:.1%}",f"{ms[key]['nonCDR3_contacting_fraction']:.1%}",f"{ms[key]['self_nonlocal_mean_mid_fraction']:.1%}"]for label,key in [('9–12','≤12'),('13–16','13–16'),('17–20','17–20'),('21–26','≥21')]])
    modeltable=table(['Length predictor','Mean absolute error, aa','Rounded prediction within ±2 aa'],[[k.replace('_',' '),f"{bm[k]['macro']['mae']:.3f}",f"{bm[k]['macro']['within2_rounded']:.1%}"]for k in ['baseline','loop_lengths','cdr1','cdr2','cdr12_additive','cdr12_joint','cdr12_cys','tetrad_cdr12','framework','previous_full','all_support']])
    shapetable=table(['Shape predictor (all include length)','AUROC','Brier score ↓'],[[k.replace('length_','').replace('_',' '),f"{v['auc']:.3f}",f"{v['brier']:.4f}"]for k,v in models['scores'].items()])
    pd.DataFrame([dict(model=k,**v['macro'])for k,v in bm.items()]).to_csv(RESULTS/'prediction_metrics.csv',index=False);pd.DataFrame([dict(model=k,**v)for k,v in models['scores'].items()]).to_csv(RESULTS/'midpoint_model_metrics.csv',index=False);pd.DataFrame(mid['profiles']).to_csv(RESULTS/'midpoint_contact_profiles.csv',index=False)
    features=np.load(OUT/'support_features.npz');predictions=np.load(OUT/'oof_predictions.npz');yy=features['y'];pg=features['programme'];bylength=[]
    for lo,hi in [(0,8),(9,12),(13,16),(17,20),(21,26),(27,100)]:
        for key in ['baseline','cdr1','cdr2','cdr12_joint','framework','all_support']:
            rr=[]
            for group in np.unique(pg):
                keep=(pg==group)&(yy>=lo)&(yy<=hi)
                if keep.sum()>=100:rr.append({'n':int(keep.sum()),'mae':float(np.mean(abs(predictions[key][keep]-yy[keep]))),'bias':float(np.mean(predictions[key][keep]-yy[keep]))})
            bylength.append({'length_bin':f'{lo}–{hi}','model':key,'eligible_programmes':len(rr),'n':sum(q['n']for q in rr),'macro_mae':float(np.mean([q['mae']for q in rr]))if rr else None,'macro_bias':float(np.mean([q['bias']for q in rr]))if rr else None})
    pd.DataFrame(bylength).to_csv(RESULTS/'length_prediction_by_length.csv',index=False)
    txt=f'''# CDR3 length, support, placement and contact chemistry

Analysis date: 23 November 2026. All-VHH scope. Designer rules were not changed.

## Main finding

Length is associated with a **distribution of contact arrangements**, not a fixed number of required contacts. Longer loops contact more framework and CDR2 residues overall, even as their middle can become less framework-contacting and more internally connected. The loop's endpoints, middle, disulfide topology and partner contacts need to be treated separately.

This analysis measures contacts in selected, experimentally solved domains. It cannot infer a minimum contact quota for successful folding, the energetic value of each contact, or whether a proposed graft will fold. Those require outcome-labelled experiments or separately validated energetic/structural models.

## A queryable length-conditioned contact atlas

Primary atlas: **674 unique camelid-labelled experimental domains with complete CDR coordinates and CDR3 length 9–26**. A contact is a non-hydrogen distance ≤4.5 Å between CDR3 and another residue in the same VHH; residues fewer than four sequence positions apart are excluded to remove adjacent peptide-chain contacts.

Three quantities are retained separately: distinct outside residues contacting CDR3; distinct CDR3 residues receiving contacts; and residue-pair edges. One CDR3 residue can contact several outside residues, and vice versa. These counts are not independent mechanical constraints.

{counttable}

The atlas contains **24,883 residue-pair edges**. The length-only conditional median/10th/90th-percentile model uses a quadratic spline with four knots and fixed regularization. Publication/identical-CDR3 groups are held out together. The median predictor has mean absolute error **{atlas['validation']['median_predictor_mae']:.2f} sites**, versus **{atlas['validation']['no_length_baseline_mae']:.2f}** for a length-independent median. Held-out coverage of the nominal 10th–90th-percentile interval is **{atlas['validation']['held_out_interval_coverage']:.1%}**, with a mean width of {atlas['validation']['held_out_mean_interval_width']:.2f} sites; these are reference intervals, not required minima or confidence intervals on the median.

For a 20-aa loop, the fitted, group-weighted curve estimates a median of 20 outside contacting residues and an approximate 15–24 reference interval. The **raw exact-length subgroup** has 70 domains from 58 publications, median 19 and empirical 10th–90th percentiles 17–22. Smoothing across lengths and group weighting explain the difference; these are distinct estimates, not interchangeable values.

![Contact counts]({RESULTS}/length-contact-range.png)

### Where the contacts occur

The matrix indexes length bin × relative CDR3 position × IMGT outside position, with observed-domain denominators. It retains exact amino acids, exact CDR3 positions, closest atom names and distances in the underlying contact table. CDR3-relative positions run from its N-terminal start to its C-terminal end. They are sequence coordinates, not distances along the folded structure.

Frequently observed support includes CDR1 **36–38**; the FR2 region **39–42, 50, 52 and 55**; CDR2 **56–58 and 64**; FR3 **66**; and framework residues around the loop base. These are recurrent sites, not mandatory residues. IMGT55 is **FR2**, beside CDR2, not part of IMGT CDR2. CDR1 interactions concentrate toward the CDR3 start in the aggregate, while CDR2 interactions involve more of the internal loop in longer CDR3s. Both ends retain characteristic framework contacts.

![Contact-location matrix]({RESULTS}/contact-location-map.png)

The query utility supports exact length or a specified neighbouring-length window, midpoint-only contacts, and chemistry filters. Zero-contact structures remain in denominators. A low-support flag prevents a rare insertion observed once from being read as a robust universal site; displayed site intervals are sequence-level Wilson intervals, not publication-adjusted intervals. The complete matrix and counts are available in `contact_matrix.csv`, `support_positions.csv`, `contact_counts.csv`, and the exact-length examples.

### Is the requirement charge-based?

**No universal charge-matching requirement is established.** Of the observed residue-pair edges, 78.1% join residues assigned neither positive nor negative charge; 17.8% have one charged residue; 2.4% involve histidine; 1.1% join opposite-charge residues; and 0.7% join like-charge residues. “Neither charged” includes polar, aromatic, hydrophobic, glycine and proline residues: it does not mean every such contact is hydrophobic.

A more specific geometric test finds **134 putative ionic edges in 115/674 domains (17.1%)**: K/R versus D/E with the charged side-chain atoms within 4.0 Å. Opposite-charge residues merely touching through backbone atoms do not qualify. Histidine is separate because protonation depends on pH/environment. Long-range electrostatics are not measured by this cutoff, and a rare ionic contact can still be energetically important.

Recurring ionic arrangements include **FR2 R50 to CDR3 D/E** in 39 domains, and **FR3 D66 to CDR3 R** in 13. These are descriptive counts, without a novelty claim or mutation recommendation. Contact counts do not quantify salt-bridge energies or hydrogen-bond orientation.

![Chemistry]({RESULTS}/contact-chemistry.png)

The 2026 [Therapeutic Nanobody Profiler study](https://www.nature.com/articles/s42003-026-09594-y) also describes aromatic/hydrophobic contacts between compact CDR3 loops and the tetrad, including F42–CDR3 aromatic arrangements. Thus non-charge packing is biologically plausible; our uncharged-edge category is broader than those experimentally analysed interaction classes.

## Midpoint versus projecting or folded-back CDR3

The primary midpoint is ±2 sequence positions around the centre: five residues for odd lengths and four for even lengths. “Framework-contacting” means at least half of these residues contact framework within 4.5 Å; “detached” means none; intermediate cases are retained separately. These operational contact classes are **not** the published C-terminal kink-angle classification, nor proof that a loop is fully solvent-exposed or autonomously folded.

{midpointtable}

The change from 17–20 to 21–26 is reproducible across all 12 combinations of midpoint-window definition and distance threshold tested. The mean fraction of midpoint residues contacting framework falls by **15.2 percentage points** (publication/identical-CDR3 cluster bootstrap interval **−21.8 to −8.3 points**), while nonlocal contacts within CDR3 rise by **10.5 points** (**+4.0 to +16.8**). All six species × tetrad strata with at least three domains in both length bins have the same directions; their common-support weighted changes are −20.4 and +15.5 points. This is not full germline control.

Nevertheless, **64.8%** of 21–26-aa loops have at least half their midpoint contacting some non-CDR3 part of the VHH. Only 5/88 have no such midpoint contacts. There is no demonstrated universal length at which scaffold support disappears. More total external contacts can coexist with fewer external contacts at the midpoint.

![Midpoint support]({RESULTS}/midpoint-support.png)

Two actual examples illustrate different placement despite matching length and hallmark: [7ON5](https://www.rcsb.org/structure/7ON5) chain A and [4JVP](https://www.rcsb.org/structure/4JVP) chain A both have 20-aa CDR3 and FERG. They have 0/4 versus 2/4 midpoint residues contacting framework, and reaches of 28.4 versus 17.2 Å. They are different sequences with different bond topology, not a controlled mutation pair. The illustration uses aligned measured C-alpha coordinates; circles identify the actual midpoint, which need not be the furthest geometric tip.

![Structural examples]({RESULTS}/midpoint-examples.png)

Nonlocal intraloop contacts require a sequence separation of at least four. Antigen contacts are counted only for unambiguously annotated protein/peptide/DNA/RNA chains; crystallization additives, ions and solvent are excluded. Absence of an annotated partner is not evidence of an antigen-free experiment. In the 403 domains with such partner atoms, an average 65.0% of midpoint residues touch that partner. This is a selected bound subset, not a population rate.

### Do midpoint sequence attributes predict placement?

Exploratory shape prediction uses **499** strongly framework-contacting or detached cases, excluding intermediate cases. Five folds hold out connected groups sharing publication or identical CDR3 (339 groups). The target is now **contact geometry**, so using CDR3 sequence is legitimate; none of these CDR3 features enters the length-prediction models below. All classifiers use fixed regularized logistic regression; chemistry features and residue identities are fitted only in training folds.

{shapetable}

The midpoint's simple composition or position-specific residues add no robust improvement alone. A useful follow-up signal is the **first three and last three CDR3 residues**: with length, these give AUROC 0.816 and a Brier improvement of 0.0374 over length alone (cluster interval 0.0246–0.0496). Adding them to the outside-plus-midpoint model improves Brier by 0.0096 (0.0042–0.0150). Endpoint residues may encode base geometry, ancestry or both; this is not proof of a causal stem motif or a germline-independent discovery. These positional/stem comparisons were added after inspecting the initial composition result and are explicitly exploratory.

The broad distinction between compact/framework-contacting and extended loops is already reported, including in the [2026 NbFrame/NbForge preprint](https://doi.org/10.64898/2026.02.13.705647). Our midpoint-specific calculations are new analyses in this project; novelty is unestablished, and published structural cohorts may overlap ours.

## One versus two disulfides

The bond is S–S, formed from two cysteine thiols. Sequence cysteine counts only identify possible partners. For the clean structural comparison, every cysteine SG atom must be observed, the canonical IMGT23–104 bond must be present, SG distances must be 1.8–2.3 Å, and no cysteine can be assigned twice.

**490** domains with exactly two cysteines and one geometric bond have mean CDR3 **14.97 aa**; **105** with four cysteines and two bonds have mean **18.87 aa**: difference **3.89 aa**. Sequence-bootstrap interval: 3.09–4.69; this interval does not account for publication/clone dependence. Exact-CDR3 deduplication leaves means 14.95 versus 18.75. SG-cutoff sensitivities at 2.1/2.3/2.5 Å give differences 3.89/3.89/3.96 aa.

Among the 105 two-bond domains, the extra bond links IMGT55–CDR3 in 66, another FR2 site–CDR3 in 4, CDR1–CDR3 in 26, two sites within CDR3 in 8, and another arrangement in 1. The raw contrast remains positive within the main species, but falls to 1.76 aa in the limited species × FERG common-support subset. It is not a causal effect of adding a bond, and two bonds are not universally better.

On the larger sequence cohort, inherited-framework and study controls substantially weaken the external-cysteine/length association. For example, C55's within-stratum contrast is −0.047 aa with a programme-bootstrap interval −0.543 to +0.405. A residual CDR1-cysteine signal in the near-CDR3 sensitivity (+0.377 aa, interval +0.093 to +0.741) covers only four eligible programmes; a canonical-pair CDR2-cysteine sensitivity (+0.311, +0.082 to +0.540) likewise covers four. These limited exploratory subsets do not establish general length rules.

## CDR1, CDR2 and their combination as length predictors

**353,200** exact-CDR3 representatives from 13 research programmes, with five programme-separated folds and equal programme weighting. CDR3 sequence, its cysteines, its composition, total domain length and query-specific structure geometry are excluded from every length feature set. Explicit tests cover loop lengths, charges, amino-acid composition, terminal loop chemistry, interactions, cysteine anchor sites, all 120 base-position CDR1 × CDR2 pairs selected within nested training folds, and contact-derived subsets.

{modeltable}

CDR1 is the stronger loop-only predictor. Adding CDR2 to CDR1 changes mean error by just **0.020 aa** (programme-bootstrap interval **−0.052 to +0.068**). Adding external cysteine sites to the loop model improves error by 0.088 aa, but adding the new support descriptors to the previous full framework-plus-loop model improves it by only 0.0026 aa (−0.0028 to +0.0089). The nested cross-loop pair model has MAE 3.682 and no stable strong pair; selected positions vary across folds. The contact-derived subset underperforms the full loop model.

Routing separate full models by extra cysteines outside CDR3 gives MAE 3.002, but the gain over the prior full model is only 0.020 aa (−0.007 to +0.053). Refitting after near-CDR3 collapse on **269,295** representatives reduces this gain to 0.011 aa (−0.008 to +0.029). No clear predictive breakthrough or new designer rule is supported. The known synthetic CeVICA programme is retained in primary analysis; excluding it from scoring is reported separately and is not described as a fresh training run.

Saved held-out errors and bias by true-length bin are in `length_prediction_by_length.csv` (at least 100 observations per included programme/bin). Conditioning on the true outcome creates range restriction and regression-to-the-mean effects: poor prediction of very long loops cannot, by itself, establish that their scaffold is mechanically irrelevant. The direct contact measurements above address that hypothesis more closely.

![Length benchmark]({RESULTS}/support-length-benchmark.png)

## Validation, provenance and limits

SAbDab2 snapshot: 22 November 2026. The coordinate archive is read without extracting the full archive. Of 2,460 eligible metadata rows, 2,068 pass independent sequence-to-atom mapping; 366 are rejected for mismatches and 26 for numbering quality. They represent 752 unique sequences; 721 have complete CDR C-alpha coordinates, and 674 have CDR3 length ≥9. The metadata-eligible unique cohort includes three CDR3s longer than 26, but none passes this complete primary analysis, so long-tail extrapolation is inappropriate.

Full-domain sequence deduplication does not remove all clonality, target selection or publication effects. Publication/identical-CDR3 grouping is used for structural prediction and key midpoint intervals. Framework nearest-reference matching is an ancestry proxy, not a full nucleotide-based germline call. The controlled sequence strata include programme, candidate-site-masked V-reference tie group, J proxy, mutation bin, tetrad and CDR1/2 lengths. Full-framework cysteine counts include insertions for descriptive analyses; the predefined prediction feature uses base positions (77 discrepancies among 353,200 rows). Noncanonical C23/C104 sequences are separately audited.

Static structures do not establish dynamics, stability, folding yield or mutation effects. Missing side chains, alternate conformations, antigen selection, crystallographic packing, resolution and mapping exclusions can affect contacts. “No contact observed” is not “no energetic coupling.” There are no failed-fold negative controls. Confidence intervals are exploratory, conditional on the fitted models, and uncorrected for the many follow-up comparisons. This is retrospective work, not fresh prospective validation.

The analysis retains immutable raw data, contact edges, structure identities, exclusions, fitted predictions and query outputs. Verification checks cover target leakage, row identity, held-out groups, additive-loop constraints, geometry classes, midpoint definitions, metric reconstruction and exact visual examples. See `verification.json` and `contact_verification.json` for completed checks; figures were also visually inspected.

## How to use the result

Use a **conditional compatibility reference**: expected contact range, likely outside sites, location along CDR3, disulfide connectivity, midpoint versus stem support, and local chemistry. A future graft score should test whether an arrangement is plausible for its geometry, with separate treatment of projecting and folded-back loops. Do not turn the mean contact count or a frequently seen residue into a hard requirement.

For a learned model beyond this descriptive atlas, the natural target is a distribution over residue-pair contacts conditioned on length, both sequences and topology. Hierarchical pooling across scaffold families and studies would be necessary where exact combinations are sparse. Benchmark it on held-out publications/lineages, then validate against folding/stability outcomes before using it as a designer filter.
'''
    (RESULTS/'README.md').write_text(txt)

if __name__=='__main__':main()
