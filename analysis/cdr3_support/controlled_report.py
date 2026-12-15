"""Build the self-contained scientific report and provenance-preserving exports."""
import json
import numpy as np
import pandas as pd
from controlled_common import DEST,RES,BIO

def table(headers,rows):
    return '\n'.join(['| '+' | '.join(headers)+' |','|'+'|'.join(['---']*len(headers))+'|']+['| '+' | '.join(str(v)for v in row)+' |'for row in rows])
def pct(v):return f'{v*100:.1f}%'
def qval(v):return f'{v:.4g}'

def run():
    d=pd.read_parquet(DEST/'domains.parquet');e=pd.read_parquet(DEST/'partner_edges.parquet');p=pd.read_parquet(DEST/'site_observations.parquet');t=pd.read_csv(RES/'position_trends.csv',dtype={'position':str});c=pd.read_csv(RES/'site_composition.csv',dtype={'position':str});m=pd.read_csv(RES/'stem_motifs.csv');cross=pd.read_csv(RES/'outside_end_motifs.csv');pred=json.loads((RES/'stem_prediction.json').read_text());audit=json.loads((RES/'prepare.json').read_text());verify=json.loads((RES/'verification.json').read_text());mapinfo=json.loads((RES/'map_summary.json').read_text());known=pd.read_csv(RES/'known_publication_prediction.csv');rep=pd.read_csv(RES/'repeated_stem_prediction.csv').pivot(index='seed',columns='features',values='brier');sensitivity=pd.read_csv(RES/'position_sensitivity.csv',dtype={'position':str})
    d.to_csv(RES/'structural_cohort.csv',index=False);e.to_csv(RES/'partner_contact_records.csv.gz',index=False,compression='gzip');e.groupby(['other_position','other_aa','cdr3_position','cdr3_aa']).agg(domains=('instance','nunique'),publication_or_PDB_groups=('citation','nunique')).reset_index().to_csv(RES/'partner_numbered_positions.csv',index=False)
    def trend(pos,out):return t[(t.position==str(pos))&(t.outcome==out)].iloc[0]
    def frequency(pos,aa):return c[(c.position==str(pos))&(c.kind=='aa')&(c.value==aa)].iloc[0]
    rows=[]
    for pos in ['42','52','55','57','66']:
        a=trend(pos,'any_contact');b=trend(pos,'partner_count');fr=trend(pos,'partner_fraction');rows.append([pos,pct(a.short_mean)+' → '+pct(a.long_mean),f'{b.short_mean:.2f} → {b.long_mean:.2f}',qval(a.adjusted_q),qval(b.adjusted_q),qval(fr.adjusted_q)])
    trends_table=table(['IMGT position','Any contact: short → long','Partners: short → long','Adjusted q: any contact','Adjusted q: partner count','Adjusted q: fraction'],rows)
    effects=[]
    for row in t[t.positive_supported].itertuples():
        scale=1 if row.outcome=='partner_count'else 100;unit='partners'if scale==1 else'percentage points';effects.append([row.position,row.outcome.replace('_',' '),f'{row.adjusted_effect*scale:+.2f} {unit}',f'{row.adjusted_low*scale:+.2f} to {row.adjusted_high*scale:+.2f}',qval(row.adjusted_q),qval(row.dependence_robust_BY_q)])
    effect_table=table(['Position','Outcome','Adjusted change per +4 residues','95% interval','BH q','BY q'],effects)
    fs=[]
    for pos,aas in [('42','FYV'),('52','FGL'),('55','ACR'),('57','STRN'),('66','YN')]:
        for aa in aas:
            a=frequency(pos,aa);fs.append([pos,aa,BIO[aa],pct(a.short_frequency),pct(a.long_frequency),pct(a.no_contact_frequency),pct(a.contact_frequency)])
    freq_table=table(['Position','AA','Class','Short loop','Long loop','No contact','Contact'],fs)
    scores=pred['framework_class']['scores'];names={'length_species':'Length + species','ancestry':'Length + species + V/J proxies','ancestry_N':'+ first three residues','ancestry_C':'+ last three residues','ancestry_both':'+ both ends','ancestry_pairs':'+ end–end pair features','ancestry_triplets':'+ whole end-triplet categories','outside':'Baseline + all outside positions','outside_stems':'Baseline + outside positions + both ends'};score_table=table(['Features','Held-out AUC','Brier error (lower is better)'],[[names[k],f'{v["auc"]:.3f}',f'{v["brier"]:.4f}']for k,v in scores.items()])
    candidates=[]
    for name in ['N1=A','N1=A & N3=T','N1=N & C1=Y']:
        a=m[m.pattern==name].iloc[0];candidates.append([name,int(a.present_n),pct(a.contacting_rate_present),pct(a.contacting_rate_absent),f'{100*a.adjusted_effect:+.1f} pp ({100*a.adjusted_low:+.1f} to {100*a.adjusted_high:+.1f})',qval(a.adjusted_q)])
    candidate_table=table(['Example motif','Examples with motif','Contacting with motif','Contacting without motif','Adjusted difference (95% interval)','BH q'],candidates)
    gain=pred['framework_class']['comparisons'][0];crosspred=json.loads((RES/'crosspair_prediction.json').read_text());post=pred['internal_FR2_class']['scores'];binary=d[d.framework_class!='mixed'];bothpub=binary.groupby('citation').framework_class.nunique();motifsummary=json.loads((RES/'motif_summary.json').read_text());bp=rep.ancestry-rep.all_ends
    text=f'''# CDR3 ends, contact partners, and length

Analysis completed 23 November 2026. **{len(d):,} unique experimental domains; {len(e):,} nonlocal residue-pair contacts; 107 eligible outside positions.** All available VHH contexts were included, without a hallmark-family restriction.

**The strongest result is a conserved set of contacts at the loop base plus increased contact with a CDR2-facing surface as CDR3 gets longer. Positions 57 and 66 are the most robust length-associated sites. The first and last three CDR3 residues improve prediction of framework-contacting placement, but no exact residue combination is yet established independently of ancestry and study.**

## 1. Why the same positions keep appearing

![Conserved endpoint contacts](conserved-stem-contacts.png)

The first CDR3 residue contacts IMGT 40 in 674/674 domains. The second contacts IMGT 38 in 670/674, and the third contacts IMGT 38 in 665/674. For these three contacts respectively, 99.7%, 94.0%, and 93.1% of the closest atom pairs are backbone–backbone. This provides a direct structural explanation for repeated positions despite substantial variation in amino-acid identity: the common fold keeps these backbones together. Backbone proximity alone does not prove a hydrogen bond.

The last three residues have different roles. The third from last contacts 42 in 60.4% of domains and 55 in 38.6%; the last residue contacts 4 in 92.5%, 2 in 88.4%, and 104 in 87.7%, using observed-site denominators. The second from last has relatively few contacts with the rest of the VHH. Thus the six residues should not be treated as interchangeable end features.

Across the shortest (9–12) and longest (21–26) bins, **9 of the 10 most frequently contacted outside sites are shared**. Contact-frequency ranks across 56 sufficiently observed, ever-contacted positions correlate at Spearman r={mapinfo['site_rank_correlations'][-1]['spearman']:.2f}. These are descriptive conservation measures, not an independently tested discovery of those anchors.

The first three residues contribute roughly 14.1 → 12.8 outside residue-pair contacts between these bins; the last three contribute 4.6 → 7.8; the interior contributes 5.8 → 27.1. Most of the additional contacts therefore arise along the interior while the N-terminal base retains a similar contact count. Different CDR3 residues can reuse the same outside surface.

## 2. What survives controls at 42, 52, 55—and elsewhere

![Contact growth](length-contact-followup.png)

“Short” is 9–16 residues (314 domains), and “long” is 17–26 (360). These pooled short/long values describe the data. The q-values below come from separate continuous-length models controlling study, species and amino-acid V/J ancestry proxies. **Ancestry proxies are not validated germline calls.**

{trends_table}

I screened all 107 positions meeting coverage thresholds, including null positions, and corrected the 321 position × outcome tests together. The full adjusted positive results are:

{effect_table}

The intervals are pointwise 95% intervals; q-values account for the search across tests. A probability effect is a percentage-point difference per four residues, not a relative percentage increase or a guaranteed extrapolation to any length.

- **57, in CDR2:** contact probability and number of partners survive all seven sensitivity analyses. The fraction of CDR3 contacted also increases in the primary model, but that fraction result loses corrected significance at a 4 Å cutoff and after exact-CDR3 deduplication.
- **66, just after CDR2 in framework 3:** the partner-count increase survives all seven sensitivity analyses. Its contact-probability result is less robust, becoming borderline with known publications only or a 4 Å cutoff.
- **52, in framework 2:** contact probability increases in the primary model. The result weakens after controlling the amino acid at 52, restricting to known publications, or restricting to closer ancestry matches. Residue composition contributes to this association.
- **55, in framework 2:** the partner-count increase passes the primary analysis and remains after adjusting for extra disulfides, but is weaker under several stricter checks.
- **42, in framework 2:** contact is nearly saturated already. Its raw partner count increases substantially, but this does not survive the study/ancestry-adjusted search. The current data do not establish an independent length effect at 42.

The more conservative Benjamini–Yekutieli correction, which allows arbitrary dependence among the tested outcomes, retains the increases in **57 contact probability, 57 partner count, and 66 partner count**. Positions 4 and 39 show significant decreases in the fraction of CDR3 contacted, consistent with a stable number of base contacts being diluted as the loop grows.

Sensitivity analyses repeat the full search at 4.0 and 5.0 Å, retain only one structure per exact CDR3, additionally control outside-site amino-acid identity, additionally control extra disulfides, retain known publications only, and retain closer ancestry matches. These reuse the same cohort and are robustness checks rather than independent replication.

## 3. Amino-acid frequencies where contacts are more common

![Amino-acid composition](site-amino-acid-frequencies.png)

The table shows **P(amino acid at this outside position | group)**, not the probability that a sequence will fold. For example, F occupies position 52 in 48.9% of long-loop domains versus 26.2% of short-loop domains. Contact/no-contact columns ask a different question: what occupies that site among domains in which it actually touches CDR3?

{freq_table}

These frequencies are descriptive, before adjustment. The complete table contains every observed amino acid, biochemical class and charge class at every measured outside position, including denominators and P(contact | amino acid). Position 42 has only nine no-contact observations, so its no-contact composition is especially unstable.

Aromatic F/Y, small A/G, polar S/T/N and cysteine all appear; there is no single charge-based explanation. K/R and D/E are grouped separately; histidine is separate because its protonation varies. Glycine, proline and cysteine each have their own category. Unknown identities are explicitly marked rather than assigned a biochemical class.

## 4. Which CDR3 residues are the partners?

The detailed records preserve both the outside IMGT position and the partner's CDR3 IMGT position, amino acid, offsets from each end, structure, citation, closest atoms, distance and charge classes.

| Outside residue | Observed CDR3 partner | Domains | What the contact records show |
|---|---|---:|---|
| F42 | A and Y | 362 and 303 | Common partners, often involving the beginning and third-from-last region; counts include contacts elsewhere too. |
| F52 | Y | 125 | A common partner across CDR3 placements. Full offset distributions are retained. |
| G52 | L | 38 | All closest pairs involve backbone atoms on glycine; 22 are backbone–backbone. This is not a glycine hydrophobic-side-chain interaction. |
| C55 | C | 77 | 78 residue pairs; 72 meet the recorded disulfide criterion. |
| S57 | C | 32 | Every partner cysteine also contacts C55; 29 form the C55 disulfide. |
| Y66 | C | 38 | 31 partner cysteines also contact C55; 30 form the C55 disulfide. |
| Y66 | L | 50 | Another recurring interior partner, showing that the region supports more than cysteine-containing loops. |
| D66 | R | 15 | 13 domains have opposite charged side-chain atoms within 4 Å: putative ionic contacts. |

**The S57–C pairing is largely part of the C55–CDR3 disulfide neighborhood.** Treating it as an independent amino-acid preference would overstate the finding. The 57 length/contact association nonetheless persists after controlling the observed extra-disulfide count.

I also compared pair counts with a within-domain reference that preserves the number of contacts and the available CDR3 amino-acid composition, separately for the first three residues, interior and last three. Examples: interior C55–C is enriched 5.25-fold, G52–L 4.00-fold, and S57–C 3.94-fold relative to that mixing reference. **These are descriptive composition-adjusted lifts, not binding energies, significance tests or proof of novelty.** Position within an interior loop is not exchangeable in a physical sense; geometry and disulfides explain part of these enrichments.

## 5. Which end combinations predict placement?

![Controlled prediction and motif tests](stem-prediction-controls.png)

Primary outcome: at least half of the midpoint ±2 residues touch framework versus none doing so. Mixed cases are excluded, leaving 325 contacting and 174 detached examples. This describes **midpoint framework contact**, an operational proxy for placement; it is not the same as a universal kink-angle or globally folded-back/extended classification.

N1/N2/N3 denote the first three CDR3 residues; C3/C2/C1 denote the third-last, second-last, and last residues respectively.

{score_table}

The baseline includes a quadratic length term, species, V/J proxy categories and reference mismatch counts. Models use fixed regularization, and preprocessing is fitted within each training fold. Test folds hold out linked publication-or-PDB and exact-CDR3 groups. Publication metadata limitations are addressed below.

Adding both ends improves Brier error by **{gain['brier_gain']:.4f}**, with a group-bootstrap 95% interval of **{gain['low']:.4f}–{gain['high']:.4f}**. Across ten different grouped fold assignments, the gain remains {bp.min():.4f}–{bp.max():.4f}. Joining CDR3s that differ by at most one substitution preserves the improvement. Restricting to {int(known.n.iloc[0])} examples with identifiable publications improves AUC from {known.auc.iloc[0]:.3f} to {known.auc.iloc[1]:.3f}. The bootstrap conditions on the fitted held-out predictions; it does not include all model-training uncertainty.

Removing the first residue or the last residue causes the largest errors in the additive end model. Individual residue contributions are correlated and should not be interpreted as mutational effects. An amino acid can carry information through sequence context even when it rarely contacts the outside surface.

**No exact combination is confirmed by the controlled association search.** Here are illustrative raw patterns and their adjusted estimates:

{candidate_table}

These percentages apply only to the contacting/detached subset. None of the {len(m)} eligible end-motif tests passes FDR correction. Only {int((bothpub==2).sum())} publication/PDB groups contain both classes. Requiring matches on study, species, V/J proxies and length bin leaves at most {motifsummary['max_strict_informative_publications']} informative groups for any tested motif. Full six-residue end motifs are sparse: even the most frequent joint pair of triplets has only 16 examples. That limits what can be identified independently of inheritance and study.

I additionally screened **{len(cross):,} end–outside amino-acid combinations**, masking the outside position when assigning ancestry. None survives correction. Adding all {crosspred['interaction_feature_columns']} outside-position × end-position categorical interaction features to the model gives AUC {crosspred['auc']:.3f} and Brier error {crosspred['brier']:.4f}, compared with {scores['outside_stems']['auc']:.3f}/{scores['outside_stems']['brier']:.4f} without those interactions. This broad interaction expansion provides no demonstrated improvement with the present sample size and fixed regularization.

A second contact definition excludes both three-residue ends and tests whether at least two interior CDR3 residues contact FR2 versus none. In {pred['internal_FR2_class']['n']} clear examples, end features improve AUC from {post['ancestry']['auc']:.3f} to {post['ancestry_both']['auc']:.3f}. They improve prediction of continuous loop reach only slightly: mean absolute error changes from 2.01 to 2.00 Å. The strongest end-sequence signal therefore concerns **which surface the loop contacts**, with much smaller demonstrated information about how far it projects.

## 6. Why “darker with length” needs normalization

![Normalized heatmap](normalized-contact-map.png)

The original map asks whether **any** residue in a relative CDR3 bin contacts a site. A 24-residue loop contributes more possible partners per bin than a 12-residue loop. That alone can darken a cell. The revised map also shows the fraction of eligible residues contacting the site, calculated within each domain before averaging.

The conserved base remains visible after normalization. Some apparent growth diminishes, while interior contacts toward CDR2/FR3 remain. The longest loops do not simply darken every site: normalized contact at 42 and 52 declines from the 17–20 to 21–26 bin, and several other curves plateau. Fixed N-terminal and C-terminal offset maps are also exported so users can inspect the base without stretching it onto relative coordinates.

## 7. What the controls establish—and what remains unresolved

This cohort comes from the local SAbDab2 22 November 2026 snapshot. The existing extraction retains experimental X-ray/cryo-EM structures at resolution ≤3 Å, validates sequence/numbering correspondence, requires complete CDR Cα traces, and retains the best-resolution complete instance per exact domain sequence. It is a selected set of experimentally solved domains, not a representative sample of the full sequence database or a comparison of folding successes and failures. A static antigen-bound structure may also reflect binding-induced conformation.

Of 674 domains, **563 have PMID/DOI publication identifiers covering {audit['known_publication_groups']} publications; 111 lack publication identifiers and use 103 PDB groups instead**. One DOI/PMID alias was reconciled before analysis. Unknown-publication entries could share an unrecorded study, so known-publication-only sensitivity is essential. Full-cohort fixed effects use {audit['publication_or_PDB_groups']} publication-or-PDB groups; singleton groups cannot identify within-study effects. Exact-CDR3 deduplication and near-CDR3 holdouts reduce dependence but do not replace donor or clonotype annotations.

Germline adjustment uses existing **alpaca amino-acid references**, with V assignments from framework 1–3 and J assignments from framework 4. CDR3 is excluded. A tested outside position is also excluded from its ancestry assignment. Tied references are retained as groups, with species and mismatch counts included as covariates. The median V-reference distance is eight substitutions. These proxies cannot fully distinguish true germline alleles, engineered scaffolds and somatic mutation, especially across species; FR4 alone cannot remove all inherited J-segment contributions to the CDR3 end. Therefore **“germline-independent” would be too strong a label**.

Contact tests use closest non-hydrogen atoms ≤4.5 Å, excluding residue pairs separated by fewer than four sequence positions. They separately test any contact, partner count and the fraction of eligible CDR3 residues contacted. A linear fixed-effect model removes publication intercepts and adjusts ancestry/species; motif tests additionally adjust a length spline. Publication-clustered uncertainty and small-sample correction are used. Motif inference requires enough exposed and unexposed examples, and supported effects require at least eight varying publication/PDB groups. Exact matched tests expose the severe loss of overlap rather than filling it with model-based assumptions.

**Priority for further work:** validate the 57/66 contact surface in an independently sourced structural cohort with stronger germline/study labels; compare within the same scaffold and length; then test selected residue changes experimentally. The current analysis supports a distributed predictive end-sequence signal and a shared structural contact surface. It does not establish a contact quota required to fold, a novel universal residue-pair recipe, or a causal benefit from adding a contact.

## Literature context

See the [specific novelty assessment](NOVELTY_AUDIT.md) for closer prior work, numbering checks, and the distinction between established mechanisms and potentially new controlled results.

The general relationship among FR2 residues, CDR3 conformation and compactness is already studied, including F42–CDR3 interactions in the [Therapeutic Nanobody Profiler paper](https://www.nature.com/articles/s42003-026-09594-y). The [2026 NbFrame/NbForge preprint](https://doi.org/10.64898/2026.02.13.705647) also examines sequence-encoded placement and noncanonical disulfides. These provide related biological support, not independent validation of the exact 57/66 adjusted coefficients here. Different conformation labels and data splits prevent direct comparison of published classifier scores with this benchmark. No novelty claim is assigned to the observed pairs.

## Files and verification

All five figures are provided as PNG, SVG and PDF. **{verify['passed']} checks passed**, including an independent full-dummy regression and cluster-sandwich comparison, an exact-test comparison with Fisher's test, contact reaggregation, ancestry masking, FDR, frequency denominators, and holdout separation. Input hashes and package versions are saved in [verification.json](verification.json).

- [Complete structural cohort with sequences, PDBs, citations and ancestry proxies](structural_cohort.csv)
- [All outside-position effects, confidence intervals and q-values](position_trends.csv)
- [Coverage and eligibility, including positions not tested](position_eligibility.csv)
- [Every amino-acid, biochemical and charge frequency with denominators](site_composition.csv)
- [Every partner-contact record, compressed CSV with provenance](partner_contact_records.csv.gz)
- [Numbered partner positions](partner_numbered_positions.csv), [offsets from both CDR3 ends](partner_offsets.csv), [biochemistry](partner_biochemistry.csv), and [charge](partner_charge.csv)
- [Composition-adjusted partner lifts](partner_composition_lift.csv) and [shared disulfide neighborhoods](partner_neighbourhoods.json)
- [First/last-three contact positions](stem_contact_positions.csv) and [exact amino-acid partners](stem_partner_amino_acids.csv)
- [All end-motif tests](stem_motifs.csv), [all end–outside motif tests](outside_end_motifs.csv), and [full end-triplet frequencies](end_triplet_combinations.csv)
- [All position sensitivity results](position_sensitivity.csv), [held-out model results](stem_prediction.json), [known-publication-only prediction](known_publication_prediction.csv), and [repeated splits](repeated_stem_prediction.csv)
- [Normalized relative maps](normalized_contact_maps.csv), [fixed end-offset maps](fixed_end_contact_maps.csv), and [contact growth by loop zone](contact_growth_by_zone.csv)

The designer was not changed by this follow-up. Reproduction is available through `analysis/cdr3_support/controlled_run.py` in the project environment; it uses the existing local structure extraction and reference files.
'''
    followup=RES/'disulfide_followup/parent_summary.md'
    if followup.exists():
        text=text.replace('## 3. Amino-acid frequencies where contacts are more common',followup.read_text()+'## 3. Amino-acid frequencies where contacts are more common')
    identity=RES.parent/'site_identity/parent_summary.md'
    if identity.exists():
        text=text.replace('![Amino-acid composition](site-amino-acid-frequencies.png)',identity.read_text())
    (RES/'README.md').write_text(text);print(RES/'README.md')

if __name__=='__main__':run()
