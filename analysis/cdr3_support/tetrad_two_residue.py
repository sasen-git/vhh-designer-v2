"""Two-AA concentration, with explicit distinction between zeros and small values.

Descriptive follow-up. Pair selection is exploratory and evaluated on the same
data; these frequencies are not independent predictive validation.
"""
import json
import numpy as np
import pandas as pd
import tetrad_site_identity as base

R=base.R/'two_residue';R.mkdir(exist_ok=True)
f=pd.read_csv(base.R/'tetrad_length_amino_acids.csv.gz')
f=f[(f.cohort=='repertoire')&(f.bin_index>=0)]
cells=[];fixed=[]
for (t,pos),d in f.groupby(['tetrad','position']):
    p=d.pivot(index='bin_index',columns='aa',values='equal_study_frequency').reindex(columns=list(base.AA),fill_value=0).fillna(0)
    # Fixed pair maximizes mean mass across observed bins, not sequence count.
    pair=p.mean().nlargest(2).index.tolist();mass=p[pair].sum(axis=1)
    meta=d.groupby('bin_index').agg(n=('denominator','first'),studies=('studies','first'))
    row=dict(tetrad=t,position=pos,bins=len(meta),min_n=int(meta.n.min()),min_studies=int(meta.studies.min()),
             fixed_pair=''.join(pair),first_frequency=p[pair[0]].mean(),second_frequency=p[pair[1]].mean(),
             mean_pair_frequency=mass.mean(),min_pair_frequency=mass.min(),max_pair_frequency=mass.max())
    row['supported_all_bins']=row['bins']==6 and row['min_n']>=100 and row['min_studies']>=5
    fixed.append(row)
    for bi,dd in d.groupby('bin_index'):
        s=dd.sort_values('equal_study_frequency',ascending=False);two=s.head(2)
        cells.append(dict(tetrad=t,position=pos,bin_index=int(bi),bin=base.old.LABELS[bi],n=int(dd.denominator.iloc[0]),
            studies=int(dd.studies.iloc[0]),first=two.aa.iloc[0],first_frequency=two.equal_study_frequency.iloc[0],
            second=two.aa.iloc[1] if len(two)>1 else None,second_frequency=two.equal_study_frequency.iloc[1] if len(two)>1 else 0,
            pair_frequency=two.equal_study_frequency.sum(),pooled_same_pair_frequency=two.frequency.sum(),
            other_frequency=1-two.equal_study_frequency.sum(),observed_aa=len(dd),unobserved_aa=20-len(dd),
            unobserved_letters=''.join(a for a in base.AA if a not in set(dd.aa)),
            aa_below_1pct=int((dd.equal_study_frequency<.01).sum())+20-len(dd)))
cells=pd.DataFrame(cells);cells['supported_cell']=(cells.n>=100)&(cells.studies>=5)
fixed=pd.DataFrame(fixed)
cells.to_csv(R/'all_bin_pairs.csv.gz',index=False)
fixed.to_csv(R/'fixed_pairs_across_lengths.csv.gz',index=False)
supported=cells[cells.supported_cell].sort_values('pair_frequency',ascending=False)
supported.to_csv(R/'supported_bin_pairs.csv',index=False)
fixed[fixed.supported_all_bins].sort_values('mean_pair_frequency',ascending=False).to_csv(R/'supported_fixed_pairs.csv',index=False)
studies=pd.read_csv(base.R/'tetrad_amino_acids_by_study.csv.gz');selected=[];checks=0
for t,pos,bi,pair in [('FARG',55,1,'CA'),('FQRL',57,0,'TS')]:
    d=studies[(studies.cohort=='repertoire')&(studies.tetrad==t)&(studies.position==pos)&(studies.bin_index==bi)]
    counts=d.pivot(index='study',columns='aa',values='n').reindex(columns=list(base.AA),fill_value=0).fillna(0)
    n=d.groupby('study').denominator.first();rate=counts[list(pair)].sum(axis=1)/n
    row=supported[(supported.tetrad==t)&(supported.position==pos)&(supported.bin_index==bi)].iloc[0]
    assert n.sum()==row.n and np.isclose(rate.mean(),row.pair_frequency);checks+=2
    assert (counts.sum(axis=0)==0).sum()==row.unobserved_aa;checks+=1
    for threshold in [1,5,20]:
        keep=n>=threshold
        selected.append(dict(tetrad=t,position=pos,bin=base.old.LABELS[bi],pair=pair,min_rows_per_study=threshold,
            retained_studies=int(keep.sum()),retained_n=int(n[keep].sum()),equal_study_pair_frequency=rate[keep].mean(),
            pooled_pair_frequency=counts.loc[keep,list(pair)].sum().sum()/n[keep].sum(),
            study_min=rate[keep].min(),study_max=rate[keep].max()))
    counts['n']=n;counts['pair_frequency']=rate
    counts.to_csv(R/f'{t}_site{pos}_bin{bi}_study_counts.csv')
pd.DataFrame(selected).to_csv(R/'candidate_study_size_sensitivity.csv',index=False)
meta={'sites':base.SITES,'length_bins':base.old.LABELS,'supported_cells':len(supported),
 'cells_with_top_two_at_least_90pct':int((supported.pair_frequency>=.9).sum()),
 'supported_tetrad_position_combinations':int(fixed.supported_all_bins.sum()),
 'supported_fixed_pairs_at_least_90pct_in_every_bin':int((fixed.supported_all_bins&(fixed.min_pair_frequency>=.9)).sum()),
 'verification_checks_passed':checks,
 'cautions':['Equal-study weighting within each cell; equal bin weights for fixed-pair summaries.',
 'Pairs selected from these data; no independent validation or adjustment for germline.',
 'Zero means unobserved in this sample, not biologically excluded.',
 'Individual-bin search covers 726 supported cells: the top result is exploratory and subject to selection bias.',
 'Different pairs in each bin are not equivalent to one fixed two-AA rule across lengths.']}
(R/'methods.json').write_text(json.dumps(meta,indent=2)+'\n')
print(json.dumps(meta,indent=2))
