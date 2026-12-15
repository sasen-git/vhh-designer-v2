"""Exact-length maps and fixed-length-mix distance curves."""
import numpy as np,pandas as pd
from pathlib import Path
from context_statistics import programme_test,bh
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
p=pd.read_parquet(D/'pair_features.parquet');metrics=['framework_identity','cdr1_identity','cdr2_identity','cdr1_length_match','cdr2_length_match']
q=p[p.relation.eq(0)&p['null'].ge(0)].copy();cols=[]
for metric in metrics:q['delta_'+metric]=q['near_'+metric]-q['null_'+metric];cols+=['near_'+metric,'null_'+metric,'delta_'+metric]
blocks=q.groupby(['anchor_programme','cdr3_length','distance','component'])[cols].mean().reset_index()
cell=blocks.groupby(['anchor_programme','cdr3_length','distance'])[cols].mean();counts=blocks.groupby(['anchor_programme','cdr3_length','distance']).size();cell['components']=counts
cell.reset_index().to_csv(R/'context_by_exact_length_and_programme.csv',index=False)
supported=cell[cell.components>=20].reset_index();number=supported.groupby(['anchor_programme','cdr3_length']).distance.nunique();allowed=set(number[number==5].index)
supported=supported[[tuple(v)in allowed for v in supported[['anchor_programme','cdr3_length']].to_numpy()]]
standard=supported.groupby(['anchor_programme','distance'])[cols].mean().reset_index();result=[]
for d,g in standard.groupby('distance'):
 for metric in metrics:result.append({'distance':int(d),'metric':metric,'near_mean':g['near_'+metric].mean(),'control_mean':g['null_'+metric].mean(),'common_programme_length_cells':len(allowed),**programme_test(g['delta_'+metric])})
for r,z in zip(result,bh([r['p']for r in result])):r['q_standardised_25']=float(z)
pd.DataFrame(result).to_csv(R/'length_standardised_context.csv',index=False)
allcells=cell[cell.components>=20].reset_index().groupby(['cdr3_length','distance'])[cols].mean().reset_index();allcells.to_csv(R/'context_by_exact_length.csv',index=False)
print('Fixed length mix:',len(allowed),'programme × exact length cells;',standard.anchor_programme.nunique(),'programmes')
