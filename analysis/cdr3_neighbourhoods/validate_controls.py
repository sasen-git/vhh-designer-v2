"""Independent null audit, random-vs-random control, and restricted sensitivities."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import json
from pathlib import Path
import numpy as np,pandas as pd
from Bio import Align
from context_statistics import summarise,bh,METRICS
ROOT=Path(__file__).resolve().parents[2]; D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
p=pd.read_parquet(D/'domains.parquet'); q=pd.read_parquet(D/'pair_features.parquet'); raw=np.load(D/'raw.npz')['raw']
c3=np.array(p.cdr3.to_numpy(),dtype=f'S{p.cdr3_length.max()}').view('u1').reshape(len(p),-1)
audit={}
for column,cols in [('null',['study','V','J','species','cdr3_length']),('null_balanced',['study','V','J','species','cdr3_length']),('null_provider',['study','V_call','J_call','species','cdr3_length'])]:
    z=q[q[column]>=0]; a=z.a.to_numpy();b=z.b.to_numpy();c=z[column].to_numpy()
    for col in cols:assert np.array_equal(p[col].fillna('unknown').to_numpy()[b],p[col].fillna('unknown').to_numpy()[c]),(column,col)
    assert (np.count_nonzero(c3[a]!=c3[c],axis=1)>=5).all()
    assert (p.cdr3_length.to_numpy()[a]==p.cdr3_length.to_numpy()[b]).all()
    if column=='null_provider':assert p.strict_provider.to_numpy()[c].all()
    audit[column]={'comparisons_checked':len(z),'all_matching_covariates_agree':True,'all_controls_at_least_five_differences':True}
assert (np.count_nonzero(c3[q.a]!=c3[q.b],axis=1)==q.distance).all()
audit['all_selected_hamming_distances_verified']=len(q)

# A separately seeded negative control uses two independent distant targets
# from exactly the same matching stratum. Choose anchors without outcome data.
z=q[(q.distance==1)&q.relation.eq(0)&q['null'].ge(0)].groupby('anchor_programme',group_keys=False).sample(frac=1,random_state=614).groupby('anchor_programme',group_keys=False).head(5000).copy().reset_index(drop=True)
codes=pd.MultiIndex.from_frame(p[['study','V','J','species','cdr3_length']].fillna('unknown')).factorize()[0]
order=np.flatnonzero(p.single_programme);order=order[np.argsort(codes[order],kind='stable')];count=np.bincount(codes[order],minlength=codes.max()+1);start=np.r_[0,count.cumsum()[:-1]]
rng=np.random.default_rng(486312);candidate=np.full(len(z),-1,np.int32);todo=np.arange(len(z));a=z.a.to_numpy()
for _ in range(32):
    if not len(todo):break
    g=codes[z.b.to_numpy()[todo]];v=order[start[g]+rng.integers(0,count[g])];ok=np.count_nonzero(c3[a[todo]]!=c3[v],axis=1)>=5;candidate[todo[ok]]=v[ok];todo=todo[~ok]
keep=candidate>=0;z=z[keep].copy();a=a[keep];b=candidate[keep];c=z['null'].to_numpy()
FW=np.array(list(range(1,27))+list(range(39,56))+list(range(66,105))+list(range(118,129)))-1
align=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
metrics=['framework_identity','cdr1_identity','cdr2_identity','cdr1_length_match','cdr2_length_match']
for label,target in [('near',b),('null',c)]:
    x=raw[a][:,FW];y=raw[target][:,FW];known=(x>0)&(y>0);z[label+'_framework_identity']=100*((x==y)&known).sum(1)/known.sum(1)
    for loop in ['cdr1','cdr2']:
        x=p[loop].to_numpy()[a];y=p[loop].to_numpy()[target]
        z[label+'_'+loop+'_identity']=[100*(1+align.score(s,t)/max(len(s),len(t))) for s,t in zip(x,y)]
        z[label+'_'+loop+'_length_match']=100*(p[loop+'_length'].to_numpy()[a]==p[loop+'_length'].to_numpy()[target])
res=[]
for metric in metrics:
    r,_=summarise(z,metric,'null','within');res.append({'metric':metric,**r})
for r,fdr in zip(res,bh([r['p']for r in res])):r['q_negative_control_5']=float(fdr)
pd.DataFrame(res).to_csv(R/'negative_controls.csv',index=False)
audit['negative_control_comparisons']=len(z)
(R/'control_verification.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2),flush=True)

# Extra restrictions test whether the signal survives same ancestral labels
# and matching tetrads; matching controls themselves stay unchanged.
res=[]
tetrad=p.tetrad.to_numpy()
valid_null=q['null'].ge(0)
null_tetrad=tetrad[np.maximum(q['null'].to_numpy(),0)]
variants=[('same_ancestry_and_study',q.same_VJ&q.same_study),('same_ancestry_study_tetrad',q.same_VJ&q.same_study&valid_null&(tetrad[q.a]==tetrad[q.b])&(null_tetrad==tetrad[q.b]))]
all_lengths=q.same_VJ&q.same_study&valid_null
for loop in ['cdr1','cdr2']:
    lengths=p[loop+'_length'].to_numpy();all_lengths&=(lengths[q.a]==lengths[q.b])&(lengths[q.a]==lengths[np.maximum(q['null'],0)])
variants.append(('same_ancestry_study_all_cdr_lengths',all_lengths))
for variant,mask in variants:
    for distance,g in q[mask&q.relation.eq(0)].groupby('distance'):
        for metric in METRICS:
            r,_=summarise(g,metric,'null','within');res.append({'variant':variant,'distance':int(distance),'metric':metric,**r})
    rr=[r for r in res if r['variant']==variant]
    for r,fdr in zip(rr,bh([r['p']for r in rr])):r['q_restricted_45']=float(fdr)
pd.DataFrame(res).to_csv(R/'restricted_context_associations.csv',index=False)
print(pd.DataFrame(res).query('distance == 1').to_string(index=False),flush=True)
