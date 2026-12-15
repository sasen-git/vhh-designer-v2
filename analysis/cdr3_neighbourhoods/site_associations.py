"""Where context conservation is concentrated; exact residue co-change screen."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import json,time
from pathlib import Path
import numpy as np,pandas as pd
from scipy import sparse,stats
from context_statistics import programme_test,bh,old
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
AA='-ACDEFGHIKLMNPQRSTVWY';POS=np.array(list(range(1,105))+list(range(118,129)))
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
def grouped_matrix(groups,values):
    unique,inv=np.unique(groups,return_inverse=True);n=np.bincount(inv);w=sparse.csr_matrix((np.ones(len(inv)),(inv,np.arange(len(inv)))),shape=(len(unique),len(inv)))
    return unique,np.asarray(w@values)/n[:,None]
p=pd.read_parquet(D/'domains.parquet');raw=np.load(D/'raw.npz')['raw'];pairs=pd.read_parquet(D/'pair_features.parquet');results=[]
for distance in range(5):
    q=pairs[(pairs.distance==distance)&pairs.relation.eq(0)&pairs['null'].ge(0)].copy()
    a=q.a.to_numpy();b=q.b.to_numpy();c=q['null'].to_numpy()
    valid=(raw[a][:,POS-1]>0)&(raw[b][:,POS-1]>0)&(raw[c][:,POS-1]>0)
    delta=100*((raw[a][:,POS-1]==raw[b][:,POS-1]).astype(float)-(raw[a][:,POS-1]==raw[c][:,POS-1]).astype(float));delta[~valid]=np.nan
    v=pd.DataFrame(delta,columns=POS);v['programme']=q.anchor_programme.to_numpy();v['component']=q.component.to_numpy()
    block=v.groupby(['programme','component']).mean();counts=block.groupby('programme').count();means=block.groupby('programme').mean()
    for pos in POS:
        pg=means.loc[counts[pos]>=20,pos].dropna();r=programme_test(pg);results.append({'distance':distance,'position':int(pos),'components':int(counts.loc[counts[pos]>=20,pos].sum()),**r})
    log(f'Position conservation, distance {distance}')
for r,z in zip(results,bh([r['p']for r in results])):r['q_position_family']=float(z)
pd.DataFrame(results).to_csv(R/'position_conservation.csv',index=False)

q=pd.read_parquet(D/'substitution_features.parquet');a=q.a.to_numpy();b=q.b.to_numpy();ar=raw[a][:,POS-1];br=raw[b][:,POS-1]
elig=[]
for j,pos in enumerate(POS):
    freq=np.bincount(raw[:,pos-1],minlength=21)/len(raw)
    for code in range(21):
        if .005<=freq[code]<=.995:elig.append((j,int(pos),code))
features=[f'{pos}:{AA[code]}'for _,pos,code in elig]
rr=[];cc=[];vv=[]
for k,(j,pos,code)in enumerate(elig):
    y=(br[:,j]==code).astype(np.int8)-(ar[:,j]==code).astype(np.int8);nz=np.flatnonzero(y);rr.append(nz);cc.append(np.full(len(nz),k));vv.append(y[nz])
Y=sparse.csr_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(len(q),len(elig)))
records=[];examples=[]
for variant,mask in [('primary',np.ones(len(q),bool)),('provider',q.strict_provider.to_numpy())]:
    part=q[mask].copy();ix=np.flatnonzero(mask)
    # Equal weight for each near-CDR3 component within event and programme.
    component_count=part.groupby(['event','programme','component']).component.transform('size').to_numpy()
    event_prog_components=part.groupby(['event','programme']).component.transform('nunique').to_numpy()
    keys=pd.MultiIndex.from_frame(part[['event','programme']]);group,unique=keys.factorize(sort=False)
    weights=1/component_count/event_prog_components
    W=sparse.csr_matrix((weights,(group,np.arange(len(part)))),shape=(len(unique),len(part)))
    M=(W@Y[ix]).toarray();meta=pd.DataFrame(unique.tolist(),columns=['event','programme'])
    counts=part.groupby(['event','programme']).component.nunique()
    meta['backgrounds']=[counts.loc[(x,y)]for x,y in zip(meta.event,meta.programme)]
    tested=0
    for event,g in meta.groupby('event',sort=False):
        g=g[g.backgrounds>=3]
        if len(g)<5 or g.backgrounds.sum()<25:continue
        vals=M[g.index];G=len(vals);means=vals.mean(0);se=vals.std(0,ddof=1)/np.sqrt(G);pt=np.ones(len(elig));nonzero=se>1e-12;pt[nonzero]=2*stats.t.sf(abs(means[nonzero]/se[nonzero]),G-1);pt[(~nonzero)&(abs(means)>1e-12)]=0.
        crit=stats.t.ppf(.975,G-1)
        for k,feature in enumerate(features):
            # The t gate is conservative: failed candidates are retained as p=1
            # in the entire family. Only potentially significant candidates need
            # an expensive exact sign-enumeration sensitivity.
            pf=old.score_flip(vals[:,k])[0]if pt[k]<=.05 else None
            final=max(float(pt[k]),pf)if pf is not None else 1.
            records.append({'variant':variant,'event':event,'position':elig[k][1],'amino_acid':AA[elig[k][2]],'effect_pp':100*float(means[k]),'low_pp':100*float(means[k]-crit*se[k]),'high_pp':100*float(means[k]+crit*se[k]),'programmes':G,'backgrounds':int(g.backgrounds.sum()),'p_t':float(pt[k]),'p_flip':pf,'p':final,'same_sign':int((vals[:,k]*means[k]>0).sum())})
        tested+=1
        if tested%50==0:log(f'{variant}: {tested} exact exchange/site profiles')
    log(f'{variant}: {tested} eligible events × {len(features)} common residue/gap states')
df=pd.DataFrame(records)
for variant in df.variant.unique():
    mask=df.variant==variant;df.loc[mask,'q_exact_residue_family']=bh(df.loc[mask,'p'])
df.to_parquet(D/'exact_residue_associations.parquet',index=False,compression='zstd')
df.sort_values(['q_exact_residue_family','p','p_t']).head(300).to_csv(R/'top_exact_residue_associations.csv',index=False)
summary=df.groupby('variant').agg(tests=('p','size'),passes=('q_exact_residue_family',lambda x:int((x<.05).sum())),minimum_q=('q_exact_residue_family','min'),minimum_p=('p','min')).reset_index()
summary.to_csv(R/'exact_residue_screen_summary.csv',index=False);log(summary.to_string(index=False))
