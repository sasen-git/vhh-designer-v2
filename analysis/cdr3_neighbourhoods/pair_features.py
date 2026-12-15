"""Matched distant-loop controls, insertions-aware CDR1/2 similarity and context."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import json,time
from pathlib import Path
import numpy as np,pandas as pd
from Bio import Align
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
AA='ACDEFGHIKLMNPQRSTVWY';FW=np.array(list(range(1,27))+list(range(39,56))+list(range(66,105))+list(range(118,129)))-1
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
def groupcodes(df,cols):return pd.MultiIndex.from_frame(df[cols].fillna('unknown').astype(str)).factorize(sort=False)[0]
p=pd.read_parquet(D/'domains.parquet');raw=np.load(D/'raw.npz')['raw'];assert np.array_equal(p.id,np.load(D/'raw.npz')['ids'])
dt=np.dtype([('a','<u4'),('b','<u4'),('distance','u1'),('relation','u1'),('penalty2','<i2')]);edges=np.fromfile(D/'selected_pairs.bin',dtype=dt);df=pd.DataFrame(edges)
c3=np.array(p.cdr3.to_numpy(),dtype=f'S{p.cdr3_length.max()}').view('u1').reshape(len(p),-1)
def controls(cols,allowed,validpairs,seed):
    codes=groupcodes(p,cols);order=np.flatnonzero(allowed);order=order[np.argsort(codes[order],kind='stable')];counts=np.bincount(codes[order],minlength=codes.max()+1);starts=np.r_[0,np.cumsum(counts)[:-1]]
    out=np.full(len(df),-1,np.int32);rng=np.random.default_rng(seed)
    todo=np.flatnonzero(validpairs & (counts[codes[df.b.to_numpy()]]>1))
    for attempt in range(32):
        if not len(todo):break
        g=codes[df.b.to_numpy()[todo]];candidate=order[starts[g]+rng.integers(0,counts[g])]
        distance=np.count_nonzero(c3[df.a.to_numpy()[todo]]!=c3[candidate],axis=1)
        good=distance>=5;out[todo[good]]=candidate[good];todo=todo[~good]
    return out
log(f'Matching distant-loop controls to {len(df):,} directed comparisons')
df['null']=controls(['study','V','J','species','cdr3_length'],p.single_programme.to_numpy(),np.ones(len(df),bool),20261128)
bothstrict=p.strict_provider.to_numpy()[df.a]&p.strict_provider.to_numpy()[df.b]
df['null_provider']=controls(['study','V_call','J_call','species','cdr3_length'],(p.single_programme&p.strict_provider).to_numpy(),bothstrict,20261129)
balanced=p[p.single_programme].sort_values('id').drop_duplicates(['study','V','J','species','cdr3_length','node']).index
allowed=np.zeros(len(p),bool);allowed[balanced]=True
df['null_balanced']=controls(['study','V','J','species','cdr3_length'],allowed,np.ones(len(df),bool),20261130)
df['anchor_programme']=p.programme.to_numpy()[df.a];df['partner_programme']=p.programme.to_numpy()[df.b]
df['node_a']=p.node.to_numpy()[df.a];df['node_b']=p.node.to_numpy()[df.b]
df['cdr3_length']=p.cdr3_length.to_numpy()[df.a]
df['same_VJ']=(p.V.to_numpy()[df.a]==p.V.to_numpy()[df.b])&(p.J.to_numpy()[df.a]==p.J.to_numpy()[df.b])
df['same_provider_VJ']=bothstrict&(p.V_call.to_numpy()[df.a]==p.V_call.to_numpy()[df.b])&(p.J_call.to_numpy()[df.a]==p.J_call.to_numpy()[df.b])
df['same_study']=p.study.to_numpy()[df.a]==p.study.to_numpy()[df.b]
# Near-CDR3 components are uncertainty blocks, never advertised as tight buckets.
n_nodes=int(p.node.max())+1;parent=np.arange(n_nodes,dtype=np.int32);ed=np.memmap(D/'panel_edges_r4.bin',dtype=[('a','<u4'),('b','<u4'),('d','u1'),('p','<i2')],mode='r')
def root(i):
    while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
    return i
for e in ed[ed['d']==1]:
    a,b=root(int(e['a'])),root(int(e['b']));parent[max(a,b)]=min(a,b)
components=np.array([root(i)for i in range(n_nodes)],np.int32);np.save(D/'panel_components_r1.npy',components)
df['component']=components[df.node_a.to_numpy()]
align=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
looparrays={x:p[x].to_numpy()for x in ['cdr1','cdr2','framework_aa']}
def features(a,b):
    a=np.asarray(a);b=np.asarray(b);valid=b>=0;safe=np.where(valid,b,0);out={}
    ar=raw[a][:,FW];br=raw[safe][:,FW];known=(ar>0)&(br>0);out['framework_identity']=100*((ar==br)&known).sum(1)/np.maximum(1,known.sum(1));out['framework_gap_difference']=np.count_nonzero((ar==0)!=(br==0),axis=1)
    same=np.ones(len(a),bool)
    for loop in ['cdr1','cdr2']:
        x=looparrays[loop][a];y=looparrays[loop][safe];same&=x==y
        edit=np.array([0. if u==v else -align.score(u,v)for u,v in zip(x,y)],np.float32)
        lengtha=p[loop+'_length'].to_numpy()[a];lengthb=p[loop+'_length'].to_numpy()[safe]
        out[loop+'_identity']=100*(1-edit/np.maximum(lengtha,lengthb));out[loop+'_length_match']=100*(lengtha==lengthb).astype(float)
        out[loop+'_length_difference']=abs(lengtha-lengthb).astype(float)
        out[loop+'_charge_difference']=abs(p[loop+'_charge'].to_numpy()[a]-p[loop+'_charge'].to_numpy()[safe]).astype(float)
        out[loop+'_cys_difference']=abs(p[loop+'_cys'].to_numpy()[a]-p[loop+'_cys'].to_numpy()[safe]).astype(float)
    out['rest_identical']=100*(same&(looparrays['framework_aa'][a]==looparrays['framework_aa'][safe])).astype(float)
    out['tetrad_match']=100*(p.tetrad.to_numpy()[a]==p.tetrad.to_numpy()[safe]).astype(float)
    for k in out:out[k]=np.asarray(out[k],np.float32);out[k][~valid]=np.nan
    return out
log('Aligning CDR1/2 with gaps and measuring framework context')
for label,column in [('near','b'),('null','null'),('provider_null','null_provider'),('balanced_null','null_balanced')]:
    chunks=[]
    for start in range(0,len(df),100000):
        part=df.iloc[start:start+100000];values=features(part.a.to_numpy(),part[column].to_numpy());chunks.append(pd.DataFrame(values));
    f=pd.concat(chunks,ignore_index=True)
    for col in f:df[label+'_'+col]=f[col].to_numpy()
    log(label+' context features complete')
df.to_parquet(D/'pair_features.parquet',index=False,compression='zstd')
audit=df.groupby(['distance','relation']).agg(comparisons=('a','size'),anchors=('a','nunique'),cdr3_anchors=('node_a','nunique'),components=('component','nunique'),programmes=('anchor_programme','nunique'),matched_controls=('null',lambda x:int((x>=0).sum())),provider_controls=('null_provider',lambda x:int((x>=0).sum())))
audit.to_csv(R/'pair_support.csv');log(audit.to_string())
