"""Programme-level inference; never count individual graph edges as independent."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import json,itertools,importlib.util,time
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
spec=importlib.util.spec_from_file_location('batch1stats',ROOT/'analysis/germline_batch1/common.py');old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
def bh(x):return stats.false_discovery_control(np.asarray(x,float))if len(x)else np.array([])
def programme_test(values):
    x=np.asarray(values,float);x=x[np.isfinite(x)];g=len(x)
    r={'programmes':g,'effect':float(x.mean())if g else None,'same_sign':int((x>0).sum())if g else 0,'p':1.,'inferential':False}
    if g<2:return r
    se=x.std(ddof=1)/np.sqrt(g);crit=stats.t.ppf(.975,g-1);pt=2*stats.t.sf(abs(x.mean()/se),g-1)if se>1e-10 else (0. if abs(x.mean())>1e-10 else 1.)
    pf=old.score_flip(x)[0]
    r.update(low=float(x.mean()-crit*se),high=float(x.mean()+crit*se),p_t=float(pt),p_flip=float(pf),p=float(max(pt,pf))if g>=5 else 1.,inferential=g>=5,loo_min=float(min((x.sum()-v)/(g-1)for v in x)),loo_max=float(max((x.sum()-v)/(g-1)for v in x)))
    return r

METRICS=['framework_identity','cdr1_identity','cdr2_identity','cdr1_length_match','cdr2_length_match','rest_identical','tetrad_match','cdr1_charge_difference','cdr2_charge_difference']

def summarise(frame,metric,control,mode):
    a='near_'+metric;b=control+'_'+metric
    q=frame[['anchor_programme','partner_programme','component',a,b]].dropna().copy();q['delta']=q[a]-q[b]
    blocks=q.groupby(['anchor_programme','partner_programme','component'],sort=False)[[a,b,'delta']].mean().reset_index()
    if mode=='within':
        pg=blocks.groupby('anchor_programme').agg(near=(a,'mean'),baseline=(b,'mean'),delta=('delta','mean'),components=('component','size'));pg=pg[pg.components>=20]
        result=programme_test(pg.delta)
        result.update(near_mean=float(pg.near.mean())if len(pg)else None,control_mean=float(pg.baseline.mean())if len(pg)else None,components=int(pg.components.sum()),comparisons=len(q))
        return result,pg.reset_index().to_dict('records')
    # Across-programme edges share source nodes. Bootstrap whole programmes,
    # weighting each programme pair by the product of its resampled counts.
    blocks['pair']=['|'.join(sorted([a,b]))for a,b in zip(blocks.anchor_programme,blocks.partner_programme)]
    pair=blocks.groupby('pair').agg(near=(a,'mean'),baseline=(b,'mean'),delta=('delta','mean'),components=('component','size'));pair=pair[pair.components>=10]
    if len(pair)<2:return {'effect':None,'inferential':False,'comparisons':len(q),'p':None},[]
    names=sorted(set('|'.join(pair.index).split('|')));lookup={v:i for i,v in enumerate(names)};ij=np.array([[lookup[v]for v in k.split('|')]for k in pair.index]);rng=np.random.default_rng(20261128)
    effects=[];values=pair.delta.to_numpy()
    for _ in range(4000):
        cnt=np.bincount(rng.integers(0,len(names),len(names)),minlength=len(names));w=cnt[ij[:,0]]*cnt[ij[:,1]]
        if w.sum():effects.append(float(w@values/w.sum()))
    loo=[]
    for k in range(len(names)):
        keep=(ij!=k).all(1)
        if keep.any():loo.append(float(values[keep].mean()))
    return {'effect':float(values.mean()),'low':float(np.quantile(effects,.025)),'high':float(np.quantile(effects,.975)),'near_mean':float(pair.near.mean()),'control_mean':float(pair.baseline.mean()),'programme_pairs':len(pair),'programmes':len(names),'comparisons':len(q),'components':len(blocks),'inferential':False,'p':None,'interval_method':'programme-node bootstrap; descriptive, no independent-edge p value','loo_min':min(loo),'loo_max':max(loo)},pair.reset_index().to_dict('records')

if __name__=='__main__':
    df=pd.read_parquet(D/'pair_features.parquet');rows=[];pgrows=[]
    if (D/'cdr3_alignment_flags.parquet').exists():
        flags=pd.read_parquet(D/'cdr3_alignment_flags.parquet');df=df.merge(flags,on=['node_a','node_b'],how='left',validate='many_to_one')
    variants=[('primary','null'),('provider','provider_null'),('balanced_null','balanced_null'),('without_cevica','null')]
    if 'gap_preferred' in df:variants.append(('no_preferred_cdr3_gaps','null'))
    for variant,control in variants:
        f=df
        if variant=='without_cevica':f=f[(f.anchor_programme!='PRJNA756264')&(f.partner_programme!='PRJNA756264')]
        if variant=='no_preferred_cdr3_gaps':f=f[~f.gap_preferred]
        for (distance,relation),q in f.groupby(['distance','relation']):
            mode='within'if relation==0 else'across'
            log(f'{variant} distance {distance}, {mode}')
            for metric in METRICS:
                r,pg=summarise(q,metric,control,mode);base={'variant':variant,'distance':int(distance),'relation':mode,'metric':metric};rows.append({**base,**r});pgrows.extend({**base,**r}for r in pg)
    for variant,_ in variants:
        selected=[r for r in rows if r['variant']==variant and r['relation']=='within']
        for r,q in zip(selected,bh([r['p']for r in selected])):r['q_within_45']=float(q)
    pd.DataFrame(rows).to_csv(R/'context_associations.csv',index=False);pd.DataFrame(pgrows).to_csv(R/'context_by_programme.csv',index=False)
    (R/'context_associations.json').write_text(json.dumps(rows,indent=2));log('Context inference complete')
