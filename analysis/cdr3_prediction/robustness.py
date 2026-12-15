"""Stricter CDR3 redundancy sensitivity and deliberately non-independent split comparison."""
import os
os.environ.setdefault('OMP_NUM_THREADS','4')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import argparse,collections,json,time
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from model import data,features,fit_model,evaluate,weights,split_groups,metrics
from prepare import HERE,OUT,POS,log

def near_prepare():
    path=OUT/'near_representatives.npz'
    if path.exists():return
    d=np.load(OUT/'features.npz');ix=np.flatnonzero(d['primary']);p=pd.read_parquet(OUT/'provenance.parquet').iloc[ix]
    strings=p.cdr3.to_numpy();lens=np.array([len(s) for s in strings]);parent=np.arange(len(ix));size=np.ones(len(ix),int)
    def root(i):
        while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
        return i
    def union(a,b):
        a,b=root(a),root(b)
        if a!=b:
            if size[a]<size[b]:a,b=b,a
            parent[b]=a;size[a]+=size[b]
    edges=0
    for L in np.unique(lens):
        loc=np.flatnonzero(lens==L);chars=np.array(strings[loc],dtype=f'S{L}').view('S1').reshape(len(loc),L)
        if L==1:
            for i in loc[1:]:union(int(loc[0]),int(i));edges+=1
        else:
            for pos in range(L):
                key=np.ascontiguousarray(chars[:,np.arange(L)!=pos]).view(f'V{L-1}').ravel()
                _,first,inv,counts=np.unique(key,return_index=True,return_inverse=True,return_counts=True)
                dup=np.flatnonzero(counts[inv]>1)
                for i in dup:
                    j=first[inv[i]]
                    if i!=j:union(int(loc[i]),int(loc[j]));edges+=1
        log(f'Near-CDR3 graph: length {L}, {len(loc):,} representatives')
    groups=np.array([root(i) for i in range(len(ix))]);pg=d['programme'][ix];sid=d['sequence_id'][ix]
    f=pd.DataFrame({'component':groups,'programme':pg,'sid':sid,'row':ix})
    shared=f.groupby('component').programme.nunique();shared=set(shared[shared>1].index)
    reps=f[~f.component.isin(shared)].sort_values('sid').drop_duplicates('component')
    keep=np.zeros(len(d['y']),bool);keep[reps.row.to_numpy()]=True
    np.savez_compressed(path,keep=keep,primary_row_index=ix,component=groups)
    audit={'primary_n':len(ix),'components':int(len(set(groups))),'cross_programme_components_excluded':len(shared),
           'retained_n':int(keep.sum()),'per_programme':dict(collections.Counter(d['programme'][keep])),
           'largest_component':int(f.groupby('component').size().max()),
           'definition':'Equal-length CDR3 amino-acid connected components with edges at <=1 substitution, in the study-balanced sample. Exclude cross-programme components; one minimum-SHA256 full domain per remaining component. Not true clonotyping.'}
    (HERE/'results/near_audit.json').write_text(json.dumps(audit,indent=2));log(json.dumps(audit))

def near_run():
    near_prepare();d,ix=data();keep=np.load(OUT/'near_representatives.npz')['keep'][ix];ix=ix[keep]
    x=d['X'][ix];y=d['y'][ix].astype(float);g=d['programme'][ix];cats=d['categorical'];sets=features(d['names'].tolist())
    mapping=json.loads((HERE/'results/splits.json').read_text())['mapping'];folds=np.array([mapping[str(s)] for s in g])
    output={}
    for name in ['tetrad','tetrad_vernier','framework','all_features','ancestry','all_no_fr4']:
        cols=sets[name];p=np.full(len(ix),np.nan)
        for f in range(5):
            tr=folds!=f;te=~tr;dest=OUT/f'near_fold{f}_{name}.npz'
            if dest.exists():pred=np.load(dest)['prediction']
            else:
                t=time.time();m=fit_model('boost',x[tr][:,cols],y[tr],g[tr],cats[cols])
                with threadpool_limits(limits=4):pred=m.predict(x[te][:,cols])
                np.savez_compressed(dest,prediction=pred.astype(np.float32),row_index=ix[te]);log(f'Near sensitivity {name} fold {f}: {time.time()-t:.1f}s')
            p[te]=pred
        output[name]=evaluate(y,p,g)
        (HERE/'results/near_benchmark.json').write_text(json.dumps(output,indent=2))
    p=np.full(len(ix),np.nan)
    for f in range(5):
        tr=folds!=f;w=weights(g[tr]);order=np.argsort(y[tr]);med=y[tr][order][np.searchsorted(np.cumsum(w[order]),w.sum()/2)];p[~tr]=med
    output['median']=evaluate(y,p,g);(HERE/'results/near_benchmark.json').write_text(json.dumps(output,indent=2))

def random_run():
    d,ix=data();x=d['X'][ix];y=d['y'][ix].astype(float);g=d['programme'][ix];cats=d['categorical'];sets=features(d['names'].tolist())
    rng=np.random.default_rng(20261123);te=rng.random(len(ix))<.2;tr=~te;out={}
    for name in ['tetrad_vernier','all_features']:
        cols=sets[name];t=time.time();m=fit_model('boost',x[tr][:,cols],y[tr],g[tr],cats[cols])
        with threadpool_limits(limits=4):p=m.predict(x[te][:,cols])
        out[name]=evaluate(y[te],p,g[te]);log(f'Random split comparison {name}: {time.time()-t:.1f}s')
    (HERE/'results/random_split.json').write_text(json.dumps(out,indent=2))

def without_cevica():
    # Triggered by the poor held-out CeVICA result and verified project metadata.
    # Keep the original all-study analysis; this is an explicitly exploratory sensitivity.
    d,ix=data();ix=ix[d['programme'][ix]!='PRJNA756264'];x=d['X'][ix];y=d['y'][ix].astype(float);g=d['programme'][ix]
    mapping=json.loads((HERE/'results/splits.json').read_text())['mapping'];folds=np.array([mapping[str(s)] for s in g]);cols=features(d['names'].tolist())['all_features'];pred=np.zeros(len(ix))
    for f in range(5):
        tr=folds!=f;te=~tr;dest=OUT/f'without_cevica_fold{f}.npz'
        if dest.exists():p=np.load(dest)['prediction']
        else:
            m=fit_model('boost',x[tr][:,cols],y[tr],g[tr],d['categorical'][cols])
            with threadpool_limits(limits=4):p=m.predict(x[te][:,cols])
            np.savez_compressed(dest,row_index=ix[te],prediction=p.astype(np.float32))
        pred[te]=p;log(f'CeVICA-excluded sensitivity fold {f}')
    result=evaluate(y,pred,g);result['excluded']='PRJNA756264, verified synthetic CeVICA library; excluded from both training and evaluation, other folds unchanged.'
    result['source']='https://www.ncbi.nlm.nih.gov/bioproject/756264';result['selection']='Exploratory follow-up after inspecting study-level errors; does not replace the all-VHH benchmark.'
    (HERE/'results/without_cevica.json').write_text(json.dumps(result,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['prepare','near','random','without_cevica']);a=p.parse_args()
    (OUT/f'robustness_{a.mode}.pid').write_text(str(os.getpid()))
    {'prepare':near_prepare,'near':near_run,'random':random_run,'without_cevica':without_cevica}[a.mode]()
