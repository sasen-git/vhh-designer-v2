"""Grouped prediction benchmark. All fitting and subset searches stay inside folds."""
import os
os.environ.setdefault('OMP_NUM_THREADS','4')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import argparse, collections, hashlib, json, time
from pathlib import Path
import joblib
import numpy as np
import pandas as pd
from scipy import sparse, linalg
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.compose import ColumnTransformer
from sklearn.pipeline import make_pipeline
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from threadpoolctl import threadpool_limits
from prepare import HERE,OUT,HALL,VERNIER,FW,CDR12,POS,log

RESULTS=HERE/'results'

def weights(g):
    _,inv,n=np.unique(g,return_inverse=True,return_counts=True)
    return len(g)/(len(n)*n[inv])

def split_groups(g, nfold=5):
    names,counts=np.unique(g,return_counts=True);sizes=np.zeros(nfold,int);mapping={}
    for name,n in sorted(zip(names,counts),key=lambda z:(-z[1],hashlib.sha256(z[0].encode()).hexdigest())):
        fold=int(sizes.argmin());mapping[str(name)]=fold;sizes[fold]+=n
    return np.array([mapping[str(v)] for v in g]),mapping

def features(names):
    ix={name:i for i,name in enumerate(names)}
    p=lambda ps:[ix[f'IMGT{x}'] for x in ps]
    props=[i for i,n in enumerate(names) if n.startswith('CDR')]
    refs=[i for i,n in enumerate(names) if n.startswith(('V_','J_'))]
    return {'tetrad':p(HALL),'vernier':p(VERNIER),'tetrad_vernier':p(sorted(set(HALL+VERNIER))),
            'framework':p(FW),'cdr12':p(CDR12)+props,'all_residues':p(POS),
            'all_features':p(POS)+props,'framework_no_fr4':p([x for x in FW if x<118]),
            'ancestry':refs,'ancestry_all':p(POS)+props+refs,
            'all_no_fr4':p([x for x in POS if x<118])+props,
            'cdr12_lengths':[ix['CDR1_length'],ix['CDR2_length']]}

def make_model(kind,cats):
    if kind=='boost':
        return HistGradientBoostingRegressor(categorical_features=np.array(cats),max_iter=220,
            max_leaf_nodes=15,learning_rate=.065,min_samples_leaf=80,l2_regularization=25,
            early_stopping=False,random_state=20261123)
    ct=ColumnTransformer([('cat',OneHotEncoder(handle_unknown='ignore'),np.flatnonzero(cats)),
                         ('num',StandardScaler(),np.flatnonzero(~np.array(cats)))],sparse_threshold=1)
    return make_pipeline(ct,Ridge(alpha=100,solver='lsqr',tol=1e-5))

def fit_model(kind,x,y,g,cats):
    m=make_model(kind,cats);kw={'sample_weight':weights(g)} if kind=='boost' else {'ridge__sample_weight':weights(g)}
    with threadpool_limits(limits=4):m.fit(x,y,**kw)
    return m

def metrics(y,p):
    return dict(n=len(y),mae=float(mean_absolute_error(y,p)),rmse=float(mean_squared_error(y,p)**.5),
                r2=float(r2_score(y,p)),within2=float(np.mean(abs(y-p)<=2)),
                within2_rounded=float(np.mean(abs(y-np.rint(p))<=2)),bias=float(np.mean(p-y)))

def evaluate(y,p,g):
    rows={str(s):metrics(y[g==s],p[g==s]) for s in np.unique(g)}
    macro={k:float(np.mean([r[k] for r in rows.values()])) for k in ['mae','rmse','r2','within2','within2_rounded','bias']}
    return {'macro':macro,'pooled':metrics(y,p),'programmes':rows}

def data():
    d=np.load(OUT/'features.npz',allow_pickle=False);primary=d['primary'].copy()
    counts=collections.Counter(d['programme'][primary]);main=np.array([counts[g]>=1000 for g in d['programme']]) & primary
    ix=np.flatnonzero(main)
    return d,ix

def base_run():
    d,ix=data();x=d['X'][ix];y=d['y'][ix].astype(float);g=d['programme'][ix];names=d['names'].tolist();cats=d['categorical'];sets=features(names)
    folds,mapping=split_groups(g);models=OUT/'models';models.mkdir(exist_ok=True)
    (RESULTS/'splits.json').write_text(json.dumps({'mapping':mapping,'sample_n':len(ix),'programmes':dict(collections.Counter(g)),'small_study_challenge_n':int(d['primary'].sum()-len(ix))},indent=2))
    np.savez_compressed(OUT/'evaluation_rows.npz',row_index=ix,fold=folds,y=y,programme=g)
    for f in range(5):
        tr=folds!=f;te=folds==f;wg=weights(g[tr]);mean=np.average(y[tr],weights=wg)
        order=np.argsort(y[tr]);median=y[tr][order][np.searchsorted(np.cumsum(wg[order]),wg.sum()/2)]
        baseline=OUT/f'fold{f}_baseline.npz'
        if not baseline.exists():np.savez_compressed(baseline,row_index=ix[te],mean=np.full(te.sum(),mean),median=np.full(te.sum(),median))
        for name,cols in sets.items():
            kinds=['boost','linear'] if name in ['tetrad','vernier','tetrad_vernier','framework','cdr12','all_residues','all_features','ancestry'] else ['boost']
            for kind in kinds:
                key=name+'__'+kind;dest=OUT/f'fold{f}_{key}.npz'
                if dest.exists():continue
                t=time.time();m=fit_model(kind,x[tr][:,cols],y[tr],g[tr],cats[cols])
                with threadpool_limits(limits=4):p=m.predict(x[te][:,cols])
                np.savez_compressed(dest,row_index=ix[te],prediction=p.astype(np.float32));joblib.dump(m,models/f'fold{f}_{key}.joblib',compress=3)
                log(f'fold {f} {key}: {time.time()-t:.1f}s, macro MAE {evaluate(y[te],p,g[te])["macro"]["mae"]:.4f}')
    collect()

def collect():
    d,ix=data();y=d['y'][ix].astype(float);g=d['programme'][ix];index={int(row):i for i,row in enumerate(ix)}
    keys=sorted({p.stem.split('_',1)[1] for p in OUT.glob('fold*_*.npz') if not p.name.endswith('_baseline.npz')})
    predictions={};report={}
    for key in keys+['mean','median']:
        p=np.full(len(ix),np.nan)
        for f in range(5):
            path=OUT/f'fold{f}_{"baseline" if key in ["mean","median"] else key}.npz'
            if not path.exists():continue
            r=np.load(path);loc=np.array([index[int(v)] for v in r['row_index']]);p[loc]=r[key if key in ['mean','median'] else 'prediction']
        if np.isfinite(p).all():report[key]=evaluate(y,p,g);predictions[key]=p.astype(np.float32)
    if 'median' not in report:
        log('Baseline folds still running; final collection deferred')
        return
    np.savez_compressed(OUT/'oof_predictions.npz',**predictions)
    # Programme, not row, bootstrap; paired differences use the same draws.
    rng=np.random.default_rng(20261123);ng=len(np.unique(g));draw=rng.integers(ng,size=(10000,ng))
    base=np.array([report['median']['programmes'][s]['mae'] for s in sorted(report['median']['programmes'])])
    for key,r in report.items():
        vals=np.array([r['programmes'][s]['mae'] for s in sorted(r['programmes'])]);boot=vals[draw].mean(1);delta=(base-vals)[draw].mean(1)
        r['macro']['mae_bootstrap_interval']=np.quantile(boot,[.025,.975]).tolist();r['macro']['mae_gain_vs_median_interval']=np.quantile(delta,[.025,.975]).tolist()
        r['macro']['mae_gain_vs_median']=float(np.mean(base-vals))
    (RESULTS/'benchmark.json').write_text(json.dumps(report,indent=2));log('Collected '+str(len(report))+' complete benchmarks')

def univariate_rank(x,y,g):
    folds,_=split_groups(g,3);nfeat=x.shape[1];scores=np.zeros(nfeat);pred=np.empty(len(y));baseline=0.
    for f in range(3):
        tr=folds!=f;va=~tr;w=weights(g[tr]);wv=weights(g[va]);mu=np.average(y[tr],weights=w)
        baseline+=np.average((y[va]-mu)**2,weights=wv)/3
        for j in range(nfeat):
            cnt=np.bincount(x[tr,j],weights=w,minlength=21);s=np.bincount(x[tr,j],weights=w*y[tr],minlength=21)
            means=(s+50*mu)/(cnt+50);pred[va]=means[x[va,j]]
            scores[j]+=np.average((y[va]-pred[va])**2,weights=wv)/3
    return scores,baseline

def greedy_subset(x,y,g,shortlist,steps=8):
    """Inner-group CV ridge search using sufficient statistics; no outer outcomes."""
    folds,_=split_groups(g,3);q=len(shortlist);z=x[:,shortlist].astype(int)
    rr=np.repeat(np.arange(len(y)),q);cc=(z+21*np.arange(q)).ravel()
    Z=sparse.csr_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(y),q*21))
    cache=[]
    for f in range(3):
        tr=folds!=f;va=~tr;w=weights(g[tr]);wv=weights(g[va]);mu=np.average(y[tr],weights=w)
        zt=Z[tr];zv=Z[va];yt=y[tr]-mu;yv=y[va]-mu
        A=(zt.T@zt.multiply(w[:,None])).toarray();b=np.asarray(zt.T@(w*yt)).ravel()
        V=(zv.T@zv.multiply(wv[:,None])).toarray();v=np.asarray(zv.T@(wv*yv)).ravel();c=np.sum(wv*yv*yv)
        cache.append((A,b,V,v,c,wv.sum()))
    selected=[];path=[]
    for step in range(min(steps,q)):
        choices=[]
        for j in range(q):
            if j in selected:continue
            cols=np.concatenate([np.arange(k*21,(k+1)*21) for k in selected+[j]])
            score=0
            for A,b,V,v,c,n in cache:
                a=A[np.ix_(cols,cols)]+100*np.eye(len(cols));beta=linalg.solve(a,b[cols],assume_a='pos',check_finite=False)
                score+=(c-2*beta@v[cols]+beta@V[np.ix_(cols,cols)]@beta)/n/3
            choices.append((float(score),j))
        score,j=min(choices);selected.append(j);path.append({'positions':[int(POS[shortlist[k]]) for k in selected],'inner_rmse':score**.5})
    return [shortlist[j] for j in selected],path

def sparse_run():
    d,ix=data();x=d['X'][ix];y=d['y'][ix].astype(float);g=d['programme'][ix];cats=d['categorical'];folds,mapping=split_groups(g)
    searches={}
    for f in range(5):
        tr=folds!=f;te=~tr;record=RESULTS/f'search_fold{f}.json'
        if record.exists():
            r=json.loads(record.read_text());selected=[POS.index(p) for p in r['selected']]
        else:
            t=time.time()
            with threadpool_limits(limits=1):
                score,base=univariate_rank(x[tr,:len(POS)].astype(int),y[tr],g[tr]);shortlist=np.argsort(score)[:32].tolist()
                selected,path=greedy_subset(x[tr,:len(POS)].astype(int),y[tr],g[tr],shortlist)
            r={'selected':[POS[j] for j in selected],'path':path,'single_position_ranking':[{'position':POS[j],'inner_rmse':float(score[j]**.5),'mse_gain':float(base-score[j])} for j in np.argsort(score)],'seconds':time.time()-t}
            record.write_text(json.dumps(r,indent=2));log(f'Nested search fold {f}: {r["selected"]}, {time.time()-t:.1f}s')
        searches[str(f)]=r
        for k in [1,2,4,8]:
            cols=selected[:k]
            for kind in ['linear','boost']:
                key=f'sparse{k}__{kind}';dest=OUT/f'fold{f}_{key}.npz'
                if dest.exists():continue
                t=time.time();m=fit_model(kind,x[tr][:,cols],y[tr],g[tr],cats[cols])
                with threadpool_limits(limits=4):p=m.predict(x[te][:,cols])
                np.savez_compressed(dest,row_index=ix[te],prediction=p.astype(np.float32));joblib.dump(m,OUT/'models'/f'fold{f}_{key}.joblib',compress=3)
                log(f'fold {f} {key}: {time.time()-t:.1f}s MAE {evaluate(y[te],p,g[te])["macro"]["mae"]:.4f}')
    (RESULTS/'sparse_search.json').write_text(json.dumps(searches,indent=2));collect()

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['base','sparse','collect']);args=p.parse_args()
    (OUT/f'{args.mode}.pid').write_text(str(os.getpid()))
    {'base':base_run,'sparse':sparse_run,'collect':collect}[args.mode]()
