"""Nested pair search and exploratory, target-masked ancestry diagnostics."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import collections,itertools,json,time
import numpy as np
import pandas as pd
from scipy.linalg import solve
from threadpoolctl import threadpool_limits
from model import data,weights,split_groups,evaluate,fit_model,collect
from prepare import HERE,OUT,POS,FW,HALL,AA,log

def pair_fit(n,sy):
    n=n.reshape(21,21);sy=sy.reshape(21,21)
    A=np.zeros((43,43));b=np.r_[sy.sum(),sy.sum(1),sy.sum(0)]
    A[0,0]=n.sum();A[0,1:22]=A[1:22,0]=n.sum(1);A[0,22:]=A[22:,0]=n.sum(0)
    A[1:22,1:22]=np.diag(n.sum(1));A[22:,22:]=np.diag(n.sum(0));A[1:22,22:]=n;A[22:,1:22]=n.T
    A+=np.diag([0]+[100]*42);beta=solve(A,b,assume_a='pos',check_finite=False)
    additive=beta[0]+beta[1:22,None]+beta[None,22:]
    joint=additive+(sy-n*additive)/(n+100)
    return additive.ravel(),joint.ravel()

def pairs():
    d,ix=data();x=d['X'][ix,:len(POS)].astype(int);y=d['y'][ix].astype(float);g=d['programme'][ix]
    outer,_=split_groups(g);records={}
    for f in range(5):
        path=HERE/'results'/f'pair_fold{f}.json'
        if path.exists():records[str(f)]=json.loads(path.read_text());continue
        tr=outer!=f;te=~tr;inner,_=split_groups(g[tr],3);z=x[tr];yt=y[tr];gt=g[tr]
        rankings=json.loads((HERE/'results'/f'search_fold{f}.json').read_text())['single_position_ranking'][:16]
        candidates=list(itertools.combinations([POS.index(r['position']) for r in rankings],2));scores=[];t=time.time()
        with threadpool_limits(limits=1):
            for a,b in candidates:
                k=z[:,a]*21+z[:,b];errors=[];add_errors=[]
                for h in range(3):
                    train=inner!=h;val=~train;w=weights(gt[train]);wv=weights(gt[val])
                    n=np.bincount(k[train],weights=w,minlength=441);sy=np.bincount(k[train],weights=w*yt[train],minlength=441)
                    add,joint=pair_fit(n,sy)
                    errors.append(np.average((yt[val]-joint[k[val]])**2,weights=wv));add_errors.append(np.average((yt[val]-add[k[val]])**2,weights=wv))
                scores.append({'positions':[POS[a],POS[b]],'inner_mse':float(np.mean(errors)),'inner_additive_mse':float(np.mean(add_errors))})
        scores.sort(key=lambda r:r['inner_mse']);best=scores[0];cols=[POS.index(p) for p in best['positions']]
        w=weights(g[tr]);k=x[tr,cols[0]]*21+x[tr,cols[1]];n=np.bincount(k,weights=w,minlength=441);sy=np.bincount(k,weights=w*y[tr],minlength=441)
        add,joint=pair_fit(n,sy);kt=x[te,cols[0]]*21+x[te,cols[1]]
        for label,pred in [('pair_additive',add[kt]),('pair_joint',joint[kt])]:np.savez_compressed(OUT/f'fold{f}_{label}.npz',row_index=ix[te],prediction=pred.astype(np.float32))
        m=fit_model('boost',x[tr][:,cols],y[tr],g[tr],[True,True]);pred=m.predict(x[te][:,cols]);np.savez_compressed(OUT/f'fold{f}_pair__boost.npz',row_index=ix[te],prediction=pred.astype(np.float32))
        record={'selected':best,'candidates':scores,'candidate_count':len(scores),'seconds':time.time()-t};records[str(f)]=record;path.write_text(json.dumps(record,indent=2));log(f'Pair search fold {f}: {best}, {time.time()-t:.1f}s')
    (HERE/'results/pair_search.json').write_text(json.dumps(records,indent=2));collect()

def single_scan():
    d,ix=data();x=d['X'][ix,:len(POS)].astype(int);y=d['y'][ix].astype(float);g=d['programme'][ix];folds,_=split_groups(g)
    scores=[]
    for j,pos in enumerate(POS):
        pred=np.zeros(len(ix))
        for f in range(5):
            tr=folds!=f;te=~tr;w=weights(g[tr]);mu=np.average(y[tr],weights=w)
            cnt=np.bincount(x[tr,j],weights=w,minlength=21);s=np.bincount(x[tr,j],weights=w*y[tr],minlength=21)
            means=(s+50*mu)/(cnt+50);pred[te]=means[x[te,j]]
        scores.append({'position':pos,**evaluate(y,pred,g)})
    scores.sort(key=lambda r:r['macro']['mae']);(HERE/'results/single_position_scan.json').write_text(json.dumps(scores,indent=2));log('Single-position scan completed')

def ancestry(core=False,near=False):
    d,ix=data()
    if near:ix=ix[np.load(OUT/'near_representatives.npz')['keep'][ix]]
    raw=d['raw_positions'][ix];y=d['y'][ix].astype(float);g=d['programme'][ix];ref=np.load(OUT/'reference_arrays.npz');vr=ref['v'];jr=ref['j'];vp=ref['v_positions'];jp=ref['j_positions']
    selected=collections.Counter()
    for f in range(5): selected.update(json.loads((HERE/'results'/f'search_fold{f}.json').read_text())['selected'])
    positions=sorted(set([52,42,55,39,36,49]+[p for p,n in selected.items() if n>=2]))
    output=[];rawrows=[]
    for pos in positions:
        used=[p for p in vp if p not in set(HALL+[pos])];dist=np.zeros((len(ix),len(vr)),np.uint8)
        for p in used:dist+=((raw[:,p-1,None]!=vr[None,:,p-1])&(raw[:,p-1,None]>0)).astype(np.uint8)
        best=dist.min(1);ties=np.ascontiguousarray(np.packbits(dist==best[:,None],axis=1));_,vgroup=np.unique(ties.view(f'V{ties.shape[1]}').ravel(),return_inverse=True)
        jd=np.zeros((len(ix),len(jr)),np.uint8)
        for p in jp:
            if p!=pos:jd+=((raw[:,p-1,None]!=jr[None,:,p-118])&(raw[:,p-1,None]>0)).astype(np.uint8)
        jb=np.packbits(jd==jd.min(1)[:,None],axis=1).ravel();cov=np.sum(raw[:,np.array(used)-1]>0,axis=1)>=.9*len(used)
        parts=[g,vgroup,jb,np.digitize(best,[4,7,11])]
        if core:parts += [raw[:,p-1] for p in [42,52,55] if p!=pos]
        strata=pd.MultiIndex.from_arrays(parts).factorize()[0]
        observed=raw[:,pos-1];aas,counts=np.unique(observed,return_counts=True)
        for aa,n in zip(aas,counts):
            if aa==0 or n<1000:continue
            per=[]
            for pg in sorted(set(g)):
                q=(g==pg)&cov;a=observed[q]==aa;b=y[q];st=strata[q]
                if a.sum()<100 or (~a).sum()<100:continue
                rawdiff=float(b[a].mean()-b[~a].mean());rawrows.append({'position':pos,'aa':AA[aa-1],'programme':str(pg),'n':int(a.sum()),'other_n':int((~a).sum()),'mean':float(b[a].mean()),'other_mean':float(b[~a].mean()),'raw_difference':rawdiff})
                _,inv=np.unique(st,return_inverse=True);m=int(inv.max()+1)
                c0=np.bincount(inv[~a],minlength=m);c1=np.bincount(inv[a],minlength=m)
                s0=np.bincount(inv[~a],weights=b[~a],minlength=m);s1=np.bincount(inv[a],weights=b[a],minlength=m)
                ok=(c0>=10)&(c1>=10)
                if not ok.any():continue
                diff=s1[ok]/c1[ok]-s0[ok]/c0[ok];w=c0[ok]*c1[ok]/(c0[ok]+c1[ok]);covered=int((c0[ok]+c1[ok]).sum())
                per.append({'programme':str(pg),'raw_difference':rawdiff,'adjusted_difference':float(np.average(diff,weights=w)),
                            'covered_n':covered,'coverage':covered/int(q.sum()),'strata':int(ok.sum())})
            reliable=[r for r in per if r['covered_n']>=500 and r['coverage']>=.05]
            if reliable:
                values=np.array([r['adjusted_difference'] for r in reliable]);rng=np.random.default_rng(20261123);boot=values[rng.integers(len(values),size=(5000,len(values)))].mean(1)
                result={'position':pos,'aa':AA[aa-1],'n_programmes':len(reliable),'mean_adjusted_difference':float(values.mean()),'median_adjusted_difference':float(np.median(values)),
                        'programme_bootstrap_interval':np.quantile(boot,[.025,.975]).tolist() if len(values)>=3 else None,'positive_programmes':int((values>0).sum()),'negative_programmes':int((values<0).sum()),'programmes':per}
                output.append(result)
        log(f'Masked ancestry diagnostics position {pos}')
    suffix=('_core' if core else '')+('_near' if near else '')
    (HERE/f'results/ancestry_signals{suffix}.json').write_text(json.dumps({'positions_tested':positions,'contrasts':output,'core_42_52_55_matched':core,'near_cdr3_collapsed':near,'qualification':'Exploratory per-residue contrasts; all tetrad positions plus tested position masked in V matching; tested FR4 position masked in J matching. Alpaca reference, study-programme and mismatch-bin controls, not complete germline/donor/clone adjustment. Comparison group is all other residues at the position. Intervals resample programmes, not a multiple-testing-corrected significance claim.'},indent=2))
    pd.DataFrame(rawrows).to_csv(HERE/f'results/residue_lengths_by_programme{suffix}.csv',index=False)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['pairs','single','ancestry','core']);a=p.parse_args()
    {'pairs':pairs,'single':single_scan,'ancestry':ancestry,'core':lambda:ancestry(core=True,near=True)}[a.mode]()
