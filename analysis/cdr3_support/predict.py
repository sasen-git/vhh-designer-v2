"""Loop-specific and joint prediction, with CDR3 entirely absent from features."""
import collections,hashlib,json,time
import numpy as np
import pandas as pd
import joblib
from Bio.SeqUtils.ProtParamData import kd
from sklearn.ensemble import HistGradientBoostingRegressor
from threadpoolctl import threadpool_limits
from common import ROOT,HERE,OUT,OLD,RESULTS,data,weights,evaluate,features,AA,POS,FW,HALL,log

def prepare():
    path=OUT/'support_features.npz'
    if path.exists():return
    d,ix=data();provenance=pd.read_parquet(OLD/'provenance.parquet').iloc[ix];x=d['X'][ix].copy();raw=d['raw_positions'][ix];names=d['names'].tolist();cats=d['categorical'].tolist();extra=[];extra_names=[]
    for k in [1,2]:
        seqs=provenance[f'cdr{k}'].to_numpy();ct=np.array([[s.count(a)for a in AA]for s in seqs],dtype=np.float32);length=np.array([len(s)for s in seqs],dtype=np.float32)
        cols={f'CDR{k}_count_{a}':ct[:,j]for j,a in enumerate(AA)}
        cols[f'CDR{k}_mean_hydropathy']=ct@np.array([kd[a]for a in AA])/length
        for side in ['start','end']:
            tips=[s[:3]if side=='start'else s[-3:] for s in seqs]
            for prop,aas in [('aromatic','FWY'),('charge_plus','KR'),('charge_minus','DE'),('glypro','GP')]:cols[f'CDR{k}_{side}3_{prop}']=np.array([sum(s.count(a)for a in aas)for s in tips],np.float32)
        extra_names+=list(cols);extra+=list(cols.values())
    # Only observed cysteines outside CDR3. No assertion that a partner/bond exists.
    ccode=AA.index('C')+1;extra_fw=((raw[:,np.array(FW)-1]==ccode)&~np.isin(np.array(FW),[23,104])[None,:]).sum(1)
    cols={'noncdr3_extra_fw_cys':extra_fw.astype(float)}
    for pos in [38,40,54,55,66,78]:cols[f'cys_at_{pos}']=(raw[:,pos-1]==ccode).astype(float)
    extra_names+=list(cols);extra+=list(cols.values())
    x=np.column_stack([x,*extra]).astype(np.float32);names+=extra_names;cats +=[False]*len(extra_names)
    at={s:i for i,s in enumerate(names)}
    # Explicit between-loop terms; no physical-energy interpretation is attached.
    L1=x[:,at['CDR1_length']];L2=x[:,at['CDR2_length']];Q1=x[:,at['CDR1_charge']];Q2=x[:,at['CDR2_charge']]
    joint={'joint_length_sum':L1+L2,'joint_length_difference':L1-L2,'joint_length_product':L1*L2,'joint_charge_sum':Q1+Q2,'joint_charge_product':Q1*Q2,
           'joint_both_cys':((x[:,at['CDR1_cys_count']]>0)&(x[:,at['CDR2_cys_count']]>0)).astype(float),
           'joint_aromatic_sum':x[:,at['CDR1_aromatic_fraction']]*L1+x[:,at['CDR2_aromatic_fraction']]*L2,
           'joint_hydropathy_product':x[:,at['CDR1_mean_hydropathy']]*x[:,at['CDR2_mean_hydropathy']]}
    x=np.column_stack([x,*joint.values()]).astype(np.float32);names+=list(joint);cats +=[False]*len(joint)
    np.savez_compressed(path,X=x,y=d['y'][ix],row_index=ix,programme=d['programme'][ix],names=np.array(names),categorical=np.array(cats))
    (RESULTS/'feature_audit.json').write_text(json.dumps({'n':len(ix),'features':names,'no_cdr3_features':True,'protocol_sha256':hashlib.sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest()},indent=2));log(f'Prepared {len(ix)} rows, {x.shape[1]} support features')

def getsets(names):
    ix={n:i for i,n in enumerate(names)};pp=lambda ps:[ix[f'IMGT{p}']for p in ps]
    a=pp(range(27,39))+[i for i,n in enumerate(names)if n.startswith('CDR1_')];b=pp(range(56,66))+[i for i,n in enumerate(names)if n.startswith('CDR2_')]
    joint=[i for i,n in enumerate(names)if n.startswith('joint_')]
    cys=[ix[n]for n in ['noncdr3_extra_fw_cys','CDR1_cys_count','CDR2_cys_count']]+[i for i,n in enumerate(names)if n.startswith('cys_at_')]
    return {'cdr1':a,'cdr2':b,'cdr12_additive':a+b,'cdr12_joint':a+b,'cdr12_explicit':a+b+joint,'cys_sites':cys,'cdr12_cys':sorted(set(a+b+joint+cys)),
            'tetrad_cdr12':pp(HALL)+a+b+joint,'all_support':sorted(set(pp(FW)+a+b+joint+cys))},a,b

def run():
    prepare();d=np.load(OUT/'support_features.npz');x=d['X'];y=d['y'].astype(float);g=d['programme'];cats=d['categorical'];names=d['names'].tolist();sets,a,b=getsets(names)
    mapping=json.loads((ROOT/'analysis/cdr3_prediction/results/splits.json').read_text())['mapping'];folds=np.array([mapping[str(s)]for s in g]);(OUT/'models').mkdir(exist_ok=True)
    for f in range(5):
        tr=folds!=f;te=~tr
        for name,cols in sets.items():
            dest=OUT/f'fold{f}_{name}.npz'
            if dest.exists():continue
            t=time.time();kw={}
            if name=='cdr12_additive':kw['interaction_cst']=[list(range(len(a))),list(range(len(a),len(a)+len(b)))]
            model=HistGradientBoostingRegressor(categorical_features=cats[cols],max_iter=220,max_leaf_nodes=15,learning_rate=.065,min_samples_leaf=80,l2_regularization=25,early_stopping=False,random_state=20261123,**kw)
            with threadpool_limits(limits=4):model.fit(x[tr][:,cols],y[tr],sample_weight=weights(g[tr]));p=model.predict(x[te][:,cols])
            np.savez_compressed(dest,prediction=p.astype(np.float32),row_index=d['row_index'][te]);joblib.dump(model,OUT/'models'/f'fold{f}_{name}.joblib',compress=3)
            log(f'fold{f} {name}: {time.time()-t:.1f}s, MAE {evaluate(y[te],p,g[te])["macro"]["mae"]:.3f}')
    collect()

def collect():
    d=np.load(OUT/'support_features.npz');oldpred=np.load(OLD/'oof_predictions.npz');y=d['y'].astype(float);g=d['programme'];ix=d['row_index'];loc={v:i for i,v in enumerate(ix)};sets,_,_=getsets(d['names'].tolist());preds={}
    for name in sets:
        p=np.full(len(y),np.nan)
        for f in range(5):
            path=OUT/f'fold{f}_{name}.npz'
            if not path.exists():break
            z=np.load(path);idx=np.array([loc[v]for v in z['row_index']]);p[idx]=z['prediction']
        if np.isfinite(p).all():preds[name]=p
    for oldkey,newkey in [('median','baseline'),('framework__boost','framework'),('all_features__boost','previous_full'),('cdr12__boost','previous_cdr12'),('tetrad__boost','tetrad'),('cdr12_lengths__boost','loop_lengths')]:preds[newkey]=oldpred[oldkey]
    report={k:evaluate(y,p,g)for k,p in preds.items()};rng=np.random.default_rng(20261124);pgs=sorted(set(g));draw=rng.integers(len(pgs),size=(10000,len(pgs)))
    for name,r in report.items():
        vals=np.array([r['programmes'][s]['mae']for s in pgs]);r['macro']['mae_interval']=np.quantile(vals[draw].mean(1),[.025,.975]).tolist()
    pairs=[('cdr1','cdr12_joint'),('cdr2','cdr12_joint'),('cdr12_additive','cdr12_joint'),('cdr12_joint','cdr12_explicit'),('cdr12_explicit','cdr12_cys'),('tetrad','tetrad_cdr12'),('framework','all_support'),('previous_full','all_support')]
    comp=[]
    for first,last in pairs:
        if first not in report or last not in report:continue
        delta=np.array([report[first]['programmes'][s]['mae']-report[last]['programmes'][s]['mae']for s in pgs]);comp.append({'from':first,'to':last,'gain':float(delta.mean()),'interval':np.quantile(delta[draw].mean(1),[.025,.975]).tolist(),'programmes_improved':int((delta>0).sum()),'programmes':len(pgs)})
    np.savez_compressed(OUT/'oof_predictions.npz',**{k:v.astype(np.float32)for k,v in preds.items()});(RESULTS/'benchmark.json').write_text(json.dumps(report,indent=2));(RESULTS/'comparisons.json').write_text(json.dumps(comp,indent=2));log(f'Collected {len(report)} models')

if __name__=='__main__':
    import sys
    {'prepare':prepare,'run':run,'collect':collect}[sys.argv[1]if len(sys.argv)>1 else'run']()
