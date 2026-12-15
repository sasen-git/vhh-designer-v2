"""Redundancy refits and paired uncertainty for structure-inspired predictors."""
import json,time
import numpy as np
from threadpoolctl import threadpool_limits
from sklearn.ensemble import HistGradientBoostingRegressor
from common import ROOT,OUT,OLD,RESULTS,weights,evaluate,log
from predict import getsets

def compare(first,last):
    pg=sorted(set(first['programmes'])&set(last['programmes']));delta=np.array([first['programmes'][s]['mae']-last['programmes'][s]['mae']for s in pg]);rng=np.random.default_rng(20261123)
    return {'gain':float(delta.mean()),'interval':np.quantile(delta[rng.integers(len(delta),size=(10000,len(delta)))].mean(1),[.025,.975]).tolist(),'programmes_improved':int((delta>0).sum()),'programmes':len(pg)}

def run():
    d=np.load(OUT/'support_features.npz');x=d['X'];y=d['y'].astype(float);g=d['programme'];ids=d['row_index'];names=d['names'].tolist();sets,_,_=getsets(names);at={n:i for i,n in enumerate(names)}
    mapping=json.loads((ROOT/'analysis/cdr3_prediction/results/splits.json').read_text())['mapping'];folds=np.array([mapping[str(s)]for s in g]);near=np.load(OLD/'near_representatives.npz')['keep'][ids]
    route=x[:,at['noncdr3_extra_fw_cys']]+x[:,at['CDR1_cys_count']]+x[:,at['CDR2_cys_count']]>0
    # Position selection uses external physical contacts, never this repertoire's CDR3 lengths.
    st=json.loads((RESULTS/'structural_summary.json').read_text())
    selected=[int(r['position'])for r in st['position_contacts']if r['position'].isdigit()and r['region']in ['CDR1','CDR2']and r['n']>=100 and r['central_fraction_4p5']>=.2]
    sets['contact_subset']=[at[f'IMGT{p}']for p in sorted(selected)]+[i for i,n in enumerate(names)if n.startswith(('CDR1_','CDR2_'))]
    tasks=[('primary','contact_subset')]+[('near',k)for k in ['cdr1','cdr12_joint','all_support','anchor_gate']];predictions={};reports={}
    for cohort,key in tasks:
        keep=near if cohort=='near'else np.ones(len(y),bool);pred=np.full(len(y),np.nan);cols=sets['all_support'if key=='anchor_gate'else key]
        for f in range(5):
            for b in ([0,1]if key=='anchor_gate'else [-1]):
                tr=(folds!=f)&keep;te=(folds==f)&keep
                if b>=0:tr&=route==b;te&=route==b
                path=OUT/f'{cohort}_fold{f}_{key}_{b}.npz'
                if path.exists():
                    z=np.load(path);assert np.array_equal(z['row_index'],ids[te]);pred[te]=z['prediction'];continue
                t=time.time();m=HistGradientBoostingRegressor(categorical_features=d['categorical'][cols],max_iter=220,max_leaf_nodes=15,learning_rate=.065,min_samples_leaf=80,l2_regularization=25,early_stopping=False,random_state=20261123)
                with threadpool_limits(limits=4):m.fit(x[tr][:,cols],y[tr],sample_weight=weights(g[tr]));p=m.predict(x[te][:,cols])
                pred[te]=p;np.savez_compressed(path,prediction=p.astype(np.float32),row_index=ids[te]);log(f'{cohort} {key} fold{f} branch{b}: {time.time()-t:.1f}s')
        predictions[cohort+'_'+key]=pred;reports[cohort+'_'+key]=evaluate(y[keep],pred[keep],g[keep])
    # Reuse the prior near-CDR3 refit, validating row identities rather than assuming alignment.
    oldnear=np.full(len(y),np.nan);loc={v:i for i,v in enumerate(ids)}
    for f in range(5):
        z=np.load(OLD/f'near_fold{f}_all_features.npz');ix=np.array([loc[v]for v in z['row_index']]);oldnear[ix]=z['prediction']
    assert np.isfinite(oldnear[near]).all();reports['near_previous_full']=evaluate(y[near],oldnear[near],g[near]);predictions['near_previous_full']=oldnear
    main=json.loads((RESULTS/'benchmark.json').read_text());main['anchor_gate']=json.loads((RESULTS/'anchor_gated_model.json').read_text());main['contact_subset']=reports['primary_contact_subset']
    contrasts={'primary_'+a+'_to_'+b:compare(main[a],main[b])for a,b in [('all_support','anchor_gate'),('previous_full','anchor_gate'),('cdr12_joint','contact_subset')]}
    contrasts.update({'near_'+a+'_to_'+b:compare(reports['near_'+a],reports['near_'+b])for a,b in [('cdr1','cdr12_joint'),('previous_full','all_support'),('all_support','anchor_gate'),('previous_full','anchor_gate')]})
    allpred=dict(np.load(OUT/'oof_predictions.npz'));allpred['anchor_gate']=np.load(OUT/'anchor_gated_oof.npz')['prediction']
    subsets={}
    for label,keep in [('external_cys_absent',~route),('external_cys_present',route),('CeVICA_excluded_from_scoring',g!='PRJNA756264')]:
        subsets[label]={k:evaluate(y[keep],allpred[k][keep],g[keep])for k in ['cdr1','cdr2','cdr12_joint','all_support','previous_full','anchor_gate']}
    output={'near_n':int(near.sum()),'contact_positions':sorted(selected),'reports':reports,'comparisons':contrasts,'subsets':subsets,'note':'Near-CDR3 analysis refits after within-programme one-substitution CDR3 collapse and excludes cross-programme near matches. CeVICA scoring exclusion is not a refit.'}
    np.savez_compressed(OUT/'robustness_predictions.npz',**{k:v.astype(np.float32)for k,v in predictions.items()});(RESULTS/'robustness.json').write_text(json.dumps(output,indent=2));log('Robustness complete')

if __name__=='__main__':run()
