"""Nested cross-loop pairs and a prospective-usable cysteine-anchor mixture."""
import itertools,json,time
import numpy as np
from threadpoolctl import threadpool_limits
from sklearn.ensemble import HistGradientBoostingRegressor
from common import ROOT,OUT,OLD,RESULTS,POS,data,weights,evaluate,log
from model import split_groups
from signals import pair_fit
from predict import getsets

def pairs():
    d=np.load(OUT/'support_features.npz');x=d['X'];y=d['y'].astype(float);g=d['programme'];names=d['names'].tolist();at={n:i for i,n in enumerate(names)}
    mapping=json.loads((ROOT/'analysis/cdr3_prediction/results/splits.json').read_text())['mapping'];folds=np.array([mapping[str(s)]for s in g]);pred=np.zeros(len(y));addpred=np.zeros(len(y));records={}
    for f in range(5):
        path=RESULTS/f'cross_pair_fold{f}.json';dest=OUT/f'cross_pair_fold{f}.npz';tr=folds!=f;te=~tr
        if path.exists()and dest.exists():r=json.loads(path.read_text());z=np.load(dest);pred[te]=z['joint'];addpred[te]=z['additive'];records[str(f)]=r;continue
        inner,_=split_groups(g[tr],3);xx=x[tr];yy=y[tr];gg=g[tr];scores=[];t=time.time()
        with threadpool_limits(limits=1):
            for p,q in itertools.product(range(27,39),range(56,66)):
                a,b=at[f'IMGT{p}'],at[f'IMGT{q}'];key=(xx[:,a]*21+xx[:,b]).astype(int);mse=0.;am=0.
                for h in range(3):
                    fit=inner!=h;val=~fit;w=weights(gg[fit]);wv=weights(gg[val]);n=np.bincount(key[fit],weights=w,minlength=441);sy=np.bincount(key[fit],weights=w*yy[fit],minlength=441);aa,jj=pair_fit(n,sy)
                    mse+=np.average((yy[val]-jj[key[val]])**2,weights=wv)/3;am+=np.average((yy[val]-aa[key[val]])**2,weights=wv)/3
                scores.append({'cdr1_position':p,'cdr2_position':q,'inner_mse':float(mse),'additive_mse':float(am)})
        scores.sort(key=lambda r:r['inner_mse']);best=scores[0];a=at[f'IMGT{best["cdr1_position"]}'];b=at[f'IMGT{best["cdr2_position"]}'];key=(x[:,a]*21+x[:,b]).astype(int);w=weights(g[tr]);n=np.bincount(key[tr],weights=w,minlength=441);sy=np.bincount(key[tr],weights=w*y[tr],minlength=441);aa,jj=pair_fit(n,sy)
        pred[te]=jj[key[te]];addpred[te]=aa[key[te]];np.savez_compressed(dest,joint=pred[te].astype(np.float32),additive=addpred[te].astype(np.float32),row_index=d['row_index'][te]);r={'selected':best,'candidate_count':len(scores),'ranking':scores,'seconds':time.time()-t};path.write_text(json.dumps(r,indent=2));records[str(f)]=r;log(f'Cross-loop pair fold{f}: {best}, {time.time()-t:.1f}s')
    (RESULTS/'cross_loop_pairs.json').write_text(json.dumps({'folds':records,'joint':evaluate(y,pred,g),'additive':evaluate(y,addpred,g)},indent=2))

def gate():
    d=np.load(OUT/'support_features.npz');x=d['X'];y=d['y'].astype(float);g=d['programme'];names=d['names'].tolist();at={n:i for i,n in enumerate(names)};sets,_,_=getsets(names);cols=sets['all_support']
    route=(x[:,at['noncdr3_extra_fw_cys']]+x[:,at['CDR1_cys_count']]+x[:,at['CDR2_cys_count']])>0
    mapping=json.loads((ROOT/'analysis/cdr3_prediction/results/splits.json').read_text())['mapping'];folds=np.array([mapping[str(s)]for s in g]);prediction=np.zeros(len(y))
    for f in range(5):
        for branch in [False,True]:
            tr=(folds!=f)&(route==branch);te=(folds==f)&(route==branch);dest=OUT/f'anchor_gate_fold{f}_{int(branch)}.npz'
            if dest.exists():prediction[te]=np.load(dest)['prediction'];continue
            t=time.time();m=HistGradientBoostingRegressor(categorical_features=d['categorical'][cols],max_iter=220,max_leaf_nodes=15,learning_rate=.065,min_samples_leaf=80,l2_regularization=25,early_stopping=False,random_state=20261123)
            with threadpool_limits(limits=4):m.fit(x[tr][:,cols],y[tr],sample_weight=weights(g[tr]));p=m.predict(x[te][:,cols])
            prediction[te]=p;np.savez_compressed(dest,prediction=p.astype(np.float32),row_index=d['row_index'][te]);log(f'Anchor-gated fold{f} branch{int(branch)}: {tr.sum()} training, {time.time()-t:.1f}s')
    out=evaluate(y,prediction,g);out['route_counts']={'no_external_extra_cysteine':int((~route).sum()),'external_extra_cysteine':int(route.sum())};out['note']='Separate models routed by extra cysteines outside CDR3. Does not use CDR3 cysteines or assume an extra bond formed.'
    (RESULTS/'anchor_gated_model.json').write_text(json.dumps(out,indent=2));np.savez_compressed(OUT/'anchor_gated_oof.npz',prediction=prediction.astype(np.float32))

if __name__=='__main__':
    import sys
    {'pairs':pairs,'gate':gate}[sys.argv[1]]()
