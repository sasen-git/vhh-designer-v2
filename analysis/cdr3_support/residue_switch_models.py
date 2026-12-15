"""Study-held-out identity prediction, interpretable residual layers and transfer."""
import argparse,json,time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse,stats
from sklearn.preprocessing import OneHotEncoder,OrdinalEncoder
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.tree import DecisionTreeRegressor
from sklearn.metrics import roc_auc_score,balanced_accuracy_score
from threadpoolctl import threadpool_limits
import residue_switch_data as data
from common import weights,log,AA
from controlled_common import bh
from model import split_groups

R=data.R;D=data.D;MODELS=D/'models';MODELS.mkdir(exist_ok=True)
BLOCKS={'A':'','AL':'L','AC':'LC','AF':'LF','AO':'LO','AFO':'LFO','full':'LCFO'}
PAIRS={'length_after_A':('A','AL'),'cdr3_after_AL':('AL','AC'),'framework_after_AL':('AL','AF'),
       'other_cdrs_after_AL':('AL','AO'),'all_outside_after_AL':('AL','AFO'),
       'cdr3_after_outside':('AFO','full'),'outside_after_cdr3':('AC','full'),
       'full_after_AL':('AL','full'),'layer1_after_AL':('AL','layer1'),
       'layer2_after_layer1':('layer1','layer2'),'layer3_after_layer2':('layer2','layer3')}


def probabilities(p):
    p=np.maximum(p,.0025);p=p/p.sum(axis=1,keepdims=True)
    return p


def boost_predict(anc,x,cat,train,test,y,group,nclasses):
    if len(np.unique(y[train]))<2:
        prior=np.bincount(y[train],weights=weights(group[train]),minlength=nclasses);prior=prior/prior.sum()
        return probabilities(np.tile(prior,(test.sum(),1)))
    ec=OrdinalEncoder(handle_unknown='use_encoded_value',unknown_value=-1,max_categories=64)
    ac=['V_proxy','J_proxy']+[k for k in ['V_gene','J_gene','organism'] if k in anc];an=['V_mismatches','J_mismatches','V_ties','V_coverage']
    at=np.column_stack([ec.fit_transform(anc.loc[train,ac]),anc.loc[train,an].to_numpy(),x[train]])
    av=np.column_stack([ec.transform(anc.loc[test,ac]),anc.loc[test,an].to_numpy(),x[test]])
    categorical=np.r_[np.ones(len(ac),bool),np.zeros(len(an),bool),cat]
    clf=HistGradientBoostingClassifier(categorical_features=categorical,max_iter=100,max_leaf_nodes=7,max_depth=3,
        min_samples_leaf=max(20,min(80,int(train.sum()*.01))),l2_regularization=15,learning_rate=.08,
        early_stopping=False,random_state=20261124,max_bins=128)
    clf.fit(at,y[train],sample_weight=weights(group[train]));p=np.zeros((test.sum(),nclasses));p[:,clf.classes_]=clf.predict_proba(av)
    return probabilities(p)


def tree_design(x,names,cat,blocks):
    # No ancestry/study IDs and no target residue enter the explanatory tree.
    valid=np.ones(len(blocks),bool);categorical=valid&cat;numeric=valid&~cat
    ix=np.flatnonzero(categorical);ohe=OneHotEncoder(categories=[np.arange(21)]*len(ix),handle_unknown='ignore',dtype=np.float32)
    xx=ohe.fit_transform(x[:,ix]);labels=[]
    for i in ix:labels.extend([str(names[i])+'='+('-'if a==0 else AA[a-1])for a in range(21)])
    xn=sparse.csr_matrix(x[:,numeric]);labels.extend(names[numeric].tolist())
    return sparse.hstack([xx,xn],format='csr'),np.array(labels)


def centered_residual(y,p,group,nclasses):
    r=np.eye(nclasses)[y]-p;_,iv,nn=np.unique(group,return_inverse=True,return_counts=True)
    sums=np.zeros((len(nn),nclasses));np.add.at(sums,iv,r)
    return r-sums[iv]/nn[iv,None]


def tree_at_depth(tree,x,depth):
    # Predict from internal nodes to expose the incremental layers of one tree.
    xx=x.toarray() if sparse.issparse(x) else x
    out=np.zeros((len(xx),tree.n_outputs_));nodes=np.zeros(len(xx),int)
    for _ in range(depth):
        feature=tree.tree_.feature[nodes];active=feature>=0
        rows=np.flatnonzero(active);node=nodes[active];go=xx[rows,feature[active]]<=tree.tree_.threshold[node]
        nodes[active]=np.where(go,tree.tree_.children_left[node],tree.tree_.children_right[node])
    out=tree.tree_.value[nodes,:,0]
    return out


def tree_records(tree,labels,x,group,classes):
    xx=x.tocsc();paths=tree.decision_path(xx).tocsc();records=[]
    parents={0:(-1,'root',0)}
    for node in range(tree.tree_.node_count):
        parent,branch,depth=parents[node];feat=tree.tree_.feature[node];ix=paths[:,node].indices
        rec=dict(node=node,parent=parent,branch=branch,depth=depth,n=int(len(ix)),programmes=int(len(set(group[ix]))),
                 correction={a:float(v) for a,v in zip(classes,tree.tree_.value[node,:,0])})
        if feat>=0:
            rec.update(feature=str(labels[feat]),threshold=float(tree.tree_.threshold[node]))
            parents[int(tree.tree_.children_left[node])]=(node,'<=',depth+1);parents[int(tree.tree_.children_right[node])]=(node,'>',depth+1)
        records.append(rec)
    return records


def seed_for(pos):
    if pos==55:return'FERG_55'
    if pos==57:return'FQRL_57'
    c=pd.read_csv(R/'candidates.csv');c=c[(c.position==pos)&c.model_eligible]
    return c.sort_values(['n','case'],ascending=[False,True]).iloc[0]['case'] if len(c) else None


def run_case(key):
    rec,q,raw,y,classes,x,names,cat,blocks,anc=data.load_case(key)
    if not rec['model_eligible']:log(f'Skip {key}: insufficient state/study support');return
    group=q.group.to_numpy();fold=q.fold.to_numpy();K=len(classes);seed=seed_for(int(rec['position']))
    Xtree,labels=tree_design(x,names,cat,blocks);mods=dict(BLOCKS)
    if key in data.SEEDS:mods['motifs']='LCFOD'
    log(f'{key}: n={len(q)}, classes={classes}, source template={seed}')
    for f in sorted(set(fold)):
        path=MODELS/f'{key}_fold{f}.npz';notes=MODELS/f'{key}_fold{f}.json'
        if path.exists() and notes.exists():continue
        start=time.time();train=fold!=f;test=~train;pred={}
        assert not set(group[train])&set(group[test])
        prior=np.bincount(y[train],weights=weights(group[train]),minlength=K);prior/=prior.sum();pred['prior']=probabilities(np.tile(prior,(test.sum(),1)))
        for name,letters in mods.items():
            ix=np.isin(blocks,list(letters));pred[name]=boost_predict(anc,x[:,ix],cat[ix],train,test,y,group,K)
        # Cross-fit ancestry/length only inside training programmes.
        inner,_=split_groups(group[train],3);train_ids=np.flatnonzero(train);pinner=np.zeros((train.sum(),K));li=blocks=='L'
        for innerfold in sorted(set(inner)):
            tr=np.zeros(len(y),bool);va=tr.copy();tr[train_ids[inner!=innerfold]]=True;va[train_ids[inner==innerfold]]=True
            pinner[inner==innerfold]=boost_predict(anc,x[:,li],cat[li],tr,va,y,group,K)
        residual=centered_residual(y[train],pinner,group[train],K);xt=Xtree[train].tocsc();xv=Xtree[test];w=weights(group[train])
        leaf=max(20,int(np.ceil(train.sum()*.02)))
        tree=DecisionTreeRegressor(max_depth=3,min_samples_leaf=leaf,random_state=20261124)
        tree.fit(xt,residual,sample_weight=w)
        for depth in [1,2,3]:pred[f'layer{depth}']=probabilities(pred['AL']+.5*tree_at_depth(tree,xv,depth))
        selected=sorted(set(labels[tree.tree_.feature[tree.tree_.feature>=0]].tolist()))
        record={'case':key,'fold':int(f),'train_programmes':sorted(set(group[train])),'test_programmes':sorted(set(group[test])),
                'selected_features':selected,'tree':tree_records(tree,labels,xt,group[train],classes),'classes':classes}
        if seed!=key and seed is not None:
            source=MODELS/f'{seed}_fold{f}.json'
            if not source.exists():raise RuntimeError(f'Run seed {seed} before recipient {key}')
            original=json.loads(source.read_text());assert not set(original['train_programmes'])&set(group[test])
            template=original['selected_features'];columns=np.array([i for i,a in enumerate(labels)if a in template])
            if len(columns):
                first=DecisionTreeRegressor(max_depth=2,min_samples_leaf=leaf,random_state=20261124)
                first.fit(xt[:,columns],residual,sample_weight=w)
                correction=.5*first.predict(xv[:,columns]);pred['template']=probabilities(pred['AL']+correction)
                remaining=residual-.5*first.predict(xt[:,columns]);_,iv,nn=np.unique(group[train],return_inverse=True,return_counts=True)
                sums=np.zeros((len(nn),K));np.add.at(sums,iv,remaining);remaining-=sums[iv]/nn[iv,None]
                second=DecisionTreeRegressor(max_depth=2,min_samples_leaf=leaf,random_state=20261125)
                second.fit(xt,remaining,sample_weight=w);pred['template_extra']=probabilities(pred['AL']+correction+.5*second.predict(xv))
                record.update(template_seed=seed,template_features=template,template_tree=tree_records(first,labels[columns],xt[:,columns],group[train],classes),
                              additional_tree=tree_records(second,labels,xt,group[train],classes))
            else:pred['template']=pred['AL'].copy();pred['template_extra']=pred['AL'].copy()
        assert all(np.isfinite(p).all() and np.allclose(p.sum(1),1) for p in pred.values())
        np.savez_compressed(path,id=q.id.to_numpy(dtype=str)[test],y=y[test],group=group[test].astype(str),classes=np.array(classes),
                            **{k:v.astype(np.float32)for k,v in pred.items()})
        notes.write_text(json.dumps(record,indent=2)+'\n')
        log(f'{key} fold {f} complete in {time.time()-start:.1f}s; tree: {selected}')
    if key in data.SEEDS:run_other(key)


def run_other(key):
    rec,q,raw,y,classes,x,names,cat,blocks,anc=data.load_case(key,other=True);g=q.group.to_numpy();fold=q.fold.to_numpy()
    for f in sorted(set(fold)):
        path=MODELS/f'{key}_OTHER_fold{f}.npz'
        if path.exists():continue
        train=fold!=f;test=~train;pred={}
        for name,letters in [('AL','L'),('full','LCFO')]:
            ix=np.isin(blocks,list(letters));pred[name]=boost_predict(anc,x[:,ix],cat[ix],train,test,y,g,len(classes))
        np.savez_compressed(path,id=q.id.to_numpy(dtype=str)[test],y=y[test],group=g[test].astype(str),classes=np.array(classes),
                            **{k:v.astype(np.float32)for k,v in pred.items()})
    log(key+' OTHER-state check complete')


def collect():
    c=pd.read_csv(R/'candidates.csv');rows=[];per=[];comp=[];rng=np.random.default_rng(20261124)
    expected=pd.read_parquet(D/'cohort.parquet').groupby('tetrad').fold.unique().to_dict()
    for rec in c[c.model_eligible].to_dict('records'):
        for other in [False,True]if rec['case']in data.SEEDS else[False]:
            key=rec['case']+('_OTHER'if other else'');files=[MODELS/f'{key}_fold{f}.npz'for f in expected[rec['tetrad']]]
            if not all(p.exists()for p in files):continue
            pieces=[np.load(p)for p in files];y=np.concatenate([a['y']for a in pieces]);g=np.concatenate([a['group']for a in pieces]);K=len(pieces[0]['classes'])
            models=[k for k in pieces[0].files if k not in['id','y','group','classes']];groups,inv=np.unique(g,return_inverse=True);n=np.bincount(inv);by={}
            for model in models:
                p=np.concatenate([a[model]for a in pieces]).astype(float);loss=-np.log(p[np.arange(len(y)),y]);brier=(p*p).sum(axis=1)-2*p[np.arange(len(y)),y]+1
                by[model]=np.bincount(inv,weights=loss)/n;bb=np.bincount(inv,weights=brier)/n;acc=np.bincount(inv,weights=p.argmax(1)==y)/n
                bas=[];au=[]
                for i,gg in enumerate(groups):
                    m=g==gg;valid=len(set(y[m]))==K;ba=balanced_accuracy_score(y[m],p[m].argmax(1)) if valid else np.nan
                    auc=roc_auc_score(y[m],p[m,1])if K==2 and valid else np.nan;bas.append(ba);au.append(auc)
                    per.append(dict(case=key,model=model,group=gg,n=int(n[i]),log_loss=by[model][i],brier=bb[i],accuracy=acc[i],balanced_accuracy=ba,auc=auc))
                rows.append(dict(case=key,tetrad=rec['tetrad'],position=rec['position'],states=rec['states']+('+OTHER'if other else''),model=model,
                    n=len(y),groups=len(groups),log_loss=by[model].mean(),brier=bb.mean(),accuracy=acc.mean(),balanced_accuracy=np.nanmean(bas)if np.isfinite(bas).any()else np.nan,
                    auc=np.nanmean(au)if np.isfinite(au).any()else np.nan,groups_with_all_states=int(np.isfinite(bas).sum())))
            pairs=dict(PAIRS)
            if 'motifs'in models:pairs['motifs_after_full']=('full','motifs')
            if 'template'in models:pairs.update(template_after_AL=('AL','template'),additional_after_template=('template','template_extra'))
            if other:pairs={'full_after_AL':('AL','full')}
            for name,(before,after)in pairs.items():
                if before not in by or after not in by:continue
                delta=by[before]-by[after];G=len(groups);draw=rng.integers(G,size=(4000,G));boot=delta[draw].mean(axis=1);se=delta.std(ddof=1)/np.sqrt(G)
                pv=2*stats.t.sf(abs(delta.mean()/se),G-1)if se>1e-12 else 1.
                comp.append(dict(case=key,tetrad=rec['tetrad'],position=rec['position'],comparison=name,before=before,after=after,groups=G,
                    gain_nats=delta.mean(),relative_gain=delta.mean()/by[before].mean(),low=np.quantile(boot,.025),high=np.quantile(boot,.975),positive_groups=int((delta>0).sum()),p=pv))
    pd.DataFrame(rows).to_csv(R/'prediction_scores.csv',index=False);pd.DataFrame(per).to_csv(R/'prediction_per_study.csv',index=False)
    cc=pd.DataFrame(comp)
    if len(cc):cc['q_joint']=bh(cc.p)
    cc.to_csv(R/'prediction_comparisons.csv',index=False)
    log(f'Collected {len(rows)} model scores and {len(cc)} comparisons')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['run','position','collect']);p.add_argument('--case');p.add_argument('--position',type=int);args=p.parse_args()
    with threadpool_limits(limits=2):
        if args.mode=='run':run_case(args.case)
        elif args.mode=='position':
            c=pd.read_csv(R/'candidates.csv');c=c[(c.position==args.position)&c.model_eligible];seed=seed_for(args.position)
            keys=c.sort_values(['n','case'],ascending=[False,True])['case'].tolist();keys=([seed]if seed in keys else[])+[k for k in keys if k!=seed]
            for key in keys:run_case(key)
        else:collect()
