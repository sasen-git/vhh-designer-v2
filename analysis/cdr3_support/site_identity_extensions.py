"""Exploratory diagnostics: isolated input blocks and nonlinear identity models.

Chosen after inspecting the initial structural benchmark and three-residue bins.
Uses the same frozen grouped folds; these are not a new independent test cohort.
"""
import argparse,json,time
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.preprocessing import OrdinalEncoder
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits
import site_identity as main
from common import weights,log
from controlled_common import bh,fixed_effect,nuisance


def standalone():
    main.SETS={'prior':'','L':'L','T':'T','C_E':'CE'}
    rows=[]
    for cohort in ['structures','repertoire']:
        for pos in main.PRIMARY:
            main.model_site(cohort,pos,tag='_standalone')
            a=np.load(main.D/f'{cohort}_site{pos}_standalone_oof.npz');y=a['y'];g=a['group'];ww=weights(g)
            for name in main.SETS:
                p=a[name].astype(float);loss=-np.log(p[np.arange(len(y)),y]);brier=(p*p).sum(1)-2*p[np.arange(len(y)),y]+1
                rows.append(dict(cohort=cohort,position=pos,model=name,log_loss=np.average(loss,weights=ww),brier=np.average(brier,weights=ww),accuracy=np.average(p.argmax(1)==y,weights=ww)))
            pd.DataFrame(rows).to_csv(main.R/'standalone_prediction_scores.csv',index=False)


def nonlinear():
    scores=[];comparisons=[];groupscores=[];rng=np.random.default_rng(2411)
    for cohort in ['structures','repertoire']:
        for pos,aa in [(52,'G'),(52,'F'),(55,'C'),(66,'Y')]:
            cache=main.D/f'{cohort}_site{pos}_{aa}_nonlinear.npz'
            if cache.exists():a=np.load(cache);y,g=a['y'],a['group'];preds={k:a[k]for k in ['baseline','cdr3']}
            else:
                q,raw,obs=main.load(cohort);take=obs[:,pos-1]&(raw[:,pos-1]>0);q=q[take].reset_index(drop=True);raw=raw[take]
                df,blocks=main.feature_blocks(q,raw,pos);y=(raw[:,pos-1]==main.AA.index(aa)+1).astype(int);g=q.group.to_numpy();fold=q.fold.to_numpy()
                basecat=blocks['A'][0]+blocks['T'][0];basenum=blocks['A'][1]+['L']
                models={'baseline':(basecat,basenum),'cdr3':(basecat+blocks['E'][0],basenum+blocks['C'][1])}
                preds={k:np.full(len(q),np.nan)for k in models}
                for f in range(5):
                    tr=fold!=f;te=~tr;w=weights(g[tr])
                    for name,(cat,num)in models.items():
                        enc=OrdinalEncoder(handle_unknown='use_encoded_value',unknown_value=-1,max_categories=128)
                        xt=np.column_stack([enc.fit_transform(df.loc[tr,cat]),df.loc[tr,num].to_numpy(float)])
                        xv=np.column_stack([enc.transform(df.loc[te,cat]),df.loc[te,num].to_numpy(float)])
                        if len(np.unique(y[tr]))<2:pred=np.full(te.sum(),np.average(y[tr],weights=w))
                        else:
                            model=HistGradientBoostingClassifier(categorical_features=[True]*len(cat)+[False]*len(num),
                                max_iter=120,max_leaf_nodes=7,max_depth=3,min_samples_leaf=20 if cohort=='structures' else 80,
                                l2_regularization=10,learning_rate=.07,early_stopping=False,random_state=20261124)
                            model.fit(xt,y[tr],sample_weight=w);pred=model.predict_proba(xv)[:,1]
                        preds[name][te]=np.clip(pred,1e-4,1-1e-4)
                np.savez_compressed(cache,y=y,group=g.astype(str),**preds)
            groups,inv=np.unique(g,return_inverse=True);n=np.bincount(inv);by={}
            for name,pred in preds.items():
                loss=(y-pred)**2;vals=np.bincount(inv,weights=loss)/n;by[name]=vals
                scores.append(dict(cohort=cohort,position=pos,aa=aa,model=name,brier=vals.mean(),n=len(y),groups=len(groups)))
                for group,value in zip(groups,vals):groupscores.append(dict(cohort=cohort,position=pos,aa=aa,model=name,group=group,brier=value))
            delta=by['baseline']-by['cdr3'];G=len(delta);boot=delta[rng.integers(G,size=(6000,G))].mean(1);se=delta.std(ddof=1)/np.sqrt(G)
            p=2*stats.t.sf(abs(delta.mean()/se),G-1)if se>1e-12 else 1.
            comparisons.append(dict(cohort=cohort,position=pos,aa=aa,brier_gain=delta.mean(),relative_reduction=delta.mean()/by['baseline'].mean(),
                          low=np.quantile(boot,.025),high=np.quantile(boot,.975),positive_groups=int((delta>0).sum()),groups=G,p=p))
            log(f'Nonlinear {cohort} {aa}{pos}: {comparisons[-1]}')
            pd.DataFrame(scores).to_csv(main.R/'nonlinear_prediction_scores.csv',index=False)
    C=pd.DataFrame(comparisons);C['q_joint']=bh(C.p);C.to_csv(main.R/'nonlinear_comparisons.csv',index=False)
    pd.DataFrame(groupscores).to_csv(main.R/'nonlinear_per_group.csv',index=False)


def staged_length():
    q,raw,obs=main.load('structures');rows=[]
    for pos in main.PRIMARY:
        take=obs[:,pos-1]&(raw[:,pos-1]>0);dd=q[take].reset_index(drop=True);rr=raw[take];df,blocks=main.feature_blocks(dd,rr,pos)
        za=nuisance(df);zt=pd.get_dummies(df[blocks['T'][0]],dtype=float).to_numpy();zc=df[blocks['C'][1]].to_numpy()
        for j,aa in enumerate(main.AA):
            y=(rr[:,pos-1]==j+1).astype(float)
            if min(y.sum(),len(y)-y.sum())<20 or dd.loc[y==1,'citation'].nunique()<10:continue
            for name,z in [('ancestry',za),('ancestry_tetrad',np.column_stack([za,zt])),('ancestry_tetrad_cdr3_composition',np.column_stack([za,zt,zc]))]:
                fit=fixed_effect(df.L.to_numpy()/3,y,z,dd.citation.to_numpy())
                rows.append(dict(position=pos,aa=aa,adjustment=name)|fit)
    T=pd.DataFrame(rows);T['q_joint']=bh(T.p);T.to_csv(main.R/'staged_length_associations.csv',index=False)


def cysteine():
    """Ask if the nonlinear C55 lead is explained by CDR3 cysteine presence alone."""
    results=[];frequencies=[];rng=np.random.default_rng(2401)
    for cohort in ['structures','repertoire']:
        q,raw,obs=main.load(cohort);take=obs[:,54]&(raw[:,54]>0);q=q[take].reset_index(drop=True);raw=raw[take]
        df,blocks=main.feature_blocks(q,raw,55);df['cdr3_has_cysteine']=q.cdr3.str.contains('C').astype(float)
        df['cdr3_cysteine_count']=q.cdr3.str.count('C').astype(float)
        df['cdr3_cysteine_fraction']=df.cdr3_cysteine_count/df.L
        y=(raw[:,54]==main.AA.index('C')+1).astype(int);g=q.group.to_numpy();fold=q.fold.to_numpy();pred=np.zeros(len(q))
        cat=blocks['A'][0]+blocks['T'][0];diagnostics={}
        for label,extra in [('cysteine_presence',['cdr3_has_cysteine']),('cysteine_summary',['cdr3_has_cysteine','cdr3_cysteine_count','cdr3_cysteine_fraction'])]:
            num=blocks['A'][1]+['L']+extra;pred=np.zeros(len(q))
            for f in range(5):
                tr=fold!=f;te=~tr;enc=OrdinalEncoder(handle_unknown='use_encoded_value',unknown_value=-1,max_categories=128)
                xt=np.column_stack([enc.fit_transform(df.loc[tr,cat]),df.loc[tr,num].to_numpy(float)])
                xv=np.column_stack([enc.transform(df.loc[te,cat]),df.loc[te,num].to_numpy(float)])
                model=HistGradientBoostingClassifier(categorical_features=[True]*len(cat)+[False]*len(num),max_iter=120,max_leaf_nodes=7,max_depth=3,
                     min_samples_leaf=20 if cohort=='structures'else 80,l2_regularization=10,learning_rate=.07,early_stopping=False,random_state=20261124)
                model.fit(xt,y[tr],sample_weight=weights(g[tr]));pred[te]=np.clip(model.predict_proba(xv)[:,1],1e-4,1-1e-4)
            diagnostics[label]=pred
        baseline=np.load(main.D/f'{cohort}_site55_C_nonlinear.npz');assert np.array_equal(baseline['y'],y)
        groups,inv=np.unique(g,return_inverse=True);n=np.bincount(inv);G=len(groups)
        allpred={'baseline':baseline['baseline'],**diagnostics,'full_cdr3':baseline['cdr3']}
        losses={name:np.bincount(inv,weights=(y-v)**2)/n for name,v in allpred.items()}
        for before,after in [('baseline','cysteine_presence'),('cysteine_presence','full_cdr3'),('cysteine_presence','cysteine_summary'),('cysteine_summary','full_cdr3')]:
            diff=losses[before]-losses[after];boot=diff[rng.integers(G,size=(6000,G))].mean(1);se=diff.std(ddof=1)/np.sqrt(G)
            p=2*stats.t.sf(abs(diff.mean()/se),G-1)if se>1e-12 else 1.
            results.append(dict(cohort=cohort,before=before,after=after,baseline_brier=losses[before].mean(),new_brier=losses[after].mean(),gain=diff.mean(),
                                relative_gain=diff.mean()/losses[before].mean(),low=np.quantile(boot,.025),high=np.quantile(boot,.975),p=p,positive_groups=int((diff>0).sum()),groups=G))
        for arm in [False,True]:
            m=df.cdr3_has_cysteine.to_numpy().astype(bool)==arm
            frequencies.append(dict(cohort=cohort,cdr3_cysteine=arm,n=int(m.sum()),C55_n=int(y[m].sum()),C55_frequency=y[m].mean(),groups=int(len(set(g[m])))))
        np.savez_compressed(main.D/f'{cohort}_cysteine_presence.npz',y=y,group=g.astype(str),**allpred)
    r=pd.DataFrame(results);r['q_joint']=bh(r.p);r.to_csv(main.R/'cysteine_presence_comparisons.csv',index=False)
    pd.DataFrame(frequencies).to_csv(main.R/'cysteine_presence_frequencies.csv',index=False)
    log(r.to_dict('records'))


def ends():
    """Localize the structural endpoint-block gains; exploratory, not causal."""
    original=main.feature_blocks;main.SETS={'baseline':'ALT','end_model':'ALTE'};rows=[];rng=np.random.default_rng(2441)
    for pos in [42,66]:
        reference=np.load(main.D/f'structures_site{pos}_oof.npz');y=reference['y'];g=reference['group'];groups,inv=np.unique(g,return_inverse=True);n=np.bincount(inv);G=len(groups)
        base_loss=-np.log(reference['A_L_T'][np.arange(len(y)),y]);all_loss=-np.log(reference['A_L_T_E'][np.arange(len(y)),y])
        for mode in ['only','without']:
            for end in ['N1','N2','N3','E1','E2','E3']:
                def selected(q,raw,target):
                    df,blocks=original(q,raw,target);cols=blocks['E'][0]
                    blocks['E']=([end]if mode=='only'else[c for c in cols if c!=end],[])
                    return df,blocks
                main.feature_blocks=selected;tag=f'_{mode}_{end}';main.model_site('structures',pos,tag=tag)
                a=np.load(main.D/f'structures_site{pos}{tag}_oof.npz');p=a['end_model'];loss=-np.log(p[np.arange(len(y)),y])
                delta=(base_loss-loss)if mode=='only'else(loss-all_loss)
                vals=np.bincount(inv,weights=delta)/n;boot=vals[rng.integers(G,size=(6000,G))].mean(1);se=vals.std(ddof=1)/np.sqrt(G)
                pv=2*stats.t.sf(abs(vals.mean()/se),G-1)if se>1e-12 else 1.
                rows.append(dict(position=pos,mode=mode,end=end,gain_or_removal_cost=vals.mean(),low=np.quantile(boot,.025),high=np.quantile(boot,.975),p=pv))
    r=pd.DataFrame(rows);r['q_joint']=bh(r.p);r.to_csv(main.R/'endpoint_localization.csv',index=False)
    main.feature_blocks=original
    descriptive=[]
    for cohort in ['structures','repertoire']:
        q,raw,obs=main.load(cohort)
        for pos,end,offset in [(42,'N1',0),(42,'N2',1),(66,'E1',-1)]:
            valid=obs[:,pos-1]&(raw[:,pos-1]>0);dd=q[valid].copy()
            dd['end_aa']=dd.cdr3.str[offset];dd['site_aa']=[main.AA[x-1]for x in raw[valid,pos-1]]
            for aa,gg in dd.groupby('end_aa'):
                for target in main.AA:
                    descriptive.append(dict(cohort=cohort,position=pos,end=end,end_aa=aa,site_aa=target,
                        n=int((gg.site_aa==target).sum()),denominator=len(gg),frequency=float((gg.site_aa==target).mean()),groups=gg.group.nunique()))
    pd.DataFrame(descriptive).to_csv(main.R/'endpoint_site_frequencies.csv',index=False)


if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('mode',choices=['standalone','nonlinear','staged','cysteine','ends']);args=a.parse_args()
    with threadpool_limits(limits=2):{'standalone':standalone,'nonlinear':nonlinear,'staged':staged_length,'cysteine':cysteine,'ends':ends}[args.mode]()
