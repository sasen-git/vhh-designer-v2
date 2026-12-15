"""Tetrad-stratified identity atlas and study-held-out prediction at 55/57/66.

Exploratory extension of site_identity.py. Fixed existing cohorts and folds;
no hyperparameter search or outcome-driven choice of tetrads.
"""
import argparse, json, warnings
import numpy as np
import pandas as pd
from scipy import sparse, stats
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder, StandardScaler, SplineTransformer
from sklearn.linear_model import LogisticRegression
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_limits
import site_identity as old
from common import AA, HALL, ROOT, weights, log
from controlled_common import bh, nuisance, fixed_effect

R=old.RESULTS/'tetrad_site_identity'; R.mkdir(exist_ok=True)
D=old.OUT/'tetrad_site_identity'; D.mkdir(exist_ok=True)
SITES=[55,57,66]
SYNTHETIC='PRJNA756264'
SETS={'prior':'','L':'L','C_E':'CE','A':'A','A_L':'AL','A_C_E':'ACE','full':'ALCE'}
PAIRS={'length_unadjusted':('prior','L'),'cdr3_unadjusted':('prior','C_E'),
       'ancestry_within_tetrad':('prior','A'),'length_given_ancestry':('A','A_L'),
       'cdr3_given_ancestry_length':('A_L','full')}


def tetrads(raw):
    return np.array([''.join(AA[int(v)-1] if v else '-' for v in rr)
                     for rr in raw[:,np.array(HALL)-1]])


def frequency_cohort(cohort):
    if cohort=='structures': return old.load(cohort)
    root=ROOT/'data_library/derived/cdr3-prediction-v1'
    ix=np.load(old.D/'repertoire_frequency_rows.npz')['source_index']
    q=pd.read_parquet(root/'provenance.parquet').iloc[ix].reset_index(drop=True)
    q['L']=q.y; q['citation']=q.programme; q['id']=q.sequence_id
    raw=np.load(root/'features.npz')['raw_positions'][ix]
    return q,raw,raw>0


def paired(delta,baseline,rng):
    delta=np.asarray(delta,float); G=len(delta)
    draws=rng.integers(G,size=(4000,G)); boot=delta[draws].mean(1)
    se=delta.std(ddof=1)/np.sqrt(G) if G>1 else np.nan
    p=float(2*stats.t.sf(abs(delta.mean()/se),G-1)) if se>1e-12 else 1.
    return dict(groups=G,gain_nats=float(delta.mean()),relative_gain=float(delta.mean()/baseline),
                low=float(np.quantile(boot,.025)),high=float(np.quantile(boot,.975)),
                positive_groups=int((delta>0).sum()),p=p)


def atlas():
    """All exact valid tetrads; sparse tables omit zero AA cells explicitly."""
    summary=[]; freq=[]; groupfreq=[]; motif=[]; cysteine=[]; meta={}; rng=np.random.default_rng(20261124)
    for cohort in ['structures','repertoire']:
        q,raw,obs=frequency_cohort(cohort); ts=tetrads(raw); valid=np.char.find(ts,'-')<0
        q=q.copy(); q['tetrad']=ts; q['bin_index']=((q.L-9)//3).astype(int)
        meta[cohort]=dict(input_n=len(q),valid_tetrad_n=int(valid.sum()),unknown_tetrad_n=int((~valid).sum()),
                          exact_tetrads=int(len(set(ts[valid]))),study_groups=int(q.citation.nunique()))
        for t,idx in q[valid].groupby('tetrad').groups.items():
            # Structural q may retain an external index: row selection is positional.
            ix=q.index.get_indexer(idx); qq=q.iloc[ix]; rr=raw[ix]; oo=obs[ix]
            summary.append(dict(cohort=cohort,tetrad=t,n=len(ix),studies=qq.citation.nunique(),
                 length_median=qq.L.median(),length_min=qq.L.min(),length_max=qq.L.max(),
                 synthetic_n=int((qq.citation==SYNTHETIC).sum()),
                 largest_study_fraction=qq.citation.value_counts().max()/len(qq)))
            for pos in SITES:
                take=oo[:,pos-1]&(rr[:,pos-1]>0); dd=qq[take]; yy=rr[take,pos-1].astype(int)-1
                for bi in [-1]+list(range(6)):
                    m=np.ones(len(dd),bool) if bi==-1 else dd.bin_index.to_numpy()==bi
                    if not m.any():continue
                    labels,inv=np.unique(dd.citation.to_numpy()[m],return_inverse=True); G=len(labels)
                    mat=np.bincount(inv*20+yy[m],minlength=G*20).reshape(G,20); den=mat.sum(1); fractions=mat/den[:,None]
                    counts=mat.sum(0); balanced=fractions.mean(0); low=np.full(20,np.nan); high=low.copy()
                    # Intervals only when at least 3 studies and 20 target observations.
                    if G>=3 and m.sum()>=20:
                        boot=rng.multinomial(G,np.full(G,1/G),size=1500)@fractions/G
                        low,high=np.quantile(boot,[.025,.975],axis=0)
                    no_syn=labels!=SYNTHETIC
                    for j,a in enumerate(AA):
                        if counts[j]==0:continue
                        freq.append(dict(cohort=cohort,tetrad=t,position=pos,bin_index=bi,
                            bin='All 9–26' if bi==-1 else old.LABELS[bi],aa=a,n=int(counts[j]),denominator=int(m.sum()),
                            studies=G,studies_with_aa=int((mat[:,j]>0).sum()),frequency=counts[j]/m.sum(),
                            equal_study_frequency=balanced[j],equal_study_low=low[j],equal_study_high=high[j],
                            no_cevica_equal_study_frequency=fractions[no_syn,j].mean() if no_syn.any() else np.nan,
                            study_min=float(fractions[:,j].min()),study_max=float(fractions[:,j].max())))
                        if bi==-1 or (len(ix)>=100 and G>=3):
                            for k,study in enumerate(labels):
                                groupfreq.append(dict(cohort=cohort,tetrad=t,position=pos,bin_index=bi,study=study,
                                     aa=a,n=int(mat[k,j]),denominator=int(den[k]),frequency=float(fractions[k,j])))
                if pos==55:
                    has=dd.cdr3.str.contains('C').to_numpy()
                    for arm in [False,True]:
                        m=has==arm
                        if not m.any():continue
                        _,iv=np.unique(dd.citation.to_numpy()[m],return_inverse=True); den=np.bincount(iv)
                        frac=np.bincount(iv,weights=yy[m]==AA.index('C'))/den
                        cysteine.append(dict(cohort=cohort,tetrad=t,cdr3_has_C=arm,n=int(m.sum()),groups=len(den),
                            C55_n=int((yy[m]==AA.index('C')).sum()),frequency=float((yy[m]==AA.index('C')).mean()),
                            equal_study_frequency=float(frac.mean())))
            take=np.all(oo[:,np.array(SITES)-1]&(rr[:,np.array(SITES)-1]>0),axis=1)
            trip=[''.join(AA[v-1] for v in a) for a in rr[take][:,np.array(SITES)-1]]
            d=pd.DataFrame({'triplet':trip,'study':qq.loc[take,'citation'].to_numpy()})
            total=d.groupby('study').size()
            for tr,gg in d.groupby('triplet'):
                by=gg.groupby('study').size().reindex(total.index,fill_value=0)
                motif.append(dict(cohort=cohort,tetrad=t,triplet=tr,n=len(gg),denominator=len(d),studies=len(total),
                    studies_with_triplet=gg.study.nunique(),frequency=len(gg)/len(d),equal_study_frequency=(by/total).mean()))
        log(f'Atlas {cohort}: {meta[cohort]}')
    pd.DataFrame(summary).to_csv(R/'tetrad_coverage.csv',index=False)
    pd.DataFrame(freq).to_csv(R/'tetrad_length_amino_acids.csv.gz',index=False)
    pd.DataFrame(groupfreq).to_csv(R/'tetrad_amino_acids_by_study.csv.gz',index=False)
    pd.DataFrame(motif).to_csv(R/'tetrad_55_57_66_triplets.csv.gz',index=False)
    pd.DataFrame(cysteine).to_csv(R/'tetrad_cysteine_frequencies.csv',index=False)
    (R/'cohorts.json').write_text(json.dumps(meta,indent=2)+'\n')


def eligible(q,raw):
    q=q.copy(); q['tetrad']=tetrads(raw)
    g=q[~q.tetrad.str.contains('-')].groupby('tetrad').agg(n=('id','size'),groups=('group','nunique'))
    structural='instance' in q.columns
    return g[(g.n>=(40 if structural else 200))&(g.groups>=(10 if structural else 5))].sort_values('n',ascending=False)


def within_models():
    """Fit separate models within each supported exact tetrad, same frozen folds."""
    warnings_out=[]; eligibility=[]
    for cohort in ['structures','repertoire']:
        q,raw,obs=old.load(cohort); ts=tetrads(raw); contexts=eligible(q,raw)
        for t,row in contexts.iterrows(): eligibility.append(dict(cohort=cohort,tetrad=t,**row.to_dict()))
        for pos in SITES:
            valid=obs[:,pos-1]&(raw[:,pos-1]>0)&(np.char.find(ts,'-')<0)
            qq=q[valid].reset_index(drop=True); rr=raw[valid]; tt=ts[valid]
            frame,blocks=old.feature_blocks(qq,rr,pos)
            for t in contexts.index:
                cache=D/f'{cohort}_{t}_site{pos}.npz'
                if cache.exists():continue
                m=tt==t; df=frame[m].reset_index(drop=True); dd=qq[m].reset_index(drop=True)
                y=rr[m,pos-1].astype(int)-1; fold=dd.fold.to_numpy(); group=dd.group.to_numpy()
                pp={name:np.full((len(y),20),np.nan) for name in SETS}
                for f in sorted(set(fold)):
                    tr=fold!=f; te=~tr; w=weights(group[tr]); enc={}
                    assert not set(group[tr])&set(group[te])
                    for key in ['A','C','E']:
                        cat,num=blocks[key]
                        trans=ColumnTransformer([('cat',OneHotEncoder(handle_unknown='ignore'),cat),('num',StandardScaler(),num)],sparse_threshold=1)
                        enc[key]=(sparse.csr_matrix(trans.fit_transform(df.loc[tr])),sparse.csr_matrix(trans.transform(df.loc[te])))
                    spl=SplineTransformer(knots=np.array([9,12,15,18,21,24,26])[:,None],degree=2,include_bias=False,extrapolation='linear'); sc=StandardScaler()
                    enc['L']=(sparse.csr_matrix(sc.fit_transform(spl.fit_transform(df.loc[tr,['L']]))),sparse.csr_matrix(sc.transform(spl.transform(df.loc[te,['L']]))))
                    prior=np.bincount(y[tr],weights=w,minlength=20); prior=prior/prior.sum()
                    for name,keys in SETS.items():
                        if not keys or len(set(y[tr]))<2:p=np.tile(prior,(te.sum(),1))
                        else:
                            xt=sparse.hstack([enc[k][0] for k in keys],format='csr'); xv=sparse.hstack([enc[k][1] for k in keys],format='csr')
                            model=LogisticRegression(C=.1,solver='lbfgs',max_iter=2000,tol=1e-5)
                            with warnings.catch_warnings(record=True) as ws:
                                warnings.simplefilter('always',ConvergenceWarning); model.fit(xt,y[tr],sample_weight=w)
                            warnings_out.extend([dict(cohort=cohort,tetrad=t,position=pos,fold=int(f),model=name,message=str(a.message)) for a in ws])
                            p=np.zeros((te.sum(),20)); p[:,model.classes_]=model.predict_proba(xv)
                        pp[name][te]=.99*p+.01/20
                assert all(np.isfinite(p).all() and np.allclose(p.sum(1),1) for p in pp.values())
                np.savez_compressed(cache,y=y,fold=fold,group=group.astype(str),id=dd.id.to_numpy(dtype=str),**{k:v.astype(np.float32)for k,v in pp.items()})
                log(f'Within-tetrad models: {cohort} {t} {pos}, n={len(y)}')
    pd.DataFrame(eligibility).to_csv(R/'within_tetrad_eligibility.csv',index=False)
    (R/'model_warnings.json').write_text(json.dumps(warnings_out,indent=2)+'\n')


def collect():
    rng=np.random.default_rng(20261124); scores=[]; comparisons=[]; bygroup=[]; acc=[]
    for fn in sorted(D.glob('*_site*.npz')):
        cohort,t,ps=fn.stem.split('_'); pos=int(ps[4:]); z=np.load(fn); y=z['y']; gg=z['group']
        groups,inv=np.unique(gg,return_inverse=True); n=np.bincount(inv); by={}
        for name in SETS:
            p=z[name].astype(float); loss=-np.log(p[np.arange(len(y)),y]); brier=(p*p).sum(1)-2*p[np.arange(len(y)),y]+1
            correct=(p.argmax(1)==y).astype(float); by[name]=np.bincount(inv,weights=loss)/n
            accuracy=np.bincount(inv,weights=correct)/n
            scores.append(dict(cohort=cohort,tetrad=t,position=pos,model=name,n=len(y),groups=len(groups),
                log_loss=by[name].mean(),brier=np.mean(np.bincount(inv,weights=brier)/n),accuracy=accuracy.mean()))
            for i,group in enumerate(groups):bygroup.append(dict(cohort=cohort,tetrad=t,position=pos,model=name,group=group,n=int(n[i]),log_loss=by[name][i],accuracy=accuracy[i]))
        for label,(before,after) in PAIRS.items():
            for sensitivity in ['all','without_cevica'] if cohort=='repertoire' else ['all']:
                m=groups!=SYNTHETIC if sensitivity!='all' else np.ones(len(groups),bool)
                comparisons.append(dict(cohort=cohort,tetrad=t,position=pos,comparison=label,sensitivity=sensitivity,before=before,after=after,
                         **paired((by[before]-by[after])[m],by[before][m].mean(),rng)))
    pd.DataFrame(scores).to_csv(R/'within_tetrad_prediction_scores.csv',index=False)
    pd.DataFrame(bygroup).to_csv(R/'within_tetrad_prediction_per_group.csv',index=False)
    c=pd.DataFrame(comparisons); c['q_joint']=np.nan
    for sensitivity,ix in c.groupby('sensitivity').groups.items(): c.loc[ix,'q_joint']=bh(c.loc[ix,'p'])
    c.to_csv(R/'within_tetrad_prediction_comparisons.csv',index=False)
    # Reuse previous global cross-validated predictions, stratify held-out scores.
    gs=[]; gc=[]; per=[]
    for cohort in ['structures','repertoire']:
        q,raw,obs=old.load(cohort)
        for pos in SITES:
            valid=obs[:,pos-1]&(raw[:,pos-1]>0); ts=tetrads(raw[valid]); qv=q[valid].reset_index(drop=True)
            a=np.load(old.D/f'{cohort}_site{pos}_standalone_oof.npz'); b=np.load(old.D/f'{cohort}_site{pos}_oof.npz')
            assert np.array_equal(a['id'],qv.id.astype(str)) and np.array_equal(a['id'],b['id'])
            y=a['y']; g=a['group']; pred={k:a[k]for k in ['prior','T']}; pred.update({k:b[k]for k in ['A','A_T','A_L','A_L_T']})
            for t in ['ALL']+eligible(q,raw).index.tolist():
                m=np.ones(len(y),bool) if t=='ALL' else ts==t
                for sensitivity in ['all','without_cevica'] if cohort=='repertoire' else ['all']:
                    take=m&(g!=SYNTHETIC) if sensitivity!='all' else m
                    groups,inv=np.unique(g[take],return_inverse=True); n=np.bincount(inv); losses={}
                    for name,pr in pred.items():
                        p=pr[take].astype(float); yy=y[take]; loss=-np.log(p[np.arange(len(yy)),yy]); correct=(p.argmax(1)==yy).astype(float)
                        losses[name]=np.bincount(inv,weights=loss)/n; accuracy=np.bincount(inv,weights=correct)/n
                        boot=accuracy[rng.integers(len(groups),size=(4000,len(groups)))].mean(1)
                        gs.append(dict(cohort=cohort,tetrad=t,position=pos,model=name,sensitivity=sensitivity,n=len(yy),groups=len(groups),
                            log_loss=losses[name].mean(),accuracy=accuracy.mean(),accuracy_low=np.quantile(boot,.025),accuracy_high=np.quantile(boot,.975)))
                        if t=='ALL':
                            for i,group in enumerate(groups):per.append(dict(cohort=cohort,position=pos,model=name,sensitivity=sensitivity,group=group,log_loss=losses[name][i],accuracy=accuracy[i]))
                    if t=='ALL':
                        for label,(before,after) in {'tetrad_alone':('prior','T'),'tetrad_after_ancestry':('A','A_T'),'tetrad_after_ancestry_length':('A_L','A_L_T')}.items():
                            gc.append(dict(cohort=cohort,position=pos,comparison=label,sensitivity=sensitivity,**paired(losses[before]-losses[after],losses[before].mean(),rng)))
    pd.DataFrame(gs).to_csv(R/'global_prediction_stratified_scores.csv',index=False)
    c=pd.DataFrame(gc); c['q_joint']=np.nan
    for sensitivity,ix in c.groupby('sensitivity').groups.items():c.loc[ix,'q_joint']=bh(c.loc[ix,'p'])
    c.to_csv(R/'global_prediction_comparisons.csv',index=False)
    pd.DataFrame(per).to_csv(R/'global_prediction_per_group.csv',index=False)


def associations():
    """Exploratory within-tetrad, within-study AA length and CDR3-C associations.

Uses the near-CDR3 representative MODEL cohort, not the much larger atlas.
Ancestry excludes the target. Cluster t inference is exploratory with 13 studies.
"""
    rows=[]
    for cohort in ['structures','repertoire']:
        q,raw,obs=old.load(cohort); ts=tetrads(raw); contexts=eligible(q,raw)
        for pos in SITES:
            valid=obs[:,pos-1]&(raw[:,pos-1]>0); qq=q[valid].reset_index(drop=True); rr=raw[valid]; tt=ts[valid]
            frame,blocks=old.feature_blocks(qq,rr,pos)
            for t in contexts.index:
                take=tt==t; df=frame[take].reset_index(drop=True); dd=qq[take].reset_index(drop=True); y=rr[take,pos-1]-1
                hasC=dd.cdr3.str.contains('C').astype(float).to_numpy(); z=nuisance(df); group=dd.group.to_numpy()
                for j,aa in enumerate(AA):
                    outcome=(y==j).astype(float)
                    if min(outcome.sum(),len(y)-outcome.sum())<20:continue
                    for label,x,zz in [('length_per_3aa',df.L.to_numpy()/3,z),('length_per_3aa_given_CDR3_C',df.L.to_numpy()/3,np.column_stack([z,hasC]))]:
                        fit=fixed_effect(x,outcome,zz,group)
                        if not fit.get('estimable',False):continue
                        varying=pd.DataFrame({'g':group,'x':x,'y':outcome}).groupby('g').agg(x=('x','nunique'),y=('y','nunique'))
                        support=int(((varying.x>1)&(varying.y>1)).sum())
                        rows.append(dict(cohort=cohort,tetrad=t,position=pos,aa=aa,predictor=label,jointly_varying_groups=support,**fit))
                if pos==55 and min((y==AA.index('C')).sum(),(y!=AA.index('C')).sum())>=20:
                    spl=SplineTransformer(knots=np.array([9,12,15,18,21,24,26])[:,None],degree=2,include_bias=False).fit_transform(df[['L']])
                    outcome=(y==AA.index('C')).astype(float); fit=fixed_effect(hasC,outcome,np.column_stack([z,spl]),group)
                    if fit.get('estimable',False):
                        varying=pd.DataFrame({'g':group,'x':hasC,'y':outcome}).groupby('g').agg(x=('x','nunique'),y=('y','nunique'))
                        rows.append(dict(cohort=cohort,tetrad=t,position=pos,aa='C',predictor='CDR3_has_C_given_length',jointly_varying_groups=int(((varying.x>1)&(varying.y>1)).sum()),**fit))
            log(f'Conditional associations: {cohort} {pos}')
    c=pd.DataFrame(rows); c['q_joint']=bh(c.p); c['adequate_group_overlap']=c.jointly_varying_groups>=5
    c.to_csv(R/'within_tetrad_conditional_associations.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('mode',choices=['atlas','models','collect','associations']); arg=p.parse_args()
    with threadpool_limits(limits=2): {'atlas':atlas,'models':within_models,'collect':collect,'associations':associations}[arg.mode]()
