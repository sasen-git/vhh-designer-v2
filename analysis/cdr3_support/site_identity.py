"""Three-residue-bin site frequencies and leakage-controlled identity prediction."""
import argparse, hashlib, json, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse, stats
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder, StandardScaler, SplineTransformer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_limits
from common import ROOT, OUT, RESULTS, AA, HALL, weights, log
from controlled_common import DEST, RES, ancestry, nuisance, bh, fixed_effect
from midpoint_models import grouping
from model import split_groups

R=RESULTS/'site_identity';D=OUT/'site_identity';R.mkdir(exist_ok=True);D.mkdir(exist_ok=True)
PRIMARY=[42,52,55,57,66]
LABELS=['9–11','12–14','15–17','18–20','21–23','24–26']
SETS={'prior':'','A':'A','A_L':'AL','A_T':'AT','A_C_E':'ACE','A_L_T':'ALT',
      'A_L_C_E':'ALCE','A_T_C_E':'ATCE','A_L_T_C':'ALTC','A_L_T_E':'ALTE','full':'ALTCE'}
COMPARISONS={'length_over_ancestry':('A','A_L'),'tetrad_over_ancestry':('A','A_T'),
             'cdr3_over_ancestry':('A','A_C_E'),'cdr3_given_length_tetrad':('A_L_T','full'),
             'length_given_cdr3_tetrad':('A_T_C_E','full'),'tetrad_given_length_cdr3':('A_L_C_E','full'),
             'ends_given_composition':('A_L_T_C','full'),'composition_given_ends':('A_L_T_E','full'),
             'length_given_tetrad':('A_T','A_L_T'),'tetrad_given_length':('A_L','A_L_T'),
             'composition_given_length_tetrad':('A_L_T','A_L_T_C'),'ends_given_length_tetrad':('A_L_T','A_L_T_E')}


def prepare():
    s=pd.read_parquet(DEST/'domains.parquet');a=np.load(DEST/'positions.npz')
    assert np.array_equal(a['instance'],s.instance)
    s['group']=grouping(s).astype(str);s['id']=s.instance;s['L']=s.cdr3_length
    s['fold']=-1
    for f,(_,te)in enumerate(GroupKFold(5,shuffle=True,random_state=20261124).split(s,groups=s.group)):
        s.loc[te,'fold']=f
    s.to_parquet(D/'structures.parquet',index=False)
    np.savez_compressed(D/'structures.npz',raw=a['raw'],observed=a['observed'])
    p=ROOT/'data_library/derived/cdr3-prediction-v1';z=np.load(p/'features.npz')
    q=pd.read_parquet(p/'provenance.parquet');assert np.array_equal(z['sequence_id'],q.sequence_id)
    primary=z['primary'];counts=q.loc[primary].programme.value_counts();programmes=set(counts[counts>=1000].index)
    include=primary&q.y.between(9,26).to_numpy()&q.programme.isin(programmes).to_numpy()
    # Remove exact structural CDR3 matches before the broader sequence check.
    overlap=q.cdr3.isin(set(s.cdr3)).to_numpy();freq=include&~overlap
    n=np.load(p/'near_representatives.npz');candidate=freq&n['keep']
    reps=q[candidate].sort_values('sequence_id').groupby('programme',sort=False).head(2000)
    ids=reps.index.to_numpy();raw=z['raw_positions'][ids]
    r=reps.copy();r['id']=r.sequence_id;r['citation']=r.programme;r['group']=r.programme;r['L']=r.y;r['species']='unreported'
    r['fold']=split_groups(r.group.to_numpy())[0]
    r.reset_index(drop=True).to_parquet(D/'repertoire.parquet',index=False)
    np.savez_compressed(D/'repertoire.npz',raw=raw,observed=raw>0,source_index=ids)
    np.savez_compressed(D/'repertoire_frequency_rows.npz',source_index=np.flatnonzero(freq))
    protocol=ROOT/'analysis/cdr3_support/SITE_IDENTITY_PROTOCOL.md'
    meta={'date':'2026-11-24','primary_sites':PRIMARY,'bins':LABELS,'structure_domains':len(s),
          'structure_bins':s.groupby((s.L-9)//3).size().to_dict(),'structure_groups':s.group.nunique(),
          'repertoire_frequency_n':int(freq.sum()),'removed_structural_cdr3_matches':int((include&overlap).sum()),
          'repertoire_prediction_n':len(r),'repertoire_near_candidates':int(candidate.sum()),
          'repertoire_prediction_programmes':r.groupby('programme').size().to_dict(),
          'small_programmes_not_in_benchmark':counts[counts<1000].to_dict(),
          'protocol_sha256':hashlib.sha256(protocol.read_bytes()).hexdigest(),
          'sampling':'up to 2000 minimum-SHA256 near-CDR3 representatives per programme',
          'known_synthetic_programme':'PRJNA756264 (CeVICA), retained and reported separately'}
    (R/'cohorts.json').write_text(json.dumps(meta,indent=2)+'\n');log(meta)


def load(cohort):
    q=pd.read_parquet(D/f'{cohort}.parquet');a=np.load(D/f'{cohort}.npz')
    return q,a['raw'],a['observed']


def frequencies():
    positions=pd.read_csv(RES/'position_eligibility.csv');positions=positions.loc[positions.eligible,'position'].astype(int).tolist()
    allrows=[];contexts=[];by_study=[];rng=np.random.default_rng(20261124)
    for cohort in ['structures','repertoire']:
        if cohort=='structures':q,raw,observed=load(cohort)
        else:
            p=ROOT/'data_library/derived/cdr3-prediction-v1';ids=np.load(D/'repertoire_frequency_rows.npz')['source_index']
            q=pd.read_parquet(p/'provenance.parquet').iloc[ids].copy();q['L']=q.y;q['citation']=q.programme
            raw=np.load(p/'features.npz')['raw_positions'][ids];observed=raw>0
        bins=((q.L.to_numpy()-9)//3).astype(int);groups=q.citation.to_numpy()
        for pos in positions:
            valid=observed[:,pos-1]&(raw[:,pos-1]>0)
            for bi,label in enumerate(LABELS):
                m=valid&(bins==bi);y=raw[m,pos-1];pub,inv=np.unique(groups[m],return_inverse=True);G=len(pub)
                if not len(y):continue
                mat=np.bincount(inv*20+y-1,minlength=G*20).reshape(G,20);frac=mat/mat.sum(1)[:,None]
                count=mat.sum(0);balanced=frac.mean(0);low=np.full(20,np.nan);high=low.copy()
                if pos in PRIMARY:
                    boot=rng.multinomial(G,np.full(G,1/G),size=2000)@frac/G
                    low,high=np.quantile(boot,[.025,.975],axis=0)
                for j,aa in enumerate(AA):
                    allrows.append(dict(cohort=cohort,position=pos,bin=label,bin_index=bi,aa=aa,n=int(count[j]),denominator=len(y),
                         total_bin_domains=int((bins==bi).sum()),missing_unknown_n=int(((bins==bi)&~valid).sum()),
                         frequency=count[j]/len(y),studies=G,studies_with_aa=int((mat[:,j]>0).sum()),
                         equal_study_frequency=balanced[j],equal_study_low=low[j],equal_study_high=high[j]))
                    if pos in PRIMARY:
                        for k,study in enumerate(pub):
                            by_study.append(dict(cohort=cohort,position=pos,bin=label,aa=aa,study=study,n=int(mat[k,j]),denominator=int(mat[k].sum()),frequency=frac[k,j]))
            if pos in PRIMARY:
                others=[p for p in HALL if p!=pos]
                context=np.array([''.join(AA[int(a)-1] if a else '-' for a in rr) for rr in raw[:,np.array(others)-1]])
                df=pd.DataFrame({'context':context[valid],'bin_index':bins[valid],'aa':[AA[int(a)-1]for a in raw[valid,pos-1]],'study':groups[valid]})
                den=df.groupby(['context','bin_index']).size();cnt=df.groupby(['context','bin_index','aa']).agg(n=('aa','size'),studies_with_aa=('study','nunique'))
                for key,z in cnt.iterrows():
                    contexts.append(dict(cohort=cohort,position=pos,context_positions='/'.join(map(str,others)),context=key[0],bin_index=key[1],bin=LABELS[key[1]],aa=key[2],n=int(z.n),denominator=int(den.loc[key[:2]]),frequency=z.n/den.loc[key[:2]],studies_with_aa=int(z.studies_with_aa)))
            log(f'Frequencies {cohort} site {pos}') if pos in PRIMARY else None
    pd.DataFrame(allrows).to_csv(R/'length_bin_amino_acids.csv',index=False)
    pd.DataFrame(contexts).to_csv(R/'length_tetrad_context_frequencies.csv',index=False)
    pd.DataFrame(by_study).to_csv(R/'length_bin_amino_acids_by_study.csv.gz',index=False)


def feature_blocks(q,raw,pos):
    df=q[['L','species']].reset_index(drop=True).copy()
    for k,v in ancestry(raw,exclude=[pos]).items():df[k]=v
    others=[p for p in HALL if p!=pos]
    for p in others:df[f'T{p}']=[AA[int(v)-1] if v else '-' for v in raw[:,p-1]]
    df['Tjoint']=df[[f'T{p}'for p in others]].agg('/'.join,axis=1)
    for a in AA:df['C'+a]=[s.count(a)/len(s)for s in q.cdr3]
    for k in range(3):
        df[f'N{k+1}']=[s[k]for s in q.cdr3];df[f'E{k+1}']=[s[-1-k]for s in q.cdr3]
    blocks={'A':(['species','V_proxy','J_proxy'],['V_mismatches','J_mismatches']),
            'T':([f'T{p}'for p in others]+['Tjoint'],[]),'C':([],['C'+a for a in AA]),
            'E':([f'N{k}'for k in range(1,4)]+[f'E{k}'for k in range(1,4)],[])}
    assert f'T{pos}' not in sum([b[0]+b[1]for b in blocks.values()],[])
    return df,blocks


def model_site(cohort,pos,C=.1,tag=''):
    cache=D/f'{cohort}_site{pos}{tag}_oof.npz'
    if cache.exists():return
    q,raw,observed=load(cohort);take=observed[:,pos-1]&(raw[:,pos-1]>0);q=q[take].reset_index(drop=True);raw=raw[take]
    df,blocks=feature_blocks(q,raw,pos);y=raw[:,pos-1].astype(int)-1;g=q.group.to_numpy();fold=q.fold.to_numpy()
    predictions={name:np.full((len(q),20),np.nan)for name in SETS};warn=[]
    for f in sorted(set(fold)):
        tr=fold!=f;te=~tr;w=weights(g[tr]);enc={}
        for key,(cat,num)in blocks.items():
            trans=ColumnTransformer([('cat',OneHotEncoder(handle_unknown='ignore'),cat),('num',StandardScaler(),num)],sparse_threshold=1)
            enc[key]=(sparse.csr_matrix(trans.fit_transform(df.loc[tr])),sparse.csr_matrix(trans.transform(df.loc[te])))
        spl=SplineTransformer(knots=np.array([9,12,15,18,21,24,26]).reshape(-1,1),degree=2,include_bias=False,extrapolation='linear')
        sc=StandardScaler();enc['L']=(sparse.csr_matrix(sc.fit_transform(spl.fit_transform(df.loc[tr,['L']]))),sparse.csr_matrix(sc.transform(spl.transform(df.loc[te,['L']]))))
        prior=np.bincount(y[tr],weights=w,minlength=20);prior=prior/prior.sum()
        for name,keys in SETS.items():
            if not keys or len(np.unique(y[tr]))<2:p=np.tile(prior,(te.sum(),1))
            else:
                xt=sparse.hstack([enc[k][0]for k in keys],format='csr');xv=sparse.hstack([enc[k][1]for k in keys],format='csr')
                model=LogisticRegression(C=C,solver='lbfgs',max_iter=2000,tol=1e-5)
                with warnings.catch_warnings(record=True)as ws:
                    warnings.simplefilter('always',ConvergenceWarning);model.fit(xt,y[tr],sample_weight=w)
                if ws:warn += [dict(fold=int(f),model=name,message=str(v.message))for v in ws]
                p=np.zeros((te.sum(),20));p[:,model.classes_]=model.predict_proba(xv)
            predictions[name][te]=.99*p+.01/20
        log(f'{cohort} position {pos} fold {f} complete')
    assert all(np.isfinite(p).all() and np.allclose(p.sum(1),1)for p in predictions.values())
    np.savez_compressed(cache,y=y,group=g.astype(str),fold=fold,id=q.id.to_numpy(dtype=str),**{k:v.astype(np.float32)for k,v in predictions.items()})
    (D/f'{cohort}_site{pos}{tag}_warnings.json').write_text(json.dumps(warn,indent=2))


def collect():
    scores=[];pergroup=[];comparisons=[];rng=np.random.default_rng(20261124)
    for cohort in ['structures','repertoire']:
        for pos in PRIMARY:
            path=D/f'{cohort}_site{pos}_oof.npz'
            if not path.exists():continue
            a=np.load(path);y=a['y'];g=a['group'];groups,inv=np.unique(g,return_inverse=True);n=np.bincount(inv);G=len(groups)
            draws=rng.integers(G,size=(6000,G));losses={}
            for name in SETS:
                p=a[name].astype(float);loss=-np.log(p[np.arange(len(y)),y]);brier=(p*p).sum(1)-2*p[np.arange(len(y)),y]+1;acc=(p.argmax(1)==y).astype(float)
                by=np.bincount(inv,weights=loss)/n;losses[name]=by
                scores.append(dict(cohort=cohort,position=pos,model=name,n=len(y),groups=G,log_loss=by.mean(),
                          brier=np.mean(np.bincount(inv,weights=brier)/n),accuracy=np.mean(np.bincount(inv,weights=acc)/n),
                          pooled_accuracy=acc.mean()))
                for k,group in enumerate(groups):pergroup.append(dict(cohort=cohort,position=pos,model=name,group=group,n=int(n[k]),log_loss=by[k]))
            for name,(before,after)in COMPARISONS.items():
                delta=losses[before]-losses[after];boot=delta[draws].mean(1);se=delta.std(ddof=1)/np.sqrt(G);p=float(2*stats.t.sf(abs(delta.mean()/se),G-1))if se>1e-12 else 1.
                comparisons.append(dict(cohort=cohort,position=pos,comparison=name,before=before,after=after,groups=G,gain_nats=delta.mean(),
                           relative_loss_reduction=delta.mean()/losses[before].mean(),low=np.quantile(boot,.025),high=np.quantile(boot,.975),
                           positive_groups=int((delta>0).sum()),p=p))
    S=pd.DataFrame(scores);S.to_csv(R/'prediction_scores.csv',index=False)
    pd.DataFrame(pergroup).to_csv(R/'prediction_per_group.csv',index=False)
    C=pd.DataFrame(comparisons)
    if len(C):
        C['q_joint']=bh(C.p)
        for cohort,ix in C.groupby('cohort').groups.items():C.loc[ix,'q_within_cohort']=bh(C.loc[ix,'p'])
        C.to_csv(R/'prediction_comparisons.csv',index=False)


def models(cohort):
    with threadpool_limits(limits=2):
        for pos in PRIMARY:
            started=time.time();model_site(cohort,pos);collect();log(f'{cohort} site {pos}: {time.time()-started:.1f}s')


def residual_scan():
    """All eligible AA outcomes, with fixed study effects and full family correction.

    Cache common nuisance projection per site/block. Each test is a separate
    one-exposure association; it does not condition on the other CDR3 predictors.
    """
    q,raw,observed=load('structures');positions=pd.read_csv(RES/'position_eligibility.csv');positions=positions.loc[positions.eligible,'position'].astype(int).tolist();rows=[]
    for pos in positions:
        valid=observed[:,pos-1]&(raw[:,pos-1]>0);dd=q[valid].reset_index(drop=True);rr=raw[valid];df,blocks=feature_blocks(dd,rr,pos)
        # Target AA selection is a declared minimum-support filter, not a p-value filter.
        outcomes=[]
        for j,a in enumerate(AA):
            y=rr[:,pos-1]==j+1
            if min(y.sum(),(~y).sum())>=20 and dd.loc[y,'citation'].nunique()>=10:outcomes.append((a,y.astype(float)))
        if not outcomes:continue
        z=np.column_stack([nuisance(df),pd.get_dummies(df[blocks['T'][0]],dtype=float).to_numpy()])
        length_z=SplineTransformer(knots=np.array([9,12,15,18,21,24,26]).reshape(-1,1),degree=2,include_bias=False).fit_transform(df[['L']])
        sets=[('length',[('CDR3 length +3 aa',df.L.to_numpy()/3)],z),
              ('composition',[(a+' fraction +10pp',df['C'+a].to_numpy()*10)for a in AA],np.column_stack([z,length_z]))]
        ends=[]
        for column in blocks['E'][0]:
            for aa in AA:
                mask=(df[column]==aa).to_numpy();n=mask.sum()
                if min(n,len(df)-n)>=20 and dd.loc[mask,'citation'].nunique()>=10:ends.append((column+'='+aa,mask.astype(float)))
        sets.append(('ends',ends,np.column_stack([z,length_z])))
        for kind,predictors,zz in sets:
            if not predictors:continue
            # Residualization once, followed by publication-clustered univariate fits.
            allg=dd.citation.to_numpy();_,ii,nn=np.unique(allg,return_inverse=True,return_counts=True);keep=nn[ii]>=2
            g=allg[keep];pub,ii,nn=np.unique(g,return_inverse=True,return_counts=True);G=len(pub);N=len(g)
            Y=np.column_stack([y for _,y in outcomes])[keep];X=np.column_stack([x for _,x in predictors])[keep];Z=zz[keep]
            def dm(a):
                sums=np.zeros((G,a.shape[1]));np.add.at(sums,ii,a);return a-sums[ii]/nn[ii,None]
            xd,yd,zd=dm(X),dm(Y),dm(Z);u,s,_=np.linalg.svd(zd,full_matrices=False);rank=int((s>max(zd.shape)*np.finfo(float).eps*s[0]).sum())if len(s)else 0
            Q=u[:,:rank];xr=xd-Q@(Q.T@xd);yr=yd-Q@(Q.T@yd);dfres=N-G-rank-1
            for j,(feature,original_x)in enumerate(predictors):
                den=xr[:,j]@xr[:,j];active=int((np.bincount(ii,weights=xd[:,j]**2)>1e-6).sum());estimable=den>1e-8 and dfres>=8
                for k,(aa,original_y)in enumerate(outcomes):
                    yvary=np.bincount(ii,weights=yd[:,k]**2)>1e-6
                    xvary=np.bincount(ii,weights=xd[:,j]**2)>1e-6
                    rec=dict(position=pos,aa=aa,predictor=feature,kind=kind,n=len(dd),aa_n=int(original_y.sum()),publication_groups=dd.citation.nunique(),n_fit=N,
                             contributing_publications=active,outcome_varying_publications=int(yvary.sum()),jointly_varying_publications=int((xvary&yvary).sum()),estimable=estimable,residual_df=dfres)
                    if estimable:
                        effect=xr[:,j]@yr[:,k]/den;residual=yr[:,k]-effect*xr[:,j];sc=np.bincount(ii,weights=xr[:,j]*residual,minlength=G)
                        se=np.sqrt(G/(G-1)*(N-1)/dfres*(sc@sc))/den;df_t=max(1,active-1);crit=stats.t.ppf(.975,df_t)
                        pv=2*stats.t.sf(abs(effect/se),df_t)if se>1e-12 else (0. if abs(effect)>1e-10 else 1.)
                        rec.update(effect=effect,se=se,low=effect-crit*se,high=effect+crit*se,p=pv)
                    rows.append(rec)
        if pos in PRIMARY:log(f'Controlled identity scan site {pos}: {len(rows)} cumulative tests')
    T=pd.DataFrame(rows);T['q_joint']=bh(T.p);T['supported']=(T.q_joint<.05)&(T.contributing_publications>=8)&(T.jointly_varying_publications>=8)
    T.to_csv(R/'controlled_identity_associations.csv',index=False)
    log({'identity_tests':len(T),'supported':int(T.supported.sum()),'top':T[T.supported].sort_values('q_joint').head(12).to_dict('records')})


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['prepare','frequencies','structures','repertoire','scan','collect']);args=p.parse_args()
    with threadpool_limits(limits=1):
        if args.mode in ['structures','repertoire']:models(args.mode)
        else:{'prepare':prepare,'frequencies':frequencies,'scan':residual_scan,'collect':collect}[args.mode]()
