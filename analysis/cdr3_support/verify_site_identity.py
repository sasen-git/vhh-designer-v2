"""Independent alignment, leakage, grouping, count and statistic checks."""
import hashlib,json
import numpy as np
import pandas as pd
from sklearn.preprocessing import SplineTransformer
from threadpoolctl import threadpool_limits
import site_identity as main
from controlled_common import RES,nuisance,fixed_effect,bh

checks=[]
def check(name,ok,detail=None):
    checks.append(dict(check=name,passed=bool(ok),detail=detail))
    if not ok:raise AssertionError(name+': '+str(detail))


def run():
    freq=pd.read_csv(main.R/'length_bin_amino_acids.csv')
    for cohort in ['structures','repertoire']:
        f=freq[freq.cohort==cohort]
        check(cohort+' all 107 sites in six bins',len(f)==107*6*20)
        for key,g in f.groupby(['position','bin_index']):
            check(f'{cohort} frequency identities {key}',g.n.sum()==g.denominator.iloc[0] and np.isclose(g.frequency.sum(),1) and np.isclose(g.equal_study_frequency.sum(),1))
            check(f'{cohort} missingness accounting {key}',g.denominator.iloc[0]+g.missing_unknown_n.iloc[0]==g.total_bin_domains.iloc[0])
    old=pd.read_csv(RES/'site_composition.csv',dtype={'position':str});old=old[(old.kind=='aa')&old.value.isin(list(main.AA))&old.position.str.isdigit()].copy();old['position']=old.position.astype(int)
    new=freq[freq.cohort=='structures'].groupby(['position','aa']).n.sum().rename('new_n').reset_index()
    paired=new.merge(old,left_on=['position','aa'],right_on=['position','value'],validate='one_to_one')
    check('Rebinning preserves all original recognized-AA totals',np.array_equal(paired.new_n,paired.n))
    scores=pd.read_csv(main.R/'prediction_scores.csv')
    for cohort in ['structures','repertoire']:
        q,raw,obs=main.load(cohort)
        check(cohort+' group/fold disjointness',q.groupby('group').fold.nunique().max()==1)
        check(cohort+' identical CDR3/fold disjointness',q.groupby('cdr3').fold.nunique().max()==1)
        check(cohort+' exact CDR3 lengths',np.array_equal(q.L,q.cdr3.str.len()))
        for pos in main.PRIMARY:
            f,_=main.feature_blocks(q,raw,pos);changed=raw.copy();changed[:,pos-1]=changed[:,pos-1]%20+1;f2,_=main.feature_blocks(q,changed,pos)
            check(f'{cohort} site {pos}: changing target cannot alter predictors',f.equals(f2))
            a=np.load(main.D/f'{cohort}_site{pos}_oof.npz');take=obs[:,pos-1]&(raw[:,pos-1]>0)
            check(f'{cohort} site {pos}: labels/IDs align',np.array_equal(a['y'],raw[take,pos-1]-1) and np.array_equal(a['id'],q.loc[take,'id'].to_numpy(dtype=str)))
            for name in main.SETS:
                p=a[name].astype(float);check(f'{cohort} {pos} {name}: probabilities',np.isfinite(p).all() and np.all(p>0) and np.allclose(p.sum(1),1,atol=1e-6))
                loss=-np.log(p[np.arange(len(a['y'])),a['y']]);df=pd.DataFrame({'g':a['group'],'loss':loss});score=df.groupby('g').loss.mean().mean()
                saved=scores[(scores.cohort==cohort)&(scores.position==pos)&(scores.model==name)].log_loss.iloc[0]
                check(f'{cohort} {pos} {name}: held-out score matches',abs(score-saved)<1e-10)
            ws=json.loads((main.D/f'{cohort}_site{pos}_warnings.json').read_text())
            check(f'{cohort} {pos}: solver converged',not ws,ws)
    # Verify selected tests with the original, independently called scalar estimator.
    scan=pd.read_csv(main.R/'controlled_identity_associations.csv')
    q,raw,obs=main.load('structures')
    sample=scan[scan.position.isin(main.PRIMARY)].sort_values('p').groupby('kind').head(4)
    for z in sample.itertuples():
        pos=int(z.position);take=obs[:,pos-1]&(raw[:,pos-1]>0);dd=q[take].reset_index(drop=True);rr=raw[take];df,blocks=main.feature_blocks(dd,rr,pos)
        Z=np.column_stack([nuisance(df),pd.get_dummies(df[blocks['T'][0]],dtype=float).to_numpy()])
        if z.kind=='length':x=df.L.to_numpy()/3
        else:
            L=SplineTransformer(knots=np.array([9,12,15,18,21,24,26]).reshape(-1,1),degree=2,include_bias=False).fit_transform(df[['L']]);Z=np.column_stack([Z,L])
            if z.kind=='composition':x=df['C'+z.predictor[0]].to_numpy()*10
            else:col,aa=z.predictor.split('=');x=(df[col]==aa).to_numpy(float)
        y=(rr[:,pos-1]==main.AA.index(z.aa)+1).astype(float);fit=fixed_effect(x,y,Z,dd.citation.to_numpy())
        check(f'Scalar estimator agrees for {pos}/{z.aa}/{z.predictor}',fit['estimable'] and abs(fit['effect']-z.effect)<1e-8 and abs(fit['p']-z.p)<1e-8)
    check('Association q-values reproduce',np.allclose(bh(scan.p),scan.q_joint,equal_nan=True))
    check('Both-exposure-and-outcome support enforced',not scan.loc[scan.supported,'jointly_varying_publications'].lt(8).any())
    source=main.ROOT/'analysis/cdr3_support'
    provenance=[source/x for x in ['site_identity.py','site_identity_extensions.py','site_identity_report.py','SITE_IDENTITY_PROTOCOL.md']]
    payload={'passed':len(checks),'checks':checks,'code_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest()for p in provenance},
             'scope':'Computational and leakage checks; not independent biological replication.'}
    (main.R/'verification.json').write_text(json.dumps(payload,indent=2)+'\n')
    print(f'{len(checks)} checks passed.')


if __name__=='__main__':
    with threadpool_limits(limits=1):run()
