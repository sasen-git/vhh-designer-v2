"""Verify the new atlas, frozen study splits and prediction arithmetic."""
import json
import numpy as np
import pandas as pd
import tetrad_site_identity as m

checks=[]
def check(label,condition):
    if not bool(condition):raise AssertionError(label)
    checks.append(label)

f=pd.read_csv(m.R/'tetrad_length_amino_acids.csv.gz');coverage=pd.read_csv(m.R/'tetrad_coverage.csv')
check('all frequency rows target 55/57/66',set(f.position)==set(m.SITES))
check('all tetrads are complete four-AA strings',f.tetrad.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{4}').all())
keys=['cohort','tetrad','position','bin_index']
summ=f.groupby(keys).agg(count=('n','sum'),den=('denominator','first'),pooled=('frequency','sum'),balanced=('equal_study_frequency','sum'),dencount=('denominator','nunique'))
check('every nonempty cell sums to denominator',(summ['count']==summ.den).all())
check('every frequency distribution sums to 1',np.allclose(summ.pooled,1) and np.allclose(summ.balanced,1))
check('one denominator per cell',(summ.dencount==1).all())
check('valid observed counts and support',(f.n>0).all() and (f.studies_with_aa<=f.studies).all())
check('raw frequencies equal counts/denominator',np.allclose(f.frequency,f.n/f.denominator))
by=f.groupby(['cohort','tetrad','position','aa','bin_index']).n.sum().unstack('bin_index',fill_value=0)
check('six bin counts sum to all-length counts',np.array_equal(by[-1],by.reindex(columns=range(6),fill_value=0).sum(axis=1)))
for cohort in ['structures','repertoire']:
    q,raw,obs=m.frequency_cohort(cohort);t=m.tetrads(raw);valid=np.char.find(t,'-')<0
    c=coverage[coverage.cohort==cohort].set_index('tetrad')
    counts=pd.Series(t[valid]).value_counts().sort_index()
    check(cohort+' complete-tetrad counts match raw rows',counts.equals(c.n.sort_index().rename(None)))
    for pos in m.SITES:
        take=valid&obs[:,pos-1]&(raw[:,pos-1]>0)
        check(f'{cohort}/{pos} total target counts match raw rows',f[(f.cohort==cohort)&(f.position==pos)&(f.bin_index==-1)].n.sum()==take.sum())
    # Direct recomputation of equal-study frequencies for the largest contexts.
    for tt in ['FERG','FERF','YQRL','VGLW']:
        for pos in m.SITES:
            take=(t==tt)&obs[:,pos-1]&(raw[:,pos-1]>0); yy=raw[take,pos-1]-1
            labs,inv=np.unique(q.citation.to_numpy()[take],return_inverse=True)
            mat=np.bincount(inv*20+yy,minlength=len(labs)*20).reshape(len(labs),20)
            balanced=(mat/mat.sum(1)[:,None]).mean(0)
            recorded=f[(f.cohort==cohort)&(f.tetrad==tt)&(f.position==pos)&(f.bin_index==-1)].set_index('aa').equal_study_frequency.reindex(list(m.AA),fill_value=0)
            check(f'{cohort}/{tt}/{pos} direct study balancing',np.allclose(recorded,balanced))

scores=pd.read_csv(m.R/'within_tetrad_prediction_scores.csv');comparisons=pd.read_csv(m.R/'within_tetrad_prediction_comparisons.csv')
check('declared primary model comparison family has 270 tests',len(comparisons.query('sensitivity=="all"'))==270)
for sensitivity,ss in comparisons.groupby('sensitivity'):
    check('BH recalculation '+sensitivity,np.allclose(m.bh(ss.p),ss.q_joint))
for cohort in ['structures','repertoire']:
    q,raw,obs=m.old.load(cohort);t=m.tetrads(raw)
    for pos in m.SITES:
        # Changing the outcome column must not change any model input, including ancestry.
        rr=raw[:200].copy();qq=q.iloc[:200].reset_index(drop=True)
        before,_=m.old.feature_blocks(qq,rr,pos);rr[:,pos-1]=rr[:,pos-1]%20+1
        after,_=m.old.feature_blocks(qq,rr,pos)
        check(f'{cohort}/{pos} target cannot leak through features',before.equals(after))
    for file in sorted(m.D.glob(cohort+'_*_site*.npz')):
        _,tt,ps=file.stem.split('_');pos=int(ps[4:]);a=np.load(file);valid=(t==tt)&obs[:,pos-1]&(raw[:,pos-1]>0);qq=q[valid]
        label=f'{cohort}/{tt}/{pos}'
        check(label+' correct ids and target',np.array_equal(a['id'],qq.id.astype(str)) and np.array_equal(a['y'],raw[valid,pos-1]-1))
        check(label+' inherits frozen folds',np.array_equal(a['fold'],qq.fold))
        for fold in set(a['fold']):
            check(label+f' fold {fold} study separation',not set(a['group'][a['fold']==fold])&set(a['group'][a['fold']!=fold]))
        g,inv=np.unique(a['group'],return_inverse=True);n=np.bincount(inv)
        for model in m.SETS:
            p=a[model].astype(float)
            check(label+' '+model+' probabilities',np.isfinite(p).all() and (p>0).all() and np.allclose(p.sum(1),1,atol=1e-6))
            loss=-np.log(p[np.arange(len(p)),a['y']]);by=np.bincount(inv,weights=loss)/n
            recorded=scores[(scores.cohort==cohort)&(scores.tetrad==tt)&(scores.position==pos)&(scores.model==model)].iloc[0]
            check(label+' '+model+' study-balanced scores',np.isclose(recorded.log_loss,by.mean()))

assoc=pd.read_csv(m.R/'within_tetrad_conditional_associations.csv')
check('conditional-association BH correction matches',np.allclose(m.bh(assoc.p),assoc.q_joint))
check('no association passes joint correction',(assoc.q_joint>=.05).all())
original=pd.read_csv(m.old.R/'standalone_prediction_scores.csv');global_scores=pd.read_csv(m.R/'global_prediction_stratified_scores.csv')
for r in original.query('position in [55,57,66] and model in ["prior","T"]').itertuples():
    d=global_scores[(global_scores.cohort==r.cohort)&(global_scores.position==r.position)&(global_scores.model==r.model)&(global_scores.tetrad=='ALL')&(global_scores.sensitivity=='all')].iloc[0]
    check(f'{r.cohort}/{r.position}/{r.model} reproduces original benchmark',np.isclose(d.log_loss,r.log_loss) and np.isclose(d.accuracy,r.accuracy))
report=json.loads((m.R/'report_data.json').read_text())
for key,d in report.items():
    for p,pp in d['sites'].items():
        for b,cell in pp.items():
            check(f'viewer {key}/{p}/{b} frequencies valid',abs(sum(cell['pooled'])-1)<.0002 and abs(sum(cell['balanced'])-1)<.0002)
summary={'passed':len(checks),'failed':0,'scopes':['raw frequency denominators','study weighting','bin totals','fixed study folds','target leakage','model scoring','multiple-testing correction','original benchmark reproduction','viewer data'],
 'limitations':'Internal computational checks; not independent biological replication or a full statistical-method validation.'}
(m.R/'verification.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
