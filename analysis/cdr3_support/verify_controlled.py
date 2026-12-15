"""Independent numeric and provenance checks for the controlled follow-up."""
import hashlib,json,importlib.metadata
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import brier_score_loss,roc_auc_score
from threadpoolctl import threadpool_limits
from common import OUT,weights,log
from controlled_common import DEST,RES,ancestry,fixed_effect,strict_match,bh,charge,REFS

def run():
    checks=[]
    def check(name,value):
        assert bool(value),name
        checks.append(name)
    d=pd.read_parquet(DEST/'domains.parquet');p=pd.read_parquet(DEST/'site_observations.parquet');e=pd.read_parquet(DEST/'partner_edges.parquet');a=np.load(DEST/'positions.npz');t=pd.read_csv(RES/'position_trends.csv',dtype={'position':str})
    check('unique sequence and structure identifiers',d.sequence.is_unique and d.instance.is_unique)
    check('primary cohort and length limits',len(d)==674 and d.cdr3_length.between(9,26).all())
    check('sequence lengths agree',(d.cdr3.str.len()==d.cdr3_length).all())
    for label,idx in [('N1',0),('N2',1),('N3',2),('C3',-3),('C2',-2),('C1',-1)]:check(label+' matches literal sequence',(d[label]==d.cdr3.str[idx]).all())
    check('ancestry reference excludes CDR3',not set(range(105,118))&set(REFS['v_positions']) and not set(range(105,118))&set(REFS['j_positions']))
    for position in [42,52,55,57,66,120]:
        raw=a['raw'][:20].copy();before=ancestry(raw,exclude=[position]);raw[:,position-1]=np.where(raw[:,position-1]==1,2,1);after=ancestry(raw,exclude=[position]);check(f'masked position {position} cannot change ancestry',all(np.array_equal(before[k],after[k])for k in before))
    check('unknown residue charge remains unknown',charge('X')=='unknown' and charge('H')=='histidine')
    check('citation aliases resolved',d.loc[d.instance=='pdb_00007fat-B','citation'].iloc[0]=='pmid:35276082')
    check('publication missingness explicit',d.known_publication.equals(d.citation.str.startswith(('pmid:','doi:'))))
    check('residue-pair contacts are unique',not e.duplicated(['instance','other_position','cdr3_index']).any())
    check('distance cutoff enforced',e.distance.le(4.5).all())
    count=e.groupby(['instance','other_position']).size();observed=p.set_index(['instance','position']);aligned=count.reindex(observed.index,fill_value=0).to_numpy();check('contact counts independently reaggregate from edges',np.array_equal(aligned,p.partner_count))
    check('binary contact is a nonzero partner count',np.array_equal(p.any_contact,p.partner_count>0))
    check('eligible-contact fractions exact',np.allclose(p.partner_fraction,p.partner_count/p.eligible,equal_nan=True))
    check('no impossible contact fractions',p.partner_fraction.between(0,1).all())
    check('end and interior counts partition all edges',np.array_equal(p.N_stem_partners+p.C_stem_partners+p.interior_partners,p.partner_count))
    for r in e.itertuples():
        seq=d.loc[d.instance==r.instance,'cdr3'].iloc[0]
        if seq[r.cdr3_index]!=r.cdr3_aa:raise AssertionError('CDR3 partner identity')
    check('all partner identities agree with sequences',True)
    c=pd.read_csv(RES/'site_composition.csv',dtype={'position':str})
    for prefix in ['short','long','contact','no_contact']:
        summed=c.groupby(['position','kind'])[prefix+'_frequency'].sum(min_count=1).dropna();check(prefix+' amino-acid/group frequencies sum to one',np.allclose(summed,1))
    check('all eligible positions and all three outcomes tested',len(t)==107*3 and t.groupby('position').size().eq(3).all())
    check('joint FDR independently recomputed',np.allclose(t.adjusted_q,bh(t.adjusted_p),equal_nan=True))
    sens=pd.read_csv(RES/'position_sensitivity.csv');check('all positions retained in every sensitivity',sens.groupby('variant').size().eq(len(t)).all())
    maps=pd.read_csv(RES/'normalized_contact_maps.csv');check('normalizing cannot increase cell probability',(maps.per_residue_contact<=maps.any_contact+1e-12).all())
    check('map probabilities valid',maps[['any_contact','per_residue_contact']].ge(0).all().all() and maps[['any_contact','per_residue_contact']].le(1).all().all())
    # Explicit full dummy OLS and cluster sandwich, independent of FWL implementation.
    rng=np.random.default_rng(43);groups=np.repeat(np.arange(35),7);N=len(groups);z=rng.normal(size=(N,3));x=rng.binomial(1,.4,N).astype(float);y=.6*x+z@np.array([.2,-.1,.5])+rng.normal(size=35)[groups]+rng.normal(size=N)*.4
    with threadpool_limits(limits=1):
        fit=fixed_effect(x,y,z,groups);D=np.column_stack([np.eye(35)[groups],z,x]);beta=np.linalg.lstsq(D,y,rcond=None)[0];res=y-D@beta;bread=np.linalg.pinv(D.T@D);score=np.zeros((35,D.shape[1]));np.add.at(score,groups,D*res[:,None]);cov=bread@score.T@score@bread*35/34*(N-1)/(N-np.linalg.matrix_rank(D))
        check('FWL coefficient matches full dummy regression',np.isclose(fit['effect'],beta[-1],atol=1e-10));check('cluster sandwich matches full-design estimator',np.isclose(fit['se'],np.sqrt(cov[-1,-1]),atol=1e-10));shift=fixed_effect(x,y+rng.normal(size=35)[groups],z,groups);check('publication intercept shifts leave effect unchanged',np.isclose(fit['effect'],shift['effect'],atol=1e-10));check('constant-within-study exposure rejected',not fixed_effect(np.repeat(np.arange(35),7),y,z,groups)['estimable']);check('constant outcome gives no significance',fixed_effect(x,np.ones(N),z,groups)['p']==1)
    md=pd.DataFrame({'citation':['a']*20,'species':['s']*20,'V_proxy':['v']*20,'J_proxy':['j']*20,'cdr3_length':[12]*20});ex=np.r_[np.ones(10),np.zeros(10)];yy=np.r_[np.ones(7),np.zeros(3),1,np.zeros(9)];st=strict_match(ex,yy,md);check('one-stratum exact test matches Fisher',np.isclose(st['exact_p'],stats.fisher_exact([[7,3],[1,9]]).pvalue));check('noninformative matched strata not treated as evidence',strict_match(ex,np.ones(20),md)['informative_strata']==0)
    check('BH known hand calculation',np.allclose(bh([.01,.04,.03,.8]),[.04,.053333333333,.053333333333,.8]))
    result=json.loads((RES/'stem_prediction.json').read_text())
    for label in ['framework_class','internal_FR2_class','framework_class_near']:
        f=np.load(DEST/(label+'_oof.npz'));check(label+' group holdouts never overlap',all(len(set(f['fold'][f['groups']==g]))==1 for g in set(f['groups'])));check(label+' prediction rows match metrics',len(f['y'])==result[label]['n'])
        for feature,score in result[label]['scores'].items():check(label+' '+feature+' scores reproduce',np.isclose(brier_score_loss(f['y'],f[feature],sample_weight=weights(f['groups'])),score['brier']) and np.isclose(roc_auc_score(f['y'],f[feature],sample_weight=weights(f['groups'])),score['auc']))
    # Independently check all equal-length near-CDR3 pairs against stored fold assignments.
    f=np.load(DEST/'framework_class_near_oof.npz');seq=d.set_index('instance').loc[f['instance'],'cdr3'].to_numpy();ok=True
    for i,s in enumerate(seq):
        for j in range(i):
            if len(s)==len(seq[j])and sum(a!=b for a,b in zip(s,seq[j]))<=1 and f['fold'][i]!=f['fold'][j]:ok=False
    check('one-substitution CDR3 relatives never cross folds',ok)
    summary={'passed':len(checks),'checks':checks,'versions':{v:importlib.metadata.version(v)for v in ['numpy','pandas','scipy','scikit-learn','antpack','gemmi']},'input_sha256':{str(v):hashlib.sha256(v.read_bytes()).hexdigest()for v in [OUT/'experimental_structures.jsonl',OUT/'midpoint_domains.parquet',DEST/'domains.parquet',DEST/'citation_audit.json']}}
    (RES/'verification.json').write_text(json.dumps(summary,indent=2));log({'passed':len(checks)})

if __name__=='__main__':run()
