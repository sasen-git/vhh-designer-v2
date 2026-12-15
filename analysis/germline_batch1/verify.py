"""Independent mathematical and cohort checks; no mirrored biological assertions."""
from common import *
from scipy.stats import false_discovery_control

def estimator_checks():
    rng=np.random.default_rng(45);G=12;H=48;N=960
    strata=np.repeat(np.arange(H),N//H);groups=strata//4
    z=rng.normal(size=(N,2));x=rng.binomial(1,.5,N)
    y=.7*x+.4*z[:,0]+rng.normal(size=H)[strata]+rng.normal(size=G)[groups]+rng.normal(size=N)
    f=fit(x,y,strata,groups,z)
    design=np.column_stack([x,z,pd.get_dummies(strata,dtype=float)])
    beta=np.linalg.lstsq(design,y,rcond=None)[0];residual=y-design@beta
    scores=np.array([(design[groups==g]*residual[groups==g,None]).sum(0) for g in range(G)])
    bread=np.linalg.inv(design.T@design)
    covariance=bread@scores.T@scores@bread*(G/(G-1))*((N-1)/(N-design.shape[1]))
    assert np.isclose(f['effect'],beta[0],atol=1e-10),(f,beta[0])
    assert np.isclose(f['se'],np.sqrt(covariance[0,0]),atol=1e-10)
    # A study/ancestry-locked exposure cannot support a within-stratum association.
    bad=fit((strata%2).astype(float),y,strata,groups,z);assert not bad['estimable']
    # Related source studies must remain distinct controls even when their
    # uncertainty clusters share a programme. Cluster labels are not strata.
    locked=fit((strata%2).astype(float),y,strata,np.zeros(N),z);assert not locked['estimable']
    # Orthogonal signal is exactly absent after FWL projection.
    null=fit(x,z[:,0],strata,groups,z);assert abs(null['effect'])<1e-10
    ps=np.r_[.001,.03,.4,np.ones(21)];assert np.allclose(bh24(ps),false_discovery_control(ps))
    # The exact two-sided sign test cannot give p<2/2^G.
    assert np.isclose(score_flip(np.ones(5))[0],.0625)
    return {'dummy_regression_effect_and_cluster_se_match':True,'fully_confounded_exposure_not_estimable':True,'orthogonal_null_effect_zero':True,'BH_matches_scipy':True,'five_study_signflip_floor_correct':True}

if __name__=='__main__':
    checks=estimator_checks()
    f=np.load(ROOT/'data_library/derived/cdr3-prediction-v1/features.npz');x=f['raw_positions'][:100].copy()
    base=ancestry(x,SITES);x[:,np.array(SITES)-1]=(x[:,np.array(SITES)-1]%20)+1
    assert base.equals(ancestry(x,SITES));checks['six_candidate_residues_cannot_change_masked_ancestry']=True
    assert (f['raw_positions'][:,104:117]==0).all()
    x[:,104:117]=15;assert base.equals(ancestry(x,SITES));checks['CDR3_not_used_for_ancestry']=True
    for name in ['sequences','structures']:
        d=pd.read_parquet(D/(name+'.parquet'));r=d[d.near_keep]
        assert not r.near_component.duplicated().any()
        assert (d.cdr3.str.len()==d.cdr3_length).all()
        checks[name+'_one_per_near_component_and_length_verified']=True
    if (R/'associations.json').exists():
        a=json.load(open(R/'associations.json'));p=[r for r in a if r['stage']=='primary'];assert len(p)==24
        assert np.allclose([r['q_primary_24'] for r in p],false_discovery_control([r.get('p',1.) for r in p]))
        assert np.allclose([r['q_BY_24'] for r in p],false_discovery_control([r.get('p',1.) for r in p],method='by'))
        assert all(r.get('n',0)<=r['cohort_n'] for r in a)
        checks['24_test_family_and_overlap_denominators_verified']=True
        s=pd.DataFrame(json.load(open(R/'audit_sensitivity.json')))
        for label in s.contrast.unique():
            a=s[(s.contrast==label)&s.stage.eq('common_overlap_masked')].iloc[0]
            b=s[(s.contrast==label)&s.stage.eq('provider_common_overlap')].iloc[0]
            assert a['n']==b['n']==a['cohort_n']==b['cohort_n']
        checks['same_row_sensitivities_have_identical_complete_overlap_counts']=True
        overlap=pd.read_csv(R/'experimental_structure_overlap.csv')
        for r in p:
            if r['outcome']=='framework_mid_fraction':assert r['n']==int((overlap.contrast==r['contrast']).sum())
        checks['structure_overlap_identifiers_match_primary_denominators']=True
    dump(R/'verification.json',checks);print(json.dumps(checks,indent=2))
