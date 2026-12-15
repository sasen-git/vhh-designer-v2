import importlib.util
from pathlib import Path
import numpy as np
SPEC=importlib.util.spec_from_file_location('ancestry',Path(__file__).with_name('analyze.py'))
m=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(m)

def expand(tables):
    a=[];b=[];groups=[]
    for k,ct in enumerate(tables):
        for x in [0,1]:
            for y in [0,1]:
                n=ct[x][y];a.extend([x]*n);b.extend([y]*n);groups.extend([k]*n)
    return np.array(a,bool),np.array(b,bool),np.array(groups)

def test_simpson_control_removes_mixture():
    # Both within-background ORs are exactly one; pooling creates a false signal.
    a,b,g=expand([[[810,90],[90,10]],[[10,90],[90,810]]]);keep=np.ones(len(a),bool)
    assert m.summarize(a,b,np.zeros(len(a)),keep)['odds_ratio']>10
    assert abs(m.summarize(a,b,g,keep)['odds_ratio']-1)<1e-12

def test_orientation_and_coverage():
    a,b,g=expand([[[40,20],[20,40]],[[1,40],[40,40]]]);r=m.summarize(a,b,g,np.ones(len(a),bool))
    assert abs(r['odds_ratio']-4)<1e-12
    assert r['covered_n']==120 and r['eligible_strata']==1
    assert r['interval_proxy'][0]<4<r['interval_proxy'][1]

def test_masked_assignment_cannot_see_tested_residue():
    x=np.array([[1,1,1],[2,1,1]],np.uint8);ref=np.array([[1,1,1],[2,1,1]],np.uint8);pos=np.array([1,2,3])
    group,best,valid,info=m.masked_v(x,ref,pos,m.distances(x,ref,pos),{1})
    assert group[0]==group[1] and best.tolist()==[0,0] and valid.all()
    assert info['unique_reference_fraction']==0

def test_j_alignment_and_ties():
    v,p,j,vn,jn=m.refs();assert np.all(j[:,0]==m.ENC['W'])
    assert np.array_equal(j[jn.index('IGHJ2*01'),:10],j[jn.index('IGHJ5*01'),:10])
    x=np.zeros((2,128),np.uint8);x[:,117:128]=j[0];x[1,104:117]=m.ENC['A']
    group,info=m.j_groups(x,j);assert group[0]==group[1]
    assert all(p>=118 for p in info['columns_used'])

def test_near_components_respect_group_length_and_min_hash():
    seq=np.array([b'AAA',b'AAT',b'ATT',b'AAA',b'AAAA'],dtype='S8');g=np.array([0,0,0,1,0]);h=np.array([b'z',b'b',b'a',b'c',b'd'])
    mask,stats=m.near_representatives(seq,g,h)
    assert mask.tolist()==[False,False,True,True,True] and stats['largest_component']==3

def test_locked_registry_partition_and_masks():
    specs,inv=m.specifications();assert len(specs)==69 and len(inv)==118
    assert sum(s['kind']=='framework rule' for s in specs)==56
    assert sum(i['classification']=='exact J-reference motif' for i in inv)==23
    for s in specs:
        tested={s['p']} if s['kind']=='framework rule' else {s['choice']['p']}|({s['choice']['q']} if 'q' in s['choice'] else set())
        assert tested<=set(s['mask'])

def test_reference_screen_does_not_impute_missing_cdr3_cysteines():
    import sys
    sys.path.insert(0,str(Path(__file__).parent))
    from annotate_results import reference_joint_states
    spec={'kind':'framework rule','p':15,'aa':'A','family':'F_C4','condition':'hallmarks=FERF','direction':1}
    x=np.zeros((1,128),np.uint8);x[:,14]=m.ENC['A']
    d={'X':x,'features':np.zeros((1,len(m.FEATURES))),'hallmark':np.array([b'FERF'])}
    # A V-only family label must not exclude a co-encoded hallmark/residue pair.
    assert reference_joint_states(spec,d,np.array(['F_C2'])).tolist()==[True]
