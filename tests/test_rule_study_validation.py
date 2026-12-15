import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis/rule_regeneration'))
from compare_validate import effect,wilson,classify_rule

def test_condition_is_compared_with_disjoint_complement():
 m={'n':100,'support':80,'baseline_n':300,'baseline_support':180,'frequency':.8,'baseline_frequency':.6,'lift':4/3}
 e=effect(m)
 assert e['complement_n']==200 and e['complement_support']==100
 assert np.isclose(e['odds_ratio'],(80.5*100.5)/(20.5*100.5))
 assert e['eligible']

def test_wilson_boundary_and_missing_support():
 assert wilson(0,0) is None
 lo,hi=wilson(0,100);assert abs(lo)<1e-15 and 0<hi<.04
 lo,hi=wilson(100,100);assert .96<lo<1 and np.isclose(hi,1)

def test_pooled_frequency_cannot_override_source_reversals_or_definition():
 r={'position_num':68,'condition':'cdr3_len=long','family':'F_C4'}
 row={'eligible':True,'odds_ratio':2,'or_interval_proxy':[1.5,2.5],'frequency':.8,'lift':1.2}
 studies={str(i):dict(row) for i in range(7)}
 assert classify_rule(r,studies,['0','1'])['tier']=='cross-study supported'
 studies['2']['odds_ratio']=.7;studies['3']['odds_ratio']=.7
 assert classify_rule(r,studies,['0','1'])['tier']=='study-dependent'
 studies={str(i):dict(row) for i in range(7)}
 assert classify_rule({**r,'condition':'cdr3_cys=one_cys'},studies,['0','1'])['tier']=='definition-sensitive'
