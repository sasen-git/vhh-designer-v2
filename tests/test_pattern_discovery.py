"""Tests distinguish direct counts, confounding and higher-order structure."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis/pattern_discovery'))
from matrices import mi,pair_table,conditional_pair
from validate import ipf,mh,state_tables
from prepare import encode_one,SingleChainAnnotator,FEATURES

def test_independence_and_missing():
 assert abs(mi(np.array([[20,40],[30,60]])))<1e-12
 t=pair_table(np.array([0,1,1,2]),np.array([1,1,0,2]));assert t.sum()==2 and t[0].sum()==0

def test_conditional_mi_removes_simpson_confounding():
 x=np.r_[np.ones(100,int),np.full(100,2,int)];y=x.copy()
 groups=[('a','one',np.arange(100)),('b','two',np.arange(100,200))]
 assert mi(pair_table(x,y))>.99
 value,n=conditional_pair(x,y,groups);assert value==0 and n==200

def test_xor_needs_third_order():
 counts=np.zeros((2,2,2));
 for i in range(2):
  for j in range(2):counts[i,j,i^j]=1000
 target,fit=ipf(counts,alpha=0)
 assert abs(mi(counts.sum(2)))<1e-12
 assert np.max(abs(fit-.125))<1e-10
 nz=target>0;assert np.sum(target[nz]*np.log2(target[nz]/fit[nz]))>.99

def test_ipf_respects_pairwise_margins():
 counts=np.arange(1,13).reshape(2,2,3);target,fit=ipf(counts)
 for axis in range(3):np.testing.assert_allclose(target.sum(axis),fit.sum(axis),atol=1e-8)

def test_mh_state_orientation():
 table=np.array([[0,0,0],[0,90,10],[0,10,90]])
 r=mh(state_tables([table],1,1));assert r['odds_ratio']==81 and r['cells_sum']==[90,10,10,90]

def test_numbering_preserves_long_cdr3():
 import json
 cases=json.loads((Path(__file__).resolve().parents[1]/'benchmarks/structure_comparison/cases.json').read_text())['cases']
 c=next(x for x in cases if x['pdb_id']=='7R63');seq=c['domain_sequence'];ann=SingleChainAnnotator(chains=['H'],scheme='imgt').analyze_seq(seq);r,e=encode_one(seq,ann)
 assert e is None and r[1][FEATURES.index('cdr3_len')]==17
 assert r[0][22]==2 and r[0][103]==2 # C is code 2
