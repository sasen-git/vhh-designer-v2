import sys,itertools
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis/rule_regeneration'))
from deep_math import fiber,conditional_loge,contrast,information,parity,ebh

def test_conditional_e_has_exact_unit_mean_on_null_fiber():
 counts=np.asarray([20,14,13,18,15,19,21,12]).reshape(2,2,2)
 delta,tables,logw=fiber(counts);weights=np.exp(logw-logsumexp(logw))
 es=np.exp([conditional_loge(t.reshape(2,2,2),1.2) for t in tables])
 np.testing.assert_allclose(weights@es,1,rtol=1e-10)
 for t in tables:
  for axis in range(3):np.testing.assert_array_equal(t.reshape(2,2,2).sum(axis),counts.sum(axis))

def test_pure_four_way_parity_detected_without_pairwise_signal():
 counts=(100+90*parity(4)).reshape((2,)*4)
 for axes in itertools.combinations(range(4),2):
  table=counts.sum(axis=axes);np.testing.assert_array_equal(table,np.full((2,2),400))
 assert abs(contrast(counts)[0])>10
 assert information(counts)>.65
 assert conditional_loge(counts,4)>100

def test_pairwise_only_model_does_not_create_irreducible_three_way_term():
 configs=np.asarray(list(itertools.product([-1,1],repeat=3)));energy=.3*configs[:,0]*configs[:,1]-.2*configs[:,1]*configs[:,2]+.4*configs[:,0]*configs[:,2]
 counts=(1e6*np.exp(energy)).reshape((2,)*3)
 assert abs(contrast(counts,alpha=0)[0])<1e-12
 assert information(counts)<1e-10

def test_e_bh_zero_and_strong_evidence():
 assert not ebh([0,0,0]).any()
 assert ebh([10,0,0]).tolist()==[True,False,False]

def test_three_way_contrast_has_the_reported_conditional_odds_orientation():
 counts=np.asarray([10,20,30,10,20,10,40,50]).reshape(2,2,2)
 p=counts+.5
 odds0=p[1,1,0]*p[0,0,0]/(p[1,0,0]*p[0,1,0])
 odds1=p[1,1,1]*p[0,0,1]/(p[1,0,1]*p[0,1,1])
 theta,_=contrast(counts)
 np.testing.assert_allclose(np.exp(-theta),odds1/odds0,rtol=1e-12)
