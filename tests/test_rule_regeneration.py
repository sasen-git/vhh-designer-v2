import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis/rule_regeneration'))
from regenerate import Counts,extract,ENC

def test_vectorized_conditional_counts_and_merge():
 n=12000;x=np.ones((n,128),dtype=np.uint8);x[:,67]=ENC['S'];x[:5400,67]=ENC['A'];x[6000:7800,67]=ENC['A'];x[:,117:120]=[ENC[a] for a in 'WGQ'];fam=np.full(n,'F_C2');hall=np.full(n,'FERG');length=np.r_[np.full(6000,18),np.full(6000,7)];charge=np.zeros(n,int);cys=np.zeros(n,int);ends=np.full(n,'YDY')
 left=Counts();right=Counts()
 arrays=[x,fam,hall,length,charge,cys,ends]
 left.add(*[a[:6000] for a in arrays]);right.add(*[a[6000:] for a in arrays]);left.merge(right)
 rule=next(r for r in extract(left) if r['position']=='IMGT68' and r['condition']=='cdr3_len=long')
 assert rule['support']==5400 and rule['n_valid_for_condition_at_position']==6000
 assert rule['confidence']==.9 and rule['baseline_prob']==.6 and rule['lift']==1.5
 assert left.n==12000 and left.triplets['F_C2|YDY|WGQ']==12000

def test_triplet_threshold_change_is_explicit():
 c=Counts();c.triplets.update({'F_C2|YDY|WGQ':35,'F_C2|YDY|WGR':15,'F_C2|AAA|WGR':1000})
 old=extract(c,permissive_triplets=True);new=extract(c)
 assert any(r['support']==35 for r in old)
 assert not any(r['suggested_aa']=='WGQ' for r in new)
def test_corrected_completeness_requires_nonempty_cdr3():
 import numpy as np
 from regenerate import corrected_complete
 x=np.ones((3,128),dtype=np.uint8)
 x[2,3:26]=0
 assert corrected_complete(x,[0,1,10]).tolist()==[False,True,False]
