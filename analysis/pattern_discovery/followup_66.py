"""Exploratory attribution after the six-target validation: NOT fresh confirmation."""
import json,warnings
from pathlib import Path
import numpy as np
from scipy.sparse import hstack
from sklearn.preprocessing import OneHotEncoder
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import log_loss
from sklearn.exceptions import ConvergenceWarning
from matrices import FW,discretize
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]

def main():
 m=json.loads((HERE/'data_manifest.json').read_text())
 with np.load(ROOT/'.cache/pattern_mining/study_sample.npz') as f:d={k:f[k] for k in f.files}
 train=np.zeros(len(d['X']),bool)
 for s in m['discovery_studies']:train[np.flatnonzero(d['study']==s)[:20000]]=True
 tr=train&(d['X'][:,65]>0);y=(d['X'][:,65]==m['aa_encoding'].index('Y')+1).astype(int)
 bins=discretize(d,m['features']);mats={};arrays={'framework':d['X'][:,[p-1 for p in FW if p!=66]]}
 for cdr in ['cdr1','cdr2','cdr3']:arrays[cdr]=np.column_stack([v for k,v in bins.items() if k.startswith(cdr)])
 for key,array in arrays.items():
  encoder=OneHotEncoder(handle_unknown='ignore',dtype=np.float64);encoder.fit(array[tr]);mats[key]=encoder.transform(array)
 weights=np.ones(tr.sum());st=d['study'][tr]
 for s in m['discovery_studies']:weights[st==s]=len(st)/(len(m['discovery_studies'])*np.sum(st==s))
 models={}
 for omit in ['cdr1','cdr2','cdr3']:
  x=hstack([mat for key,mat in mats.items() if key!=omit],format='csr');model=LogisticRegression(C=.1,max_iter=2000,tol=1e-5,solver='lbfgs')
  with warnings.catch_warnings(record=True) as ws:
   warnings.simplefilter('always');model.fit(x[tr],y[tr],sample_weight=weights)
  rec={'converged':not any(issubclass(w.category,ConvergenceWarning) for w in ws),'omitted':omit,'validation':{}}
  for s in m['heldout_studies']:
   mask=(d['study']==s)&(d['X'][:,65]>0);pred=model.predict_proba(x[mask])[:,1];rec['validation'][s]={'cross_entropy_bits':float(log_loss(y[mask],pred,labels=[0,1])/np.log(2))}
  models[omit]=rec;print('Ablation',omit,flush=True)
 (HERE/'followup_66_results.json').write_text(json.dumps({'target':'IMGT66Y','status':'Exploratory: target chosen after observing initial heldout results. Reuses those studies, so this is attribution, not independent confirmation.','models':models},indent=2)+'\n')
if __name__=='__main__':main()
