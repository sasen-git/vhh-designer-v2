"""Regularized site prediction: framework context, CDR main effects, interactions.

This is a directed binary pseudolikelihood diagnostic, not a fitted joint Potts
model or a folding predictor. All settings and target selection use discovery.
"""
import json,warnings
from pathlib import Path
import numpy as np
from scipy.sparse import hstack
from sklearn.preprocessing import OneHotEncoder
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import log_loss
from sklearn.exceptions import ConvergenceWarning
from matrices import FW,discretize
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent

def main():
 m=json.loads((HERE/'data_manifest.json').read_text());choices=json.loads((HERE/'locked_state_choices.json').read_text())
 with np.load(ROOT/'.cache/pattern_mining/study_sample.npz') as f:d={k:f[k] for k in f.files}
 # Fixed computational cap; sample already ordered by deterministic proxy hash.
 train=np.zeros(len(d['X']),bool)
 for s in m['discovery_studies']:train[np.flatnonzero(d['study']==s)[:20000]]=True
 known=np.isin(d['study'],m['known_studies']);bins=discretize(d,m['features']);cdr=np.column_stack(list(bins.values()))
 targets=[]
 for c in choices:
  if c['kind']=='cdr_framework' and c.get('conditioning')!='study_only' and (c['p'],c['a']) not in [(v['p'],v['a']) for v in targets]:targets.append(c)
  if len(targets)==6:break
 (HERE/'locked_model_targets.json').write_text(json.dumps(targets,indent=2)+'\n')
 prior=json.loads((HERE/'conditional_model_results.json').read_text()) if (HERE/'conditional_model_results.json').exists() else {'targets':[]}
 previous={(r['position'],r['aa_code']):r for r in prior['targets']};result=[]
 for c in targets:
  p=c['p'];valid=d['X'][:,p-1]>0;tr=train&valid;y=(d['X'][:,p-1]==c['a']).astype(int)
  framework=d['X'][:,[v-1 for v in FW if v!=p]]
  hall=d['hallmark'].astype(str).reshape(-1,1)
  pair_partners=[]
  for v in choices:
   if v['kind']=='framework_pair' and p in [v['p'],v['q']]:pair_partners.append(v['q'] if v['p']==p else v['p'])
  # If absent from top 30 pairs, use all immediate framework sequence neighbors.
  pair_partners=list(dict.fromkeys(pair_partners))[:3] or [v for v in [p-1,p+1] if v in FW]
  interactions=np.column_stack([d['X'][:,q-1].astype(int)*4+bins[name] for q in pair_partners for name in ['cdr3_len','cdr3_aromatic_frac','cdr3_charge']])
  mats={}
  for name,array in [('hall',hall),('fw',framework),('cdr',cdr),('interaction',interactions)]:
   enc=OneHotEncoder(handle_unknown='ignore',dtype=np.float64);enc.fit(array[tr]);mats[name]=enc.transform(array)
  model_inputs={'hallmark':mats['hall'],'framework':mats['fw'],'framework_cdr':hstack([mats['fw'],mats['cdr']],format='csr'),'framework_cdr_interactions':hstack([mats['fw'],mats['cdr'],mats['interaction']],format='csr')}
  weights=np.ones(tr.sum());st=d['study'][tr]
  for s in m['discovery_studies']:weights[st==s]=len(st)/(len(m['discovery_studies'])*np.sum(st==s))
  row={'position':p,'aa_code':c['a'],'aa':m['aa_encoding'][c['a']-1],'train_n':int(tr.sum()),'interaction_partners':pair_partners,'models':{}}
  for name,mat in model_inputs.items():
   old=previous.get((p,c['a']),{}).get('models',{}).get(name)
   if old and old['converged']:row['models'][name]=old;continue
   model=LogisticRegression(C=.1,solver='lbfgs',max_iter=2000,tol=1e-5)
   with warnings.catch_warnings(record=True) as ws:
    warnings.simplefilter('always');model.fit(mat[tr],y[tr],sample_weight=weights)
   rec={'converged':not any(issubclass(w.category,ConvergenceWarning) for w in ws),'iterations':int(model.n_iter_[0]),'validation':{}}
   for s in m['heldout_studies']:
    mask=(d['study']==s)&valid;pred=model.predict_proba(mat[mask])[:,1]
    rec['validation'][s]={'n':int(mask.sum()),'positive_fraction':float(y[mask].mean()),'cross_entropy_bits':float(log_loss(y[mask],pred,labels=[0,1])/np.log(2))}
   row['models'][name]=rec
  result.append(row);print('Completed',p,row['aa'],flush=True)
 (HERE/'conditional_model_results.json').write_text(json.dumps({'targets':result,'settings':'C=0.1, L2 binary logistic; max 20k proxies/discovery study; equal study weights. Targets from discovery shortlist only. No heldout tuning. Nonconverged fits rerun with identical settings except iteration limit increased from 400 to 2000.','warning':'Tests statistical predictability beyond other framework residues. This neither identifies causal epistasis nor predicts folding. Six correlated targets and two heldout studies give limited generalization evidence.'},indent=2)+'\n')
if __name__=='__main__':main()
