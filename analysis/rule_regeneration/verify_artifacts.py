"""Audit denominators, bundle hashes, source separation and maximum-entropy fits."""
import hashlib,itertools,json,pickle,sys
from pathlib import Path
import numpy as np
from regenerate import ROOT,HERE,Counts,FEATURES
from deep_math import information
from validate import ipf
def digest(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  while block:=f.read(8*1024*1024):h.update(block)
 return h.hexdigest()
def main():
 mf=json.loads((HERE/'regeneration_manifest.json').read_text());checks=[]
 with (ROOT/'.cache/rule_regeneration/combined.pkl').open('rb') as f:combined=pickle.load(f)
 for arm,count in combined.items():assert not any(int(v[0].sum()) for k,v in count.rows.items() if k.endswith('|cdr3[-1]=')),arm+' contains empty CDR3'
 del combined;checks.append('zero empty corrected CDR3s in all four rule-counting arms')
 for name,meta in mf['bundles'].items():
  path=HERE/'bundles'/name;assert digest(path)==meta['sha256'],name;rules=json.loads(path.read_text());assert len(rules)==meta['rules'];identities=set()
  for r in rules:
   identity=tuple(r[k] for k in ['family','condition','position','suggested_aa']);assert identity not in identities;identities.add(identity)
   k=r['support'];n=r['n_valid_for_condition_at_position'];assert 0<k<=n<=r['n_total_for_condition'];assert abs(r['confidence']-k/n)<=.00005001
   if 'strict_support' in name:assert k>=250
   if r['rule_type']=='cdr_to_imgt':assert n>=5000
  checks.append('bundle '+name)
 for name in ['study_validation.json','study_validation_expanded.json']:
  data=json.loads((HERE/name).read_text());total=0
  for r in data['rules']:
   total+=bool(r['corrected_candidate'])
   for v in r['by_study'].values():
    assert v['n']+v['complement_n']==v['baseline_n'];assert v['support']+v['complement_support']==v['baseline_support'];assert 0<=v['support']<=v['n'];assert v['frequency'] is None or abs(v['frequency']-v['support']/v['n'])<1e-12
  assert total==mf['bundles']['corrected_full_all_strict_support.json']['rules'];assert sum(data['corrected_candidate_tiers'].values())==total;checks.append(name+' denominators')
 sm=json.loads((HERE/'expanded_study_manifest.json').read_text());clones=[];seqs=[]
 for s,m in sm['studies'].items():
  with np.load(ROOT/'.cache/rule_regeneration/studies'/f'{s}.npz') as f:
   assert len(f['X'])==m['retained_groups'];assert np.all(f['features'][:,FEATURES.index('cdr3_len')]>0),'empty CDR3 in expanded validation';clones.append(f['clone_hash']);seqs.append(np.unique(f['seq_hash']))
 for name,arrays in [('proxy',clones),('sequence',seqs)]:
  _,counts=np.unique(np.concatenate(arrays),return_counts=True);assert counts.max()==1,name+' study overlap';checks.append('zero expanded cross-study '+name+' overlap')
 maxerr=0.;maxinfoerr=0.
 for r in json.loads((HERE/'higher_order_expanded.json').read_text())['results']:
  for v in r['by_study'].values():
   counts=np.asarray(v['counts']);assert counts.sum()==v['n'];p,q=ipf(counts,max_order=counts.ndim-1)
   for axis in range(counts.ndim):maxerr=max(maxerr,float(np.max(abs(p.sum(axis)-q.sum(axis)))))
   bits=float(np.sum(p*np.log2(p/q)));maxinfoerr=max(maxinfoerr,abs(bits-v['connected_information_bits']))
 assert maxerr<1e-7,(maxerr,'IPF margin fit');assert maxinfoerr<1e-12;checks.append('all 1120 expanded lower-order fits and information values')
 inputs=json.loads((ROOT/'analysis/pattern_discovery/input_provenance.json').read_text());input_verified=[]
 for r in inputs:
  path=ROOT/'.cache/pattern_mining/input'/Path(r['member']).name;actual=digest(path);assert actual==r['sha256'],path;input_verified.append({'name':path.name,'sha256':actual,'bytes':path.stat().st_size})
 checks.append('all eight raw input SHA256 checks')
 historical=ROOT/'analysis/analysis_rules_v7.json';outputs={str(p.relative_to(HERE)):digest(p) for p in sorted(HERE.rglob('*')) if p.is_file() and p.suffix in {'.json','.csv','.html','.py','.md'} and p.name!='artifact_manifest.json' and '__pycache__' not in p.parts and 'smoke' not in p.parts}
 report={'status':'Verified review-only artifacts; no active designer bundle promotion','inputs':input_verified,'historical_vernier_sha256':digest(historical),'checks':checks,'maximum_lower_margin_absolute_error':maxerr,'maximum_information_recalculation_error':maxinfoerr,'outputs_sha256':outputs,'sampling_limitations':'No biological lineage independence established. Retrospective validation, including reuse of prior holdout studies.'}
 (HERE/'artifact_manifest.json').write_text(json.dumps(report,indent=2)+'\n');print('VERIFIED',len(checks),'checks; max lower-margin error',maxerr,flush=True)
if __name__=='__main__':main()
