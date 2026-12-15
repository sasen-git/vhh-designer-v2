"""Statistical orientation, noncircular controls and lossless evidence registry."""
import importlib.util,json,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];HERE=ROOT/'analysis/association_atlas'
def module(name,file):
 spec=importlib.util.spec_from_file_location(name,HERE/file);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
A=module('atlas_analysis','analyze.py');P=module('atlas_prepare','prepare.py')

def test_modulation_orientation_matches_two_odds_ratios():
 ct=np.array([[[20,25],[30,15]],[[40,10],[60,50]]]);r=A.estimate(ct)
 def odds(z):
  a=ct[:,:,z]+.5;return a[0,0]*a[1,1]/(a[0,1]*a[1,0])
 assert np.isclose(r['ratio'],odds(1)/odds(0))
 assert r['conditional_proportions'][1]['frequency']==50/60

def test_missing_strata_are_not_null_effects():
 a=np.zeros(80,dtype=bool);r=A.summarize(a,a,a,np.full(80,'one'))
 assert r['covered_n']==0 and 'ratio' not in r

def test_wildcard_clustering_is_equal_length_and_background_only():
 c=np.array([b'AAA',b'AAT',b'ATT',b'GGG',b'AAT',b'AAAA']);keys=np.array(['x','x','x','x','y','x']);h=np.arange(6,dtype=np.int64)
 keep,stats=A.cluster_representatives(c,keys,h,True)
 assert keep.tolist()==[True,False,False,True,True,True]
 assert stats['largest_component']==3 # transitive chain, endpoints differ twice
 exact,_=A.cluster_representatives(c,keys,h,False)
 assert exact.all()

def test_min_hash_representative_is_deterministic():
 keep,_=A.cluster_representatives(np.array([b'AAA',b'AAT']),np.array(['x','x']),np.array([9,2]),True)
 assert keep.tolist()==[False,True]

def test_assignment_masks_focal_positions_and_cdrs():
 refs=json.loads((HERE/'references/translated.json').read_text())['functional_references'];x=np.array([[P.ENC.get(a,0) for a in refs[0]['aa'][:104]]+[0]*24],np.uint8);a=P.assignment(x,refs)
 changed=x.copy();changed[:,[11,14,38,53]]=P.ENC['W'];changed[:,26:38]=P.ENC['K'];changed[:,55:65]=P.ENC['D'];b=P.assignment(changed,refs)
 assert a['group'].tolist()==b['group'].tolist()
 assert a['identity'].tolist()==b['identity'].tolist()
 assert not set([12,15,39,54]+list(range(27,39))+list(range(56,66)))&set(a['positions'])

def test_tied_reference_labels_are_retained():
 refs=[{'name':'A','aa':'A'*104},{'name':'B','aa':'A'*104}];x=np.full((1,128),P.ENC['A'],dtype=np.uint8);a=P.assignment(x,refs)
 assert a['group'][0]=='A;B' and not a['unique'][0] and a['margin'][0]==0

def test_all_rule_screen_passes_and_original_hypotheses_are_present():
 d=json.loads((HERE/'evidence_registry.json').read_text());entries=d['entries'];assert len({e['id'] for e in entries})==len(entries)
 assert sum(e['kind']=='rule' for e in entries)==174
 assert sum(e['kind']=='pair' for e in entries)==70
 assert sum(e['id'].startswith('higher_') for e in entries)==160
 assert not any(e['novel_method'] for e in entries)
 assert all(e['lift'] is None for e in entries if e['kind']=='higher-order')
 assert sum(e['status']=='initial screen supported' for e in entries)==6

def test_final_studies_only_and_recovery_audited():
 d=json.loads((HERE/'germline_results.json').read_text());assert len(d['studies'])==7
 for s,v in d['studies'].items():
  assert 'before_overlap' not in s
  assert .99<v['recovered_n']/v['n']<=1
  for x in v['clone_sensitivity'].values():assert x['clustering']['components']<=x['clustering']['input_n']

def test_reference_numbering_and_j_motif():
 refs=json.loads((HERE/'references/translated.json').read_text())['functional_references'];r=next(x for x in refs if x['name']=='IGHV3S65*01')['aa'];assert r[14]=='P' and r[38]=='I' and r[53]=='S' and r[103]=='C'
 assert len(refs)==73
