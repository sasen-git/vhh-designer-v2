"""Balanced deterministic study samples, with exact-CDR3 redundancy sensitivity."""
import argparse,collections,hashlib,json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
CACHE=ROOT/'.cache/pattern_mining'

def subset(data,index):return {k:v[index] for k,v in data.items()}
def concat(a,b):return {k:np.concatenate([a[k],b[k]]) for k in a} if a else b

def main():
 p=argparse.ArgumentParser();p.add_argument('--cap',type=int,default=50000);args=p.parse_args()
 reports=json.loads((CACHE/'encoded/manifest.json').read_text());assert len(reports)==8,'Preparation must finish first'
 chunks=sorted(ROOT/x for report in reports for x in report['chunks']);sample={};census=collections.Counter();primary=collections.Counter()
 for ci,path in enumerate(chunks):
  with np.load(path) as f:data={k:f[k] for k in f.files}
  names,counts=np.unique(data['study'],return_counts=True);census.update(dict(zip(names,counts)))
  mask=data['identity']>=.8;data=subset(data,mask)
  for study in np.unique(data['study']):
   take=data['study']==study;primary[study]+=int(take.sum());new=subset(data,take)
   merged=concat(sample.get(study),new)
   # Sort by a stable 128-bit sequence hash, then keep one representative per
   # exact-CDR3/tetrad/loop-length proxy. This is not biological clonotyping.
   order=np.argsort(merged['seq_hash']);merged=subset(merged,order)
   _,unique=np.unique(merged['clone_hash'],return_index=True);unique=unique  # np.unique sorts clone hashes: uniform proxy-group sampling
   sample[study]=subset(merged,unique[:args.cap])
  if ci%20==0:print('Chunks',ci,'studies',len(sample),flush=True)
 census={str(k):int(v) for k,v in census.items()};primary={str(k):int(v) for k,v in primary.items()}
 eligible=sorted([str(k) for k in sample if str(k).startswith('PRJ') and len(sample[k]['X'])>=1000],key=lambda x:hashlib.sha256(('VHH-2026-11-21|'+x).encode()).hexdigest())
 assert len(eligible)>=4,eligible
 heldout=eligible[:2];discovery=eligible[2:]
 train_hash=np.unique(np.concatenate([sample[s]['seq_hash'] for s in discovery]));train_clone=np.unique(np.concatenate([sample[s]['clone_hash'] for s in discovery]));removed={}
 for s in heldout:
  mask=~(np.isin(sample[s]['seq_hash'],train_hash)|np.isin(sample[s]['clone_hash'],train_clone));removed[s]=int((~mask).sum());sample[s]=subset(sample[s],mask)
 data={}
 for s in sorted(sample):data=concat(data,sample[s])
 target=CACHE/'study_sample.npz';np.savez(target,**data)
 report={'census_after_basic_qc':census,'primary_identity_counts':primary,'sample_cap_per_study':args.cap,'sample_counts':{str(s):len(v['X']) for s,v in sample.items()},'known_studies':eligible,'discovery_studies':discovery,'heldout_studies':heldout,'removed_heldout_sequence_or_proxy_overlap':removed,'split_policy':'SHA256 sorted study names using VHH-2026-11-21 seed; first two known studies held out; counts only used for eligibility','features':reports[0]['features'],'aa_encoding':reports[0]['aa_encoding'],'preparation_stats':dict(sum((collections.Counter(r['stats']) for r in reports),collections.Counter())),'sample_sha256':hashlib.sha256(target.read_bytes()).hexdigest()}
 (ROOT/'analysis/pattern_discovery/data_manifest.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':main()
