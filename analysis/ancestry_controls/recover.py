"""Recover full CDR3 and run labels without changing the selected representatives."""
import hashlib,json,re,sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent;ROOT=P.parents[1];CACHE=ROOT/'.cache/ancestry_controls';STUDIES=json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text())['known_studies'];FEATURES=json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text())['features']
def targets():
 out={};n=0
 for s in STUDIES:
  with np.load(ROOT/'.cache/rule_regeneration/studies'/f'{s}.npz') as d:
   f=d['features'];lengths=f[:,[FEATURES.index(r+'_len') for r in ['fr1','cdr1','fr2','cdr2','fr3','cdr3','fr4']]].astype(int)
   for h,le,end in zip(d['seq_hash'],lengths,d['cdr3_end']):out[h.tobytes()]=(int(le[:5].sum()),int(le[5]),int(le.sum()),bytes(end),s)
 return out

def one(path):
 dst=CACHE/('recovered_'+Path(path).stem+'.npz')
 if dst.exists():return str(dst)
 t=targets();records={};scanned=0;conflicts=0
 for df in pd.read_csv(path,usecols=['aa_v_full','ids'],dtype=str,keep_default_na=False,chunksize=100000):
  for seq,ids in zip(df.aa_v_full,df.ids):
   h=hashlib.blake2b(seq.encode(),digest_size=16).digest();v=t.get(h)
   if v is None:continue
   lo,n,full,end,study=v;studies=sorted(set(re.findall(r'PRJ(?:NA|EB|DB)\d+',ids)))
   if studies!=[study]:continue
   c=seq[lo:lo+n];assert len(seq)==full and len(c)==n and c[-3:].encode()==end
   runs=sorted(set(re.findall(r'[SED]RR\d+',ids)));run=runs[0] if len(runs)==1 else 'ambiguous'
   if h in records and records[h][1]!=run:run='ambiguous';conflicts+=1
   records[h]=(c,run,study)
  scanned+=len(df)
  if scanned%1000000==0:print(Path(path).name,scanned,len(records),flush=True)
 keys=list(records);np.savez_compressed(dst,seq_hash=np.asarray(keys,dtype='V16'),cdr3=np.asarray([records[h][0] for h in keys],dtype='S80'),run=np.asarray([records[h][1] for h in keys],dtype='U24'),study=np.asarray([records[h][2] for h in keys],dtype='U24'))
 return str(dst)
def main():
 with ProcessPoolExecutor(max_workers=4) as pool:
  futures=[pool.submit(one,str(p)) for p in (ROOT/'.cache/pattern_mining/input').glob('*.csv')]
  for f in as_completed(futures):print('Completed',f.result(),flush=True)
 lookup={}
 for p in CACHE.glob('recovered_*.npz'):
  with np.load(p) as d:
   for h,c,r,s in zip(d['seq_hash'],d['cdr3'],d['run'],d['study']):
    key=h.tobytes();val=(c,str(r),str(s))
    if key in lookup and lookup[key]!=val:val=(c,'ambiguous',str(s))
    lookup[key]=val
 audit={}
 for s in STUDIES:
  with np.load(ROOT/'.cache/rule_regeneration/studies'/f'{s}.npz') as d:h=d['seq_hash']
  vals=[lookup.get(v.tobytes(),(b'','unrecovered',s)) for v in h];c=np.array([v[0] for v in vals],dtype='S80');r=np.array([v[1] for v in vals],dtype='U24');np.savez_compressed(CACHE/(s+'_provenance.npz'),seq_hash=h,cdr3=c,run=r);audit[s]={'n':len(h),'recovered':int(np.sum(c!=b'')),'usable_run':int(np.sum((r!='unrecovered')&(r!='ambiguous'))),'ambiguous':int(np.sum(r=='ambiguous'))};print(s,audit[s],flush=True)
 (P/'recovery_audit.json').write_text(json.dumps(audit,indent=2))
if __name__=='__main__':main()
