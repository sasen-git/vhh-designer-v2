"""Recover full-loop provenance and make focal-masked AA reference groups."""
import collections,hashlib,json,re,sys,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from antpack import SingleChainAnnotator
ROOT=Path(__file__).resolve().parents[2]; HERE=Path(__file__).resolve().parent; CACHE=ROOT/'.cache/association_atlas'
sys.path.insert(0,str(ROOT/'analysis/pattern_discovery'))
import importlib.util
_spec=importlib.util.spec_from_file_location('encoded_prepare',ROOT/'analysis/pattern_discovery/prepare.py');_mod=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_mod)
AA,ENC,FEATURES=_mod.AA,_mod.ENC,_mod.FEATURES

def references():
 out=[]; skipped=[]
 for r in SeqIO.parse(HERE/'references/IGHV.fasta','fasta'):
  h=r.description.split('|');nt=str(r.seq).upper();frame=int(h[7])-1;nt=nt[frame:];nt=nt[:len(nt)//3*3];aa=''.join('-' if nt[i:i+3]=='...' else str(Seq(nt[i:i+3]).translate()) for i in range(0,len(nt),3))
  if h[3]!='F' or '*'in aa[:104] or len(aa)<104:skipped.append(h[1]);continue
  out.append({'name':h[1],'aa':aa,'accession':h[0]})
 (HERE/'references/translated.json').write_text(json.dumps({'source':'https://www.imgt.org/download/V-QUEST/IMGT_V-QUEST_reference_directory/Vicugna_pacos/IG/IGHV.fasta','download_date':'2026-11-21','sha256':hashlib.sha256((HERE/'references/IGHV.fasta').read_bytes()).hexdigest(),'functional_references':out,'excluded_nonfunctional_or_incomplete':skipped},indent=2))
 return out

def assignment(x,refs,with_cdr2=False):
 # All four neighborhood positions excluded, before any outcomes inspected.
 mask=np.array([i-1 for i in range(1,105) if i not in (12,15,39,54) and not 27<=i<=38 and (with_cdr2 or not 56<=i<=65)])
 ref=np.array([[ENC.get(a,0) for a in r['aa'][:104]] for r in refs],dtype=np.uint8)[:,mask]
 # Same comparison columns for every reference avoids rewarding a partial reference.
 mask=mask[np.all(ref>0,axis=0)];ref=np.array([[ENC.get(a,0) for a in r['aa'][:104]] for r in refs],dtype=np.uint8)[:,mask]
 names=[];ident=[];mismatch=[];unique=[];margin=[]
 for start in range(0,len(x),10000):
  v=x[start:start+10000,mask];valid=v>0;dist=np.sum((v[:,None,:]!=ref[None,:,:])&valid[:,None,:],axis=2);best=dist.min(1);tie=dist==best[:,None];sort=np.sort(dist,axis=1)
  names.extend(';'.join(refs[j]['name'] for j in np.flatnonzero(row)) for row in tie);ident.extend(1-best/np.maximum(1,valid.sum(1)));mismatch.extend(best);unique.extend(tie.sum(1)==1);margin.extend(sort[:,1]-sort[:,0])
 return {'group':np.array(names),'identity':np.array(ident),'mismatch':np.array(mismatch),'unique':np.array(unique),'margin':np.array(margin),'positions':mask+1}

def recover_one(path):
 out=CACHE/('recovered_'+Path(path).stem+'.npz')
 if out.exists():return str(out)
 targets=set()
 for study in json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text())['known_studies']:
  p=ROOT/'.cache/rule_regeneration/studies'/f'{study}.npz'
  with np.load(p) as d:targets.update(v.tobytes() for v in d['seq_hash'][d['hallmark']==b'FERG'])
 ann=SingleChainAnnotator(chains=['H'],scheme='imgt');records=[];count=0
 for df in pd.read_csv(path,usecols=['aa_v_full','ids'],dtype=str,keep_default_na=False,chunksize=100000):
  seqs=[];ids=[];hashes=[]
  for seq,src in zip(df.aa_v_full,df.ids):
   h=hashlib.blake2b(seq.encode(),digest_size=16).digest()
   if h in targets:seqs.append(seq);ids.append(src);hashes.append(h)
  for seq,src,h,an in zip(seqs,ids,hashes,ann.analyze_seqs(seqs)):
   labs=an[0];c3=''.join(a for a,l in zip(seq,labs) if l!='-' and 105<=int(re.match(r'\d+',l)[0])<=117);runs=sorted(set(re.findall(r'[SED]RR\d+',src)));studies=sorted(set(re.findall(r'PRJ(?:NA|EB|DB)\d+',src)))
   records.append((h,c3,runs[0] if len(runs)==1 else 'ambiguous_or_missing',studies[0] if len(studies)==1 else 'unknown',seq))
  count+=len(df)
  if count%1000000==0: print(Path(path).name,count,'selected',len(records),flush=True)
 np.savez_compressed(out,seq_hash=np.asarray([r[0] for r in records],dtype='V16'),cdr3=np.asarray([r[1] for r in records],dtype='S80'),run=np.asarray([r[2] for r in records]),study=np.asarray([r[3] for r in records]),sequence=np.asarray([r[4] for r in records],dtype='S200'))
 return str(out)

def main():
 refs=references();print('functional references',len(refs),flush=True)
 for study in json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text())['known_studies']:
  p=ROOT/'.cache/rule_regeneration/studies'/f'{study}.npz'
  dest=CACHE/(p.stem+'.npz')
  if dest.exists():continue
  with np.load(p) as z:d={k:z[k][z['hallmark']==b'FERG'] for k in z.files}
  a=assignment(d['X'],refs);b=assignment(d['X'],refs,True)
  np.savez_compressed(dest,**d,**{'v_'+k:v for k,v in a.items() if k!='positions'},v_plus_cdr2=b['group'])
  print(p.stem,len(d['X']),'unique',np.mean(a['unique']),'median identity',np.median(a['identity']),flush=True)
 (HERE/'references/assignment_positions.json').write_text(json.dumps({'framework_only':a['positions'].tolist(),'plus_cdr2':b['positions'].tolist(),'excluded_focal_positions':[12,15,39,54],'note':'CDR1 excluded; groups are AA reference similarity, not germline allele calls.'},indent=2))
 with ProcessPoolExecutor(max_workers=4) as pool:
  jobs=[pool.submit(recover_one,str(p)) for p in (ROOT/'.cache/pattern_mining/input').glob('*.csv')]
  for f in as_completed(jobs):print('recovered',f.result(),flush=True)
if __name__=='__main__':main()
