"""Re-number archived rows, preserving insertions and study provenance in local arrays."""
import argparse,collections,hashlib,json,os,re,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import numpy as np
import pandas as pd
from antpack import SingleChainAnnotator
ROOT=Path(__file__).resolve().parents[2]
AA='ACDEFGHIKLMNPQRSTVWY';ENC={a:i+1 for i,a in enumerate(AA)}
REGIONS=[('fr1',1,26),('cdr1',27,38),('fr2',39,55),('cdr2',56,65),('fr3',66,104),('cdr3',105,117),('fr4',118,128)]
FEATURES=[r+'_'+metric for r,_,_ in REGIONS for metric in ['len','charge','cys','aromatic_frac','hydrophobic_frac','gly_frac','pro_frac','his_frac']]
LABEL_BASE={str(i):i for i in range(1,129)}

def encode_one(seq,annotation):
 labels,identity,chain,error=annotation
 if chain!='H' or identity<.65:return None,'low_numbering_identity'
 valid=[i for i,l in enumerate(labels) if l!='-']
 if not valid:return None,'unannotated'
 lo,hi=valid[0],valid[-1]+1;domain=seq[lo:hi];labs=labels[lo:hi]
 if '-' in labs or any(a not in ENC for a in domain) or not 90<=len(domain)<=180:return None,'invalid_domain'
 x=np.zeros(128,dtype=np.uint8);parts={r:[] for r,_,_ in REGIONS};insertions=0
 for aa,label in zip(domain,labs):
  base=LABEL_BASE.get(label)
  if base is None:base=int(re.match(r'\d+',label)[0]);insertions+=1
  else:x[base-1]=ENC[aa]
  for region,left,right in REGIONS:
   if left<=base<=right:parts[region].append(aa);break
 parts={k:''.join(v) for k,v in parts.items()}
 if ''.join(parts[r] for r,_,_ in REGIONS)!=domain:return None,'region_reconstruction_failed'
 if x[22]!=ENC['C'] or x[103]!=ENC['C']:return None,'canonical_pair_absent'
 features=[]
 for r,_,_ in REGIONS:
  s=parts[r];n=len(s);c=collections.Counter(s)
  features.extend([n,c['K']+c['R']-c['D']-c['E'],c['C'],sum(c[a] for a in 'FWY')/max(1,n),sum(c[a] for a in 'AVILMFWY')/max(1,n),c['G']/max(1,n),c['P']/max(1,n),c['H']/max(1,n)])
 hallmark=''.join(AA[x[i-1]-1] if x[i-1] else '-' for i in [42,49,50,52])
 digest=hashlib.blake2b(domain.encode(),digest_size=16).digest()
 clone=hashlib.blake2b((hallmark+'|'+parts['cdr3']+'|'+str(len(parts['cdr1']))+'|'+str(len(parts['cdr2']))).encode(),digest_size=16).digest()
 return (x,features,digest,clone,hallmark,identity,len(domain),parts['cdr3'][-3:],insertions,len(parts['cdr3'])),None

def process(path,output,chunk_size):
 path=Path(path);output=Path(output)/path.stem;output.mkdir(parents=True,exist_ok=True)
 done=output/'complete.json'
 if done.exists():return json.loads(done.read_text())
 ann=SingleChainAnnotator(chains=['H'],scheme='imgt');stats=collections.Counter();study_counts=collections.Counter();start=time.perf_counter();files=[]
 cols=['aa_v_full','ids','source','cdr3','family']
 for ci,df in enumerate(pd.read_csv(path,usecols=cols,dtype=str,keep_default_na=False,chunksize=chunk_size)):
  seqs=df.aa_v_full.tolist();annotations=ann.analyze_seqs(seqs);records=[];studies=[];accessions=[]
  for row,an in zip(df.itertuples(index=False,name=None),annotations):
   item=dict(zip(df.columns,row));seq=item['aa_v_full'];stats['rows']+=1
   rec,error=encode_one(seq,an)
   if error:stats[error]+=1;continue
   ids=item['ids'];matches=sorted(set(re.findall(r'PRJ(?:NA|EB|DB)\d+',ids)))
   study=matches[0] if len(matches)==1 else 'unknown_'+item['source']
   accession=re.search(r'[SED]RR\d+',ids);accession=accession[0] if accession else ''
   study_counts[study]+=1;stats['accepted']+=1;stats['primary_identity']+=rec[5]>=.8
   stats['cdr3_length_corrected']+=rec[-1]!=len(item['cdr3']);stats['has_insertions']+=rec[-2]>0
   records.append(rec);studies.append(study);accessions.append(accession)
  if not records:continue
  p=output/f'chunk_{ci:04d}.npz'
  np.savez(p,X=np.stack([r[0] for r in records]),features=np.asarray([r[1] for r in records],dtype=np.float32),seq_hash=np.asarray([r[2] for r in records],dtype='V16'),clone_hash=np.asarray([r[3] for r in records],dtype='V16'),hallmark=np.asarray([r[4] for r in records],dtype='S4'),identity=np.asarray([r[5] for r in records],dtype=np.float32),domain_length=np.asarray([r[6] for r in records],dtype=np.uint16),cdr3_end=np.asarray([r[7] for r in records],dtype='S3'),study=np.asarray(studies,dtype='U32'),accession=np.asarray(accessions,dtype='U20'))
  files.append(str(p.relative_to(ROOT)));print(path.name,ci,dict(stats),flush=True)
 report={'input':str(path),'size':path.stat().st_size,'stats':dict(stats),'study_counts':dict(study_counts),'chunks':files,'seconds':time.perf_counter()-start,'features':FEATURES,'aa_encoding':AA,'numberer':'AntPack0.3.8.6.3 IMGT','canonical_pair_required':True}
 done.write_text(json.dumps(report,indent=2)+'\n');return report

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,default=ROOT/'.cache/pattern_mining/input');p.add_argument('--output',type=Path,default=ROOT/'.cache/pattern_mining/encoded');p.add_argument('--workers',type=int,default=4);args=p.parse_args();args.output.mkdir(parents=True,exist_ok=True)
 paths=sorted(args.input.glob('*.csv'));assert len(paths)==8
 reports=[]
 with ProcessPoolExecutor(max_workers=args.workers) as pool:
  futures=[pool.submit(process,str(path),str(args.output),50000) for path in paths]
  for future in as_completed(futures):reports.append(future.result());(args.output/'manifest.json').write_text(json.dumps(reports,indent=2)+'\n')
 print('COMPLETE',sum(x['stats']['rows'] for x in reports),'rows',flush=True)
if __name__=='__main__':main()
