"""Streaming matched annotation audit and review-only rule bundles."""
import argparse,collections,hashlib,json,pickle,sys,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'analysis/pattern_discovery'))
from prepare import encode_one,SingleChainAnnotator,FEATURES,AA
POSITIONS=[p for p in range(1,129) if (p<=26 or 39<=p<=55 or 66<=p<=104 or p>=118) and p not in {1,2,3,10,73,126,127,128}]
VERNIER={42,49,50,52,66,67,68,69,71,76,78,82,87,89,91,94}
FAMILIES=['F_C2','F_C4','Y_C2','Y_C4','VH_like','VHH_W52','Other_VHH']
ENC={a:i+1 for i,a in enumerate(AA)};ARMS=['legacy_full','matched_old','matched_cdr3_corrected','corrected_full']

def family(x,cys):
 out=np.full(len(x),'Other_VHH',dtype='U10')
 for a in ['F','Y']:
  for n in [2,4]:out[(x[:,41]==ENC[a])&((cys>=4)==(n==4))]=f'{a}_C{n}'
 out[x[:,51]==ENC['W']]='VHH_W52';out[x[:,49]==ENC['L']]='VH_like';return out

def truncation(x):return (np.sum(x[:,3:26]>0,axis=1)>=20)&(np.sum(x[:,117:125]>0,axis=1)>=6)
def corrected_complete(x,cdr3_length):return truncation(x)&(np.asarray(cdr3_length)>0)

def conditions(fam,hall,length,charge,cys,last):
 lc=np.asarray(['short','medium','long'])[np.digitize(length,[8,14],right=True)]
 qc=np.where(charge<=-2,'negative',np.where(charge>=2,'positive','neutral'))
 cc=np.asarray(['no_cys','one_cys','multi_cys'])[np.minimum(cys,2).astype(int)]
 return np.column_stack([np.char.add('family=',fam),np.char.add('hallmarks=',hall),np.char.add('cdr3_len=',lc),np.char.add('cdr3_charge=',qc),np.char.add('cdr3_cys=',cc),np.char.add('cdr3[-1]=',last)])

class Counts:
 def __init__(self):self.rows={};self.triplets=collections.Counter();self.n=0
 def add(self,x,fam,hall,length,charge,cys,end):
  n=len(x)
  if not n:return
  if np.any(np.asarray(length)<=0):raise ValueError('Rules require a nonempty annotated CDR3')
  self.n+=n;tokens=conditions(fam,hall,length,charge,cys,np.asarray([e[-1:] for e in end]))
  keys=np.char.add(np.char.add(fam[:,None],'|'),tokens);unique,inv=np.unique(keys.reshape(-1),return_inverse=True)
  z=csr_matrix((np.ones(n*6,np.int32),(np.repeat(np.arange(n),6),inv)),shape=(n,len(unique)))
  a=csr_matrix((np.ones(n*len(POSITIONS),np.int32),(np.repeat(np.arange(n),len(POSITIONS)),(np.arange(len(POSITIONS))*21+x[:,np.asarray(POSITIONS)-1]).reshape(-1))),shape=(n,len(POSITIONS)*21))
  counts=(z.T@a).toarray().reshape(len(unique),len(POSITIONS),21)
  for k,row in zip(unique,counts):
   if k in self.rows:self.rows[k]+=row
   else:self.rows[k]=row.astype(np.int64)
  rhs=x[:,117:120];mask=(rhs>0).all(1)&(np.char.str_len(end)>=3)
  if mask.any():
   rr=np.asarray([''.join(AA[v-1] for v in row) for row in rhs[mask]])
   tt=np.char.add(np.char.add(np.char.add(np.char.add(fam[mask],'|'),end[mask]),'|'),rr)
   names,number=np.unique(tt,return_counts=True);self.triplets.update({str(k):int(v) for k,v in zip(names,number)})
 def merge(self,other):
  self.n+=other.n;self.triplets.update(other.triplets)
  for k,v in other.rows.items():
   if k in self.rows:self.rows[k]+=v
   else:self.rows[k]=v.copy()

def process(path,cache,limit=None):
 path=Path(path);output=Path(cache)/(path.name+'.pkl')
 if output.exists():return str(output)
 ann=SingleChainAnnotator(chains=['H'],scheme='imgt');counts={a:Counts() for a in ARMS};stats=collections.Counter();transitions={k:collections.Counter() for k in ['length','charge','cysteine','family','terminal_triplet']};start=time.perf_counter()
 cols=['aa_v_full','cdr3','hallmarks']+[f'imgt_{p}' for p in range(1,129)]
 for ci,df in enumerate(pd.read_csv(path,usecols=cols,dtype=str,keep_default_na=False,chunksize=25000,nrows=limit)):
  n=len(df);seqs=df.aa_v_full.tolist();oldcdr=df.cdr3.to_numpy(dtype=str);oldx=np.zeros((n,128),np.uint8)
  for p in range(1,129):oldx[:,p-1]=df[f'imgt_{p}'].map(ENC).fillna(0).to_numpy(np.uint8)
  oldcys=np.asarray([s.count('C') for s in seqs]);of=family(oldx,oldcys);oh=df.hallmarks.to_numpy(dtype=str)
  fallback=np.asarray([''.join(AA[v-1] if v else '-' for v in row) for row in oldx[:,[41,48,49,51]]]);oh=np.where(np.char.str_len(oh)>0,oh,fallback)
  olen=np.char.str_len(oldcdr);oq=np.asarray([sum(s.count(a) for a in 'RKH')-sum(s.count(a) for a in 'DE') for s in oldcdr]);oc=np.char.count(oldcdr,'C');oe=np.asarray([s[-3:] for s in oldcdr]);oldvalid=truncation(oldx)&(olen>0)&np.asarray([set(s)<=set(AA) for s in oldcdr])
  nx=np.zeros((n,128),np.uint8);nf=np.zeros((n,len(FEATURES)),np.float32);nh=np.full(n,'----',dtype='U4');ne=np.full(n,'',dtype='U3');primary=np.zeros(n,bool)
  for i,(seq,an) in enumerate(zip(seqs,ann.analyze_seqs(seqs))):
   rec,error=encode_one(seq,an)
   if error:stats['excluded_'+error]+=1;continue
   nx[i]=rec[0];nf[i]=rec[1];nh[i]=rec[4];ne[i]=rec[7];primary[i]=rec[5]>=.8
  primary&=truncation(nx);nl=nf[:,FEATURES.index('cdr3_len')].astype(int);stats['excluded_empty_corrected_cdr3_after_primary_completeness']+=int(np.sum(primary&(nl==0)));primary&=nl>0;nq=np.rint(nf[:,FEATURES.index('cdr3_charge')]+nf[:,FEATURES.index('cdr3_his_frac')]*nl).astype(int);nc=nf[:,FEATURES.index('cdr3_cys')].astype(int);totalc=np.sum(nf[:,[j for j,s in enumerate(FEATURES) if s.endswith('_cys')]],axis=1);fam=family(nx,totalc);matched=oldvalid&primary
  for arm,mask,x,f,h,l,q,c,e in [('legacy_full',oldvalid,oldx,of,oh,olen,oq,oc,oe),('matched_old',matched,oldx,of,oh,olen,oq,oc,oe),('matched_cdr3_corrected',matched,oldx,of,oh,nl,nq,nc,ne),('corrected_full',primary,nx,fam,nh,nl,nq,nc,ne)]:counts[arm].add(x[mask],f[mask],h[mask],l[mask],q[mask],c[mask],e[mask])
  for key,before,after in [('length',np.digitize(olen,[8,14],right=True),np.digitize(nl,[8,14],right=True)),('charge',np.where(oq<=-2,0,np.where(oq>=2,2,1)),np.where(nq<=-2,0,np.where(nq>=2,2,1))),('cysteine',np.minimum(oc,2),np.minimum(nc,2)),('family',of,fam),('terminal_triplet',oe,ne)]:
   pairs=np.char.add(np.char.add(before[matched].astype(str),' -> '),after[matched].astype(str));names,num=np.unique(pairs,return_counts=True);transitions[key].update({str(k):int(v) for k,v in zip(names,num)})
  stats['input_rows']+=n;stats['legacy_rows']+=int(oldvalid.sum());stats['matched_rows']+=int(matched.sum());stats['corrected_rows']+=int(primary.sum());stats['matched_cdr3_length_changed']+=int(np.sum(matched&(olen!=nl)));stats['matched_framework_changed']+=int(np.sum(matched&np.any(oldx[:,np.asarray(POSITIONS)-1]!=nx[:,np.asarray(POSITIONS)-1],axis=1)))
  if ci%10==0:print(path.name,ci,dict(stats),flush=True)
 record={'counts':counts,'stats':dict(stats),'transitions':transitions,'seconds':time.perf_counter()-start,'input':str(path)}
 with output.open('wb') as f:pickle.dump(record,f,protocol=5)
 return str(output)

def extract(counts,permissive_triplets=False,vernier=False):
 result=[]
 for key,table in sorted(counts.rows.items()):
  fam,cond=key.split('|',1);baseline=counts.rows[fam+'|family='+fam]
  for i,p in enumerate(POSITIONS):
   if vernier and p not in VERNIER:continue
   if p in {42,49,50,52} and cond.startswith(('hallmarks=','family=')):continue
   n=int(table[i,1:].sum());b=int(baseline[i,1:].sum());total=int(table[i].sum())
   if n<5000 or not b:continue
   for code in np.argsort(-table[i,1:])+1:
    k=int(table[i,code]);conf=k/n;base=int(baseline[i,code])/b;lift=conf/base if base else 0
    if k<250 or conf<.7 or lift<1.1:continue
    aa=AA[code-1];suggestion={'aa':aa,'rank':1,'support':k,'confidence':round(conf,4),'confidence_all':round(k/total,4),'lift':round(lift,4),'baseline_prob':round(base,4)}
    result.append({'family':fam,'condition':cond,'condition_tokens':[cond],'position':f'IMGT{p}','position_num':p,'suggested_aa':aa,'support':k,'confidence':suggestion['confidence'],'confidence_all':suggestion['confidence_all'],'lift':suggestion['lift'],'baseline_prob':suggestion['baseline_prob'],'n_valid_for_condition_at_position':n,'n_total_for_condition':total,'suggestions':[suggestion],'source':'corrected_annotation_audit_2026-11-21','rule_type':'cdr_to_imgt'})
    break
 baselines=collections.defaultdict(collections.Counter);junctions=collections.defaultdict(collections.Counter)
 for key,k in counts.triplets.items():
  fam,lhs,rhs=key.split('|');baselines[fam][rhs]+=k;junctions[(fam,lhs)][rhs]+=k
 for (fam,lhs),rhs_counts in sorted(junctions.items()):
  n=sum(rhs_counts.values());rhs,k=max(rhs_counts.items(),key=lambda x:(x[1],x[0]));conf=k/n;base=baselines[fam][rhs]/sum(baselines[fam].values());lift=conf/base
  if n<(50 if permissive_triplets else 250) or (not permissive_triplets and k<250) or conf<.7 or lift<1.1:continue
  suggestion={'aa':rhs,'rank':1,'support':int(k),'confidence':round(conf,4),'confidence_all':round(conf,4),'lift':round(lift,4),'baseline_prob':round(base,4)}
  result.append({'family':fam,'condition':f'family={fam} AND cdr3_end={lhs}','condition_tokens':[f'family={fam}',f'cdr3_end={lhs}'],'position':'TRIPLET:cdr3_fr4','position_num':0,'suggested_aa':rhs,'support':int(k),'confidence':suggestion['confidence'],'confidence_all':suggestion['confidence_all'],'lift':suggestion['lift'],'baseline_prob':suggestion['baseline_prob'],'n_valid_for_condition_at_position':int(n),'n_total_for_condition':int(n),'suggestions':[suggestion],'source':'corrected_annotation_audit_2026-11-21','rule_type':'triplet'})
 return result

def main():
 p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3);p.add_argument('--limit',type=int);p.add_argument('--cache',type=Path,default=ROOT/'.cache/rule_regeneration');args=p.parse_args()
 destination=HERE
 if args.limit is not None:
  if args.limit<1:p.error('--limit must be positive')
  args.cache=args.cache/f'smoke_{args.limit}';destination=HERE/'smoke'/str(args.limit)
 args.cache.mkdir(parents=True,exist_ok=True);destination.mkdir(parents=True,exist_ok=True);paths=sorted((ROOT/'.cache/pattern_mining/input').glob('*.csv'))
 totals={a:Counts() for a in ARMS};stats=collections.Counter();trans={k:collections.Counter() for k in ['length','charge','cysteine','family','terminal_triplet']};files=[]
 with ProcessPoolExecutor(max_workers=args.workers) as pool:
  jobs=[pool.submit(process,str(path),str(args.cache),args.limit) for path in paths]
  for job in as_completed(jobs):
   path=job.result();files.append(path)
   with open(path,'rb') as f:r=pickle.load(f)
   for arm in ARMS:totals[arm].merge(r['counts'][arm])
   stats.update(r['stats'])
   for k in trans:trans[k].update(r['transitions'][k])
   print('Merged',Path(path).name,flush=True)
 with (args.cache/'combined.pkl').open('wb') as f:pickle.dump(totals,f,protocol=5)
 output=destination/'bundles';output.mkdir(exist_ok=True);manifest={'status':'Review only; designer active bundles unchanged','schema':'imgt_v2, RKH-DE charge','row_limit_per_shard':args.limit,'stats':dict(stats),'transitions':{k:dict(v) for k,v in trans.items()},'shards':files,'bundles':{}}
 for arm,c in totals.items():
  for policy in ['legacy_triplet_threshold','strict_support']:
   for scope in ['all','vernier']:
    rules=extract(c,policy.startswith('legacy'),scope=='vernier');name=f'{arm}_{scope}_{policy}.json';payload=json.dumps(rules,indent=2)+'\n';(output/name).write_text(payload);manifest['bundles'][name]={'rules':len(rules),'single':sum(r['rule_type']=='cdr_to_imgt' for r in rules),'triplets':sum(r['rule_type']=='triplet' for r in rules),'records':c.n,'sha256':hashlib.sha256(payload.encode()).hexdigest()}
 (destination/'regeneration_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');print('COMPLETE',dict(stats),flush=True)
if __name__=='__main__':main()
