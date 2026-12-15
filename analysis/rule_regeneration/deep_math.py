"""Direct 3/4-way categorical search with lower-margin-preserving evidence.

The conditional e statistic is an exact exponential tilt on the binary
contingency-table fiber, not a reproduction of a paper's optimal e statistic.
Its mathematical calibration assumes independent multinomial sampling units;
the repertoire proxies do not establish that biological assumption.
"""
import csv,itertools,json,math,sys,time
from pathlib import Path
import numpy as np
from scipy.special import gammaln,logsumexp
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'analysis/pattern_discovery'))
from matrices import FW,HALL,discretize,mi
from validate import ipf

def parity(order):return np.asarray([(-1.)**i.bit_count() for i in range(2**order)])
def contrast(counts,alpha=.5):
 a=np.asarray(counts).reshape(-1)+alpha;s=parity(int(round(np.log2(len(a)))))
 theta=float(s@np.log(a));se=float(np.sqrt(np.sum(1/a)));return theta,se

def fiber(counts):
 a=np.asarray(counts,dtype=int).reshape(-1);s=parity(int(round(np.log2(len(a))))).astype(int)
 delta=np.arange(-int(a[s>0].min()),int(a[s<0].min())+1);tables=a[None,:]+delta[:,None]*s[None,:]
 logw=-gammaln(tables+1).sum(1);return delta,tables,logw

def conditional_loge(counts,theta):
 delta,_,logw=fiber(counts);return float(logsumexp(logw)-logsumexp(logw+delta*theta))

def information(counts):
 k=np.asarray(counts).ndim;full,lower=ipf(counts,max_order=k-1)
 return float(np.sum(full*np.log2(full/lower)))

def table(binary,indices,rows):
 values=binary[rows][:,indices];code=values@((2**np.arange(len(indices)-1,-1,-1)).astype(int));return np.bincount(code,minlength=2**len(indices)).reshape((2,)*len(indices))

def ebh(loges,alpha=.05):
 values=np.asarray(loges);order=np.argsort(-values);eligible=np.flatnonzero(values[order]>=np.log(len(values)/(alpha*np.arange(1,len(values)+1))));selected=np.zeros(len(values),bool)
 if len(eligible):selected[order[:eligible[-1]+1]]=True
 return selected

def main():
 manifest=json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text())
 with np.load(ROOT/'.cache/pattern_mining/study_sample.npz') as f:d={k:f[k] for k in f.files}
 train=np.isin(d['study'],manifest['discovery_studies'])&(d['hallmark']==b'FERG');names=manifest['features'];cdr=discretize(d,names);variables=[]
 # Discovery-only entropy screen, one amino-acid state per framework position.
 for p in FW:
  if p in HALL or p in {1,2,3,10,73,126,127,128}:continue
  valid=d['X'][train,p-1]>0
  if valid.mean()<.95:continue
  counts=np.bincount(d['X'][train,p-1],minlength=21);code=int(np.argmax(counts[1:])+1);prob=counts[code]/counts[1:].sum()
  if .1<=prob<=.9:variables.append({'name':f'IMGT{p}={manifest["aa_encoding"][code-1]}','kind':'framework','position':p,'code':code,'entropy':float(-prob*np.log2(prob)-(1-prob)*np.log2(1-prob))})
 variables=sorted(variables,key=lambda x:(-x['entropy'],x['name']))[:30]
 loop=[]
 for name,y in cdr.items():
  counts=np.bincount(y[train],minlength=4);code=min([1,2,3],key=lambda c:abs(counts[c]/train.sum()-.5));prob=counts[code]/train.sum()
  if .1<=prob<=.9:loop.append({'name':name+' bin '+str(code),'kind':'cdr','feature':name,'code':code,'entropy':float(-prob*np.log2(prob)-(1-prob)*np.log2(1-prob))})
 variables+=sorted(loop,key=lambda x:(-x['entropy'],x['name']))[:15]
 binary=np.column_stack([(d['X'][:,v['position']-1]==v['code']).astype(np.uint8) if v['kind']=='framework' else (cdr[v['feature']]==v['code']).astype(np.uint8) for v in variables]);valid=np.column_stack([d['X'][:,v['position']-1]>0 if v['kind']=='framework' else np.ones(len(train),bool) for v in variables])
 screen=np.concatenate([np.flatnonzero(train&(d['study']==s))[:1500] for s in manifest['discovery_studies']]);screen=screen[np.all(valid[screen],axis=1)]
 order4=sorted(range(len(variables)),key=lambda j:-variables[j]['entropy'])[:24]
 scan=[];short=[];start=time.perf_counter()
 for k,indices in [(3,list(range(len(variables)))),(4,order4)]:
  rows=[]
  for combo in itertools.combinations(indices,k):
   if not any(variables[j]['kind']=='framework' for j in combo):continue
   # Duplicate indicators from the same raw feature were never created.
   counts=table(binary,combo,screen);theta,se=contrast(counts);minimum=int(counts.min())
   if minimum<10:continue
   record={'order':k,'indices':list(combo),'screen_n':int(counts.sum()),'screen_min_cell':minimum,'theta':theta,'z_screen':abs(theta)/se}
   rows.append(record)
  rows.sort(key=lambda r:-r['z_screen']);scan.extend(rows);short.extend(rows[:80]);print('Screened order',k,'eligible',len(rows),'selected',min(80,len(rows)),flush=True)
 (HERE/'interaction_search_locked.json').write_text(json.dumps({'variables':variables,'candidate_counts':{str(k):sum(r['order']==k for r in scan) for k in [3,4]},'screen_rows':len(screen),'selected':short,'selection':'All triples of selected variables and all quadruples of top-24 entropy variables; no pairwise prerequisite. At least one framework site; every screen cell >=10. Ranked by discovery-only standardized log-linear contrast.','status':'Retrospective source-separated analysis; the original validation studies were previously inspected.'},indent=2)+'\n')
 output=[]
 for number,c in enumerate(short):
  combo=c['indices'];good=np.all(valid[:,combo],axis=1)&(d['hallmark']==b'FERG');discovery_thetas=[]
  for s in manifest['discovery_studies']:
   rows=np.flatnonzero(good&(d['study']==s));ct=table(binary,combo,rows)
   if len(rows)>=500:discovery_thetas.append(contrast(ct)[0])
  theta=float(np.clip(np.median(discovery_thetas),-4,4));record={**c,'variables':[variables[j]['name'] for j in combo],'fixed_alternative_theta':theta,'by_study':{}}
  for s in manifest['known_studies']:
   rows=np.flatnonzero(good&(d['study']==s));ct=table(binary,combo,rows);th,se=contrast(ct)
   record['by_study'][s]={'n':len(rows),'min_cell':int(ct.min()),'counts':ct.tolist(),'theta':th,'contrast_se_proxy':se,'connected_information_bits':information(ct),'log_e_proxy_units':conditional_loge(ct,theta)}
  held=[record['by_study'][s] for s in manifest['heldout_studies']];record['replication_log_e']=min(x['log_e_proxy_units'] for x in held);record['same_direction_validation']=all(x['theta']*theta>0 for x in held);record['same_direction_studies']=sum(x['theta']*theta>0 for x in record['by_study'].values());record['adequate_validation_support']=all(x['n']>=1000 and x['min_cell']>=10 for x in held);record['nontrivial_validation_effect']=all(abs(x['theta'])>=math.log(2) and x['connected_information_bits']>=.001 for x in held);output.append(record)
  if number%20==0:print('Evaluated',number,flush=True)
 selected=ebh([r['replication_log_e'] for r in output])
 for r,flag in zip(output,selected):r['ebh_screen_proxy_units']=bool(flag);r['robust_screen_pass']=bool(flag and r['same_direction_validation'] and r['adequate_validation_support'] and r['nontrivial_validation_effect'] and r['same_direction_studies']>=5)
 result={'results':output,'seconds':time.perf_counter()-start,'interpretation':'Conditional exact evidence assumes independent multinomial proxy units; biological lineages are not known. e-BH is a model-based diagnostic, not certified biological FDR. All lower-order margins are held fixed in the conditional fiber. Connected information is full distribution versus all lower-order margins. No functional or causal epistasis claim.','passed':sum(r['robust_screen_pass'] for r in output)}
 (HERE/'higher_order_results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print('Completed higher-order screens',result['passed'],'/',len(output),flush=True)
if __name__=='__main__':main()
