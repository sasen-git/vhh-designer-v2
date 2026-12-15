"""Locked-study replication and focused higher-order contingency analysis."""
import csv,json,math
from pathlib import Path
import numpy as np
from scipy.stats import chi2
from matrices import pair_table,context_groups,discretize,mi
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent

def mh(tables):
 a=np.array([t[1,1] for t in tables],float);b=np.array([t[1,0] for t in tables],float);c=np.array([t[0,1] for t in tables],float);d=np.array([t[0,0] for t in tables],float);n=a+b+c+d
 valid=(n>1)&((a+b)>0)&((c+d)>0)&((a+c)>0)&((b+d)>0)
 a,b,c,d,n=[v[valid] for v in [a,b,c,d,n]]
 if not len(n):return {'n':0,'odds_ratio':None,'p_proxy_units':1.}
 num=np.sum(a*d/n);den=np.sum(b*c/n);odds=float(num/den) if den>0 else None
 expected=(a+b)*(a+c)/n;var=(a+b)*(c+d)*(a+c)*(b+d)/(n*n*(n-1))
 z=float((a-expected).sum()/np.sqrt(var.sum())) if var.sum()>0 else 0.
 return {'n':int(n.sum()),'strata':len(n),'odds_ratio':odds,'z_proxy_units':z,'p_proxy_units':float(chi2.sf(z*z,1)),'cells_sum':[int(v.sum()) for v in [a,b,c,d]]}

def state_tables(tables,a,b):
 out=[]
 for t in tables:
  aa=t[a,b];ra=t[a,:].sum();cb=t[:,b].sum();n=t.sum();out.append(np.array([[n-ra-cb+aa,cb-aa],[ra-aa,aa]]))
 return out

def binary_tables(X,Y,groups):
 tables=[]
 for _,_,idx in groups:
  valid=(X[idx]>=0)&(Y[idx]>=0);x=X[idx][valid];y=Y[idx][valid]
  if len(x):tables.append(np.bincount(x*2+y,minlength=4).reshape(2,2))
 return tables

def bh(p):
 p=np.asarray(p);order=np.argsort(p);q=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1];out=np.empty(len(p));out[order]=np.minimum(1,q);return out

def ipf(counts,max_order=2,alpha=.5):
 from itertools import combinations
 target=np.asarray(counts,float)+alpha;target/=target.sum();fit=np.ones_like(target);fit/=fit.sum();axes=tuple(range(target.ndim));margins=[]
 for keep in combinations(axes,max_order):
  remove=tuple(a for a in axes if a not in keep);margins.append((remove,target.sum(axis=remove,keepdims=True)))
 for _ in range(1000):
  before=fit.copy()
  for remove,margin in margins:fit*=margin/fit.sum(axis=remove,keepdims=True)
  if np.max(np.abs(fit-before))<1e-11:break
 return target,fit

def main():
 manifest=json.loads((HERE/'data_manifest.json').read_text());short=json.loads((HERE/'discovery_shortlist.json').read_text())
 with np.load(ROOT/'.cache/pattern_mining/study_sample.npz') as f:data={k:f[k] for k in f.files}
 X=data['X'].astype(int);studies=data['study'];features=discretize(data,manifest['features']);train=np.isin(studies,manifest['discovery_studies']);groups=context_groups(data,train)
 choices=[];study_groups={s:context_groups(data,studies==s) for s in manifest['known_studies']};study_only_groups={s:context_groups(data,studies==s,False) for s in manifest['known_studies']};train_study_only=context_groups(data,train,False)
 for row in short['pairs']:
  p,q=row['p'],row['q'];table=pair_table(X[train,p-1],X[train,q-1]);best=None
  strata=[pair_table(X[idx,p-1],X[idx,q-1]) for _,_,idx in groups]
  # State choice uses discovery only; all four cells must have 100 records.
  for a in range(1,21):
   if table[a,:].sum()<100:continue
   for b in range(1,21):
    n=table.sum();aa=table[a,b];bb=table[a,:].sum()-aa;cc=table[:,b].sum()-aa;dd=n-aa-bb-cc
    if min(aa,bb,cc,dd)<100:continue
    result=mh(state_tables(strata,a,b));score=abs(result.get('z_proxy_units',0))
    if result['odds_ratio'] and (best is None or score>best[0]):best=(score,a,b,result)
  if best:choices.append({'kind':'framework_pair','p':p,'q':q,'a':best[1],'b':best[2],'discovery':best[3]})
  print('Locked discovery pair',p,q,flush=True)
 for row in short['cdr']+short.get('hallmark_cdr',[]):
  p=row['position'];name=row['feature'];y=features[name];table=pair_table(X[train,p-1],y[train],21,4);best=None
  conditioning='study_only' if row['hallmark_defining'] else 'study_and_hallmark'
  cg=train_study_only if conditioning=='study_only' else groups
  strata=[pair_table(X[idx,p-1],y[idx],21,4) for _,_,idx in cg]
  for a in range(1,21):
   for b in [1,2,3]:
    aa=table[a,b];bb=table[a,:].sum()-aa;cc=table[:,b].sum()-aa;dd=table.sum()-aa-bb-cc
    if min(aa,bb,cc,dd)<100:continue
    result=mh(state_tables(strata,a,b));score=abs(result.get('z_proxy_units',0))
    if result['odds_ratio'] and (best is None or score>best[0]):best=(score,a,b,result)
  if best:choices.append({'kind':'cdr_framework','p':p,'feature':name,'a':best[1],'b':best[2],'conditioning':conditioning,'discovery':best[3]})
  print('Locked discovery CDR',p,name,flush=True)
 # Save state choices before looking at either held-out study.
 (HERE/'locked_state_choices.json').write_text(json.dumps(choices,indent=2)+'\n')
 for choice in choices:
  bx=np.where(X[:,choice['p']-1]>0,(X[:,choice['p']-1]==choice['a']).astype(int),-1)
  by=np.where(X[:,choice['q']-1]>0,(X[:,choice['q']-1]==choice['b']).astype(int),-1) if choice['kind']=='framework_pair' else (features[choice['feature']]==choice['b']).astype(int)
  choice['by_study']={}
  for study in manifest['known_studies']:
   st=study_only_groups[study] if choice.get('conditioning')=='study_only' else study_groups[study];choice['by_study'][study]=mh(binary_tables(bx,by,st))
  held=[choice['by_study'][s] for s in manifest['heldout_studies']]
  choice['validation_max_p_proxy_units']=max(x['p_proxy_units'] for x in held)
  sign=choice['discovery']['odds_ratio']>1
  choice['replicated_direction']=all(x['odds_ratio'] is not None and (x['odds_ratio']>1)==sign and min(x.get('cells_sum',[0]))>=100 for x in held)
 qvals=bh([c['validation_max_p_proxy_units'] for c in choices])
 for c,q in zip(choices,qvals):c['validation_bh_q_proxy_units']=float(q);c['screen_pass']=bool(c['replicated_direction'] and q<=.05 and all(x['odds_ratio']>=1.5 or x['odds_ratio']<=1/1.5 for s,x in c['by_study'].items() if s in manifest['heldout_studies']))
 # Follow discovery-selected pairs with a predeclared CDR3-length interaction.
 high=[];length=features['cdr3_len'];aromatic=(data['features'][:,manifest['features'].index('cdr3_aromatic_frac')]>=.15).astype(int)
 for c in [x for x in choices if x['kind']=='framework_pair'][:15]:
  p,q=c['p'],c['q'];bx=(X[:,p-1]==c['a']).astype(int);by=(X[:,q-1]==c['b']).astype(int);base=(X[:,p-1]>0)&(X[:,q-1]>0)&(data['hallmark']==b'FERG')
  trainidx=train&base;count=np.bincount((bx[trainidx]*2+by[trainidx])*3+length[trainidx]-1,minlength=12).reshape(2,2,3)
  full,pair=ipf(count);record={'p':p,'q':q,'a':c['a'],'b':c['b'],'context':'FERG + CDR3 length bins <=8 / 9–14 / >=15','discovery_n':int(count.sum()),'discovery_interaction_bits':float(np.sum(full*np.log2(full/pair))),'validation':{}}
  for study in manifest['heldout_studies']:
   idx=base&(studies==study);test=np.bincount((bx[idx]*2+by[idx])*3+length[idx]-1,minlength=12).reshape(2,2,3);n=test.sum();vfull,vpair=ipf(test)
   record['validation'][study]={'n':int(n),'min_cell':int(test.min()),'interaction_bits':float(np.sum(vfull*np.log2(vfull/vpair))),'heldout_gain_bits_per_record':float(np.sum(test*np.log2(full/pair))/n) if n else None,'counts':test.tolist()}
  qualifies=all(v['n']>=1000 and v['min_cell']>=10 and v['heldout_gain_bits_per_record']>.005 for v in record['validation'].values())
  record['eligible_for_fourth_order']=qualifies
  record['status']='Exploratory higher-order screen; fourth-order follow-up reuses validation and needs a fresh independent test.'
  if qualifies:
   idx=trainidx;counts4=np.bincount((((bx[idx]*2+by[idx])*3+length[idx]-1)*2+aromatic[idx]),minlength=24).reshape(2,2,3,2);full4,lower4=ipf(counts4,max_order=3);record['fourth_order']={}
   for study in manifest['heldout_studies']:
    idx=base&(studies==study);test4=np.bincount((((bx[idx]*2+by[idx])*3+length[idx]-1)*2+aromatic[idx]),minlength=24).reshape(2,2,3,2);n=test4.sum();record['fourth_order'][study]={'n':int(n),'min_cell':int(test4.min()),'gain_bits_per_record':float(np.sum(test4*np.log2(full4/lower4))/n) if n else None}
  high.append(record)
 report={'choices':choices,'higher_order':high,'statistical_warning':'CMH and BH values use exact-CDR3 proxy units, not proven independent biological lineages. Study replication reduces, but does not eliminate, ancestry/selection confounding. Screen_pass means replicated descriptive association, not functional epistasis.','heldout_studies':manifest['heldout_studies']}
 (HERE/'validation_results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print('Replicated descriptive screens',sum(c['screen_pass'] for c in choices),'/',len(choices));print('Fourth-order eligible',sum(x['eligible_for_fourth_order'] for x in high))
if __name__=='__main__':main()
