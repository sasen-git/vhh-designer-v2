"""Retrospective source, masked-reference and near-CDR3 sensitivity analysis."""
import collections,itertools,json,math,sys
from pathlib import Path
import numpy as np
from scipy.stats import chi2
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];CACHE=ROOT/'.cache/association_atlas'
sys.path.insert(0,str(ROOT/'analysis/rule_regeneration'))
from deep_math import contrast,information
from regenerate import ENC,FEATURES
STUDIES=json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text())['known_studies']

def table(a,b,c):return np.bincount(a.astype(int)*4+b.astype(int)*2+c.astype(int),minlength=8).reshape(2,2,2)
def estimate(ct):
 th,se=contrast(ct);out={'n':int(ct.sum()),'min_cell':int(ct.min()),'log_modulation':-th,'se_proxy':se,'ratio':math.exp(-th),'interval_proxy':[math.exp(-th-1.96*se),math.exp(-th+1.96*se)],'counts':ct.tolist(),'information_bits':information(ct)}
 states=[]
 for z in [0,1]:
  v=ct[:,:,z];n=int(v[1].sum());k=int(v[1,1]);baseline=float(v[:,1].sum()/max(1,v.sum()));freq=k/n if n else None
  states.append({'neutral':bool(z),'P15_or_first_state_n':n,'I39_or_second_state_k':k,'frequency':freq,'baseline_frequency':baseline,'lift':freq/baseline if baseline and freq is not None else None})
 out['conditional_proportions']=states;return out

def summarize(a,b,c,keys,keep=None,details=True):
 if keep is None:keep=np.ones(len(a),bool)
 a,b,c=a[keep],b[keep],c[keep];keys=np.asarray(keys)[keep];labels,inv=np.unique(keys,return_inverse=True);cts=np.bincount(inv*8+a.astype(int)*4+b.astype(int)*2+c.astype(int),minlength=len(labels)*8).reshape(-1,2,2,2);eligible=cts.min(axis=(1,2,3))>=10;cts=cts[eligible];labels=labels[eligible];out={'available_n':len(a),'covered_n':int(cts.sum()),'eligible_strata':len(cts),'total_strata':len(eligible)}
 if len(cts):
  vals=np.array([[-contrast(ct)[0],contrast(ct)[1]] for ct in cts]);w=1/vals[:,1]**2;mean=float(np.average(vals[:,0],weights=w));se=float(1/np.sqrt(w.sum()));q=float(np.sum(w*(vals[:,0]-mean)**2));out.update(log_modulation=mean,ratio=math.exp(mean),se_proxy=se,interval_proxy=[math.exp(mean-1.96*se),math.exp(mean+1.96*se)],positive_strata=int(np.sum(vals[:,0]>0)),heterogeneity_Q=q,heterogeneity_I2=max(0,(q-len(cts)+1)/q) if q else 0)
  if details:out['strata']=[{'context':str(k),**estimate(ct)} for k,ct in zip(labels,cts)]
 return out

def join_keys(*cols):
 out=np.asarray(cols[0]).astype(str)
 for col in cols[1:]:out=np.char.add(np.char.add(out,'|'),np.asarray(col).astype(str))
 return out

def cluster_representatives(cdr3,keys,hashes,one_edit=False):
 """Exact connected components using wildcard buckets, within supplied background.
 At most one substitution, equal length. Transitive chains can exceed this distance.
 """
 n=len(cdr3);parent=np.arange(n);sizes=np.ones(n,int)
 def find(i):
  while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
  return i
 def union(a,b):
  a,b=find(a),find(b)
  if a!=b:
   if sizes[a]<sizes[b]:a,b=b,a
   parent[b]=a;sizes[a]+=sizes[b]
 groups=collections.defaultdict(list)
 for i,k in enumerate(keys):groups[str(k)].append(i)
 for indices in groups.values():
  seen={}
  for i in indices:
   seq=bytes(cdr3[i]);patterns=[seq] if not one_edit else [seq[:j]+b'*'+seq[j+1:] for j in range(len(seq))]
   for p in patterns:
    if p in seen:union(i,seen[p])
    else:seen[p]=i
 roots=np.array([find(i) for i in range(n)]);order=np.argsort(hashes,kind='stable');_,first=np.unique(roots[order],return_index=True);selected=np.zeros(n,bool);selected[order[first]]=True
 return selected,{'input_n':n,'components':int(selected.sum()),'largest_component':int(np.bincount(roots).max()) if n else 0,'fraction_retained':float(selected.mean()) if n else 0}

def recovered_map():
 lookup={}
 for p in CACHE.glob('recovered_*.npz'):
  with np.load(p) as d:
   for h,c,r,s in zip(d['seq_hash'],d['cdr3'],d['run'],d['study']):
    key=(str(s),h.tobytes());value=(c,str(r))
    if key in lookup:assert lookup[key]==value
    lookup[key]=value
 return lookup

def main():
 lookup=recovered_map();output={'status':'Retrospective exploratory sensitivity. AA reference and CDR3 groups are proxies, not definitive germlines or clones. All intervals are conditional count-model intervals, not donor-level uncertainty.','studies':{},'related':{}};pairs=list(itertools.combinations([(12,'L'),(15,'P'),(39,'I'),(54,'A')],2));lit=[]
 for study in STUDIES:
  with np.load(CACHE/f'{study}.npz') as f:d={k:f[k] for k in f.files}
  x=d['X'];f=d['features'];valid=(f[:,FEATURES.index('cdr1_len')]>0)&np.all(x[:,[11,14,38,53]]>0,axis=1)
  d={k:v[valid] for k,v in d.items()};x=d['X'];f=d['features'];charge=f[:,FEATURES.index('cdr1_charge')];neutral=(charge>=-1)&(charge<=1);n=len(x)
  rec=[lookup.get((study,h.tobytes())) for h in d['seq_hash']];found=np.array([r is not None for r in rec]);cdr3=np.asarray([r[0] if r else b'' for r in rec],dtype='S80');run=np.asarray([r[1] if r else 'unrecovered' for r in rec]);known=found&(run!='ambiguous_or_missing')
  assert np.all(np.char.str_len(cdr3[found])==f[found,FEATURES.index('cdr3_len')])
  group=d['v_group'];length=f[:,FEATURES.index('cdr1_len')].astype(int);mutation=np.digitize(d['v_mismatch'],[3,6,10]);glen=join_keys(group,length);run_glen=join_keys(run,group,length);fullkey=join_keys(run,group,length,mutation)
  a=x[:,14]==ENC['P'];b=x[:,38]==ENC['I'];out={'n':n,'recovered_n':int(found.sum()),'run_known_n':int(known.sum()),'run_counts':dict(collections.Counter(run.tolist())),'unique_reference_fraction':float(d['v_unique'].mean()),'identity_median':float(np.median(d['v_identity'])),'reference_counts':dict(collections.Counter(group.tolist()).most_common(30)),'raw':estimate(table(a,b,neutral)),'controls':{}}
  background=np.array([row.tobytes().hex() for row in x[:,np.array(json.loads((HERE/'references/assignment_positions.json').read_text())['framework_only'])-1]])
  configs=[('exact masked framework + length',join_keys(background,length),None),('masked V reference',group,None),('V + CDR1 length',glen,None),('run',run,known),('run + V + CDR1 length',run_glen,known),('run + V + length + mismatch bin',fullkey,known),('V including CDR2 + length',join_keys(d['v_plus_cdr2'],length),None),('unique V identity >=90%',glen,d['v_unique']&(d['v_identity']>=.9)),('recovered raw',np.full(n,'all'),known)]
  for label,key,keep in configs:out['controls'][label]=summarize(a,b,neutral,key,keep)
  # Run blocks are not assumed independent donors. Keep J-proxy and nearest V set fixed.
  fr4=np.array([''.join(chr(64+int(v)) for v in row) for row in x[:,117:125]])
  clonekeys=join_keys(run[known],group[known],fr4[known],np.char.str_len(cdr3[known]));clone={}
  for mode in [False,True]:
   selected,stats=cluster_representatives(cdr3[known],clonekeys,d['seq_hash'][known],mode);mask=known.copy();mask[known]=selected;label='one-substitution CDR3 components' if mode else 'exact CDR3 groups';clone[label]={'clustering':stats,'raw':estimate(table(a[mask],b[mask],neutral[mask])),'adjusted':summarize(a,b,neutral,run_glen,mask),'strict_adjusted':summarize(a,b,neutral,fullkey,mask),'retained_by_cell':table(a[mask],b[mask],neutral[mask]).tolist()};np.save(CACHE/(study+'_'+('near' if mode else 'exact')+'_mask.npy'),mask)
  acrosskeys=join_keys(group[known],fr4[known],np.char.str_len(cdr3[known]));across,stats=cluster_representatives(cdr3[known],acrosskeys,d['seq_hash'][known],True);crossmask=known.copy();crossmask[known]=across
  clone['one-substitution across runs']={'clustering':stats,'raw':estimate(table(a[crossmask],b[crossmask],neutral[crossmask])),'adjusted':summarize(a,b,neutral,glen,crossmask),'strict_adjusted':summarize(a,b,neutral,join_keys(group,length,mutation),crossmask)}
  out['clone_sensitivity']=clone;output['studies'][study]=out
  for (p,aa),(q,bb) in pairs:
   name=f'{p}{aa} × {q}{bb} × CDR1 neutral';aa_mask=x[:,p-1]==ENC[aa];bb_mask=x[:,q-1]==ENC[bb];output['related'].setdefault(name,{})[study]={'raw':estimate(table(aa_mask,bb_mask,neutral)),'adjusted':summarize(aa_mask,bb_mask,neutral,run_glen,known,False),'clone_adjusted':summarize(aa_mask,bb_mask,neutral,run_glen,mask,False),'strict_adjusted':summarize(aa_mask,bb_mask,neutral,fullkey,known,False),'clone_strict_adjusted':summarize(aa_mask,bb_mask,neutral,fullkey,mask,False),'other_sites_adjusted':summarize(aa_mask,bb_mask,neutral,join_keys(run_glen,*[x[:,v-1] for v in [12,15,39,54] if v not in [p,q]]),known,False)}
  print(study,'recovery',round(found.mean(),4),'raw',round(out['raw']['ratio'],3),'V',out['controls']['masked V reference'].get('ratio'),'full',out['controls']['run + V + length + mismatch bin'].get('ratio'),'near',clone['one-substitution CDR3 components']['adjusted'].get('ratio'),flush=True)
  (HERE/'germline_results.json').write_text(json.dumps(output,indent=2,allow_nan=False))
 # Matched charge definition; all available final representatives, not just FERG.
 for study in STUDIES:
  with np.load(ROOT/'.cache/rule_regeneration/studies'/f'{study}.npz') as z:f=z['features'].astype(float);hall=z['hallmark']
  length=f[:,FEATURES.index('cdr3_len')];_,inv=np.unique(hall,return_inverse=True);sizes=np.bincount(inv);lm=np.bincount(inv,weights=length)/sizes;lr=length-lm[inv]
  for reg in ['fr1','cdr1','fr2','cdr2','fr3','cdr3','fr4']:
   le=f[:,FEATURES.index(reg+'_len')];q=f[:,FEATURES.index(reg+'_charge')]+.1*f[:,FEATURES.index(reg+'_his_frac')]*le;good=le>0;gn=np.bincount(inv[good],minlength=len(sizes));qm=np.bincount(inv[good],weights=q[good],minlength=len(sizes))/np.maximum(gn,1);lm_good=np.bincount(inv[good],weights=length[good],minlength=len(sizes))/np.maximum(gn,1);lr=length-lm_good[inv];qr=q-qm[inv];r=float(np.corrcoef(length[good],q[good])[0,1]);adjusted=float(np.corrcoef(lr[good],qr[good])[0,1]);lit.append({'study':study,'region':reg,'n':int(good.sum()),'raw_r':r,'within_hallmark_r':adjusted,'expected_sign':'negative except FR4 in alpaca/llama; FR1 exception in Bactrian','charge':'K+R-D-E+0.1H'})
 (HERE/'literature_checks.json').write_text(json.dumps({'source':'https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1647230/full','status':'Directional transfer checks on different populations. Repertoire overlap with the source paper is unresolved. Not independent replication or refutation; framework adjustment changes the estimand.','results':lit},indent=2,allow_nan=False))
if __name__=='__main__':main()
