"""Uncapped, exact-proxy-deduplicated study census; source archives untouched."""
import collections,json,pickle
import numpy as np
from regenerate import ROOT,HERE,Counts,FEATURES,family,truncation,corrected_complete
CACHE=ROOT/'.cache/rule_regeneration/studies'
FIELDS=['X','features','seq_hash','clone_hash','hallmark','cdr3_end']

def subset(d,m):return {k:v[m] for k,v in d.items()}
def main():
 CACHE.mkdir(parents=True,exist_ok=True);mf=json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text());reports=json.loads((ROOT/'.cache/pattern_mining/encoded/manifest.json').read_text());chunks=sorted(ROOT/x for r in reports for x in r['chunks']);studies=mf['known_studies'];meta={};clones=[];seqs=[]
 for study in studies:
  target=CACHE/(study+'_before_overlap.npz')
  if not target.exists():
   pieces={k:[] for k in FIELDS}
   for path in chunks:
    with np.load(path) as f:
     mask=(f['study']==study)&(f['identity']>=.8)
     if not mask.any():continue
     for k in FIELDS:pieces[k].append(f[k][mask])
   d={k:np.concatenate(v) for k,v in pieces.items()};del pieces
   good=corrected_complete(d['X'],d['features'][:,FEATURES.index('cdr3_len')]);d=subset(d,good);n=len(d['X']);order=np.argsort(d['seq_hash'],kind='stable');d=subset(d,order);_,unique=np.unique(d['clone_hash'],return_index=True);d=subset(d,unique);np.savez(target,**d)
   (CACHE/(study+'_raw_n.json')).write_text(json.dumps({'corrected_rows':n}));print('Deduplicated',study,n,'->',len(d['X']),flush=True)
  else:
   with np.load(target) as f:d={k:f[k] for k in FIELDS}
  clones.append(d['clone_hash']);seqs.append(np.unique(d['seq_hash']));meta[study]={'before_overlap':len(d['X']),**json.loads((CACHE/(study+'_raw_n.json')).read_text())}
 allclones=np.concatenate(clones);u,c=np.unique(allclones,return_counts=True);shared_clones=u[c>1];allseqs=np.concatenate(seqs);u,c=np.unique(allseqs,return_counts=True);shared_seqs=u[c>1];del allclones,allseqs,clones,seqs
 for study in studies:
  with np.load(CACHE/(study+'_before_overlap.npz')) as f:d={k:f[k] for k in FIELDS}
  mask=~(np.isin(d['clone_hash'],shared_clones)|np.isin(d['seq_hash'],shared_seqs));meta[study]['removed_shared_proxy_or_sequence']=int((~mask).sum());d=subset(d,mask);meta[study]['retained_groups']=len(d['X']);np.savez(CACHE/(study+'.npz'),**d)
  x=d['X'];f=d['features'];l=f[:,FEATURES.index('cdr3_len')].astype(int);q=np.rint(f[:,FEATURES.index('cdr3_charge')]+f[:,FEATURES.index('cdr3_his_frac')]*l).astype(int);cy=f[:,FEATURES.index('cdr3_cys')].astype(int);fam=family(x,f[:,[j for j,s in enumerate(FEATURES) if s.endswith('_cys')]].sum(1));hall=d['hallmark'].astype(str);end=d['cdr3_end'].astype(str);count=Counts()
  for start in range(0,len(x),50000):
   sl=slice(start,start+50000);count.add(x[sl],fam[sl],hall[sl],l[sl],q[sl],cy[sl],end[sl])
  with (CACHE/(study+'_counts.pkl')).open('wb') as f:pickle.dump(count,f,protocol=5)
  print('Counted',study,meta[study],flush=True)
 result={'studies':meta,'total_groups':sum(v['retained_groups'] for v in meta.values()),'shared_proxy_ids':len(shared_clones),'shared_representative_sequence_ids':len(shared_seqs),'sampling':'All primary-QC rows passing corrected completeness; one minimum-sequence-hash representative per exact CDR3/tetrad/CDR1-length/CDR2-length proxy per study. Remove every proxy or representative sequence observed in multiple studies, symmetrically. No study cap. Not biological clonotyping.','status':'Retrospective sensitivity analysis following capped-sample results; not new external validation.'}
 (HERE/'expanded_study_manifest.json').write_text(json.dumps(result,indent=2)+'\n');print('COMPLETE',result['total_groups'],flush=True)
if __name__=='__main__':main()
