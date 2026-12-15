"""Descriptive pooled/conditional MI and prespecified CDR feature matrices."""
import collections,csv,json,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent
FW=[p for p in range(1,129) if p<=26 or 39<=p<=55 or 66<=p<=104 or p>=118]
HALL={42,49,50,52}

def mi(table):
 table=np.asarray(table,dtype=float);n=table.sum()
 if not n:return 0.
 nz=table>0;expected=table.sum(1)[:,None]*table.sum(0)[None,:]/n
 return float(np.sum(table[nz]/n*np.log2(table[nz]/expected[nz])))

def pair_table(x,y,nx=21,ny=21):
 valid=(x>0)&(y>0);return np.bincount(x[valid].astype(np.int32)*ny+y[valid],minlength=nx*ny).reshape(nx,ny)

def conditional_pair(X,y,groups,nx=21,ny=21):
 total=0.;valid=0
 for _,_,idx in groups:
  table=pair_table(X[idx],y[idx],nx,ny);n=table.sum();total+=n*mi(table);valid+=n
 return (total/valid if valid else 0.),int(valid)

def region(p):return 'FR1' if p<=26 else 'FR2' if p<=55 else 'FR3' if p<=104 else 'FR4'

def context_groups(data,mask,condition_hallmark=True):
 groups=[]
 for study in np.unique(data['study'][mask]):
  study_indices=np.flatnonzero(mask&(data['study']==study))
  if not condition_hallmark:
   indices=study_indices
   if len(indices)>=200:groups.append((str(study),'all',indices))
   continue
  names,inverse,counts=np.unique(data['hallmark'][study_indices],return_inverse=True,return_counts=True)
  for j in np.flatnonzero(counts>=200):
   indices=study_indices[inverse==j];groups.append((str(study),names[j].decode(),indices))
 return groups

def discretize(data,names):
 fs=data['features'];features={}
 for cdr in ['cdr1','cdr2','cdr3']:
  val=lambda key:fs[:,names.index(cdr+'_'+key)]
  cuts=[8,14] if cdr=='cdr3' else ([6,8] if cdr=='cdr1' else [7,9])
  for key,cut in [('len',cuts),('charge',[-2,1]),('cys',[0,1]),('aromatic_frac',[.1,.25]),('hydrophobic_frac',[.2,.4]),('gly_frac',[.05,.15]),('pro_frac',[0,.1])]:
   features[cdr+'_'+key]=np.digitize(val(key),cut,right=True)+1
 return features

def main():
 manifest=json.loads((HERE/'data_manifest.json').read_text());file=ROOT/'.cache/pattern_mining/study_sample.npz'
 with np.load(file) as f:data={k:f[k] for k in f.files}
 train=np.isin(data['study'],manifest['discovery_studies']);X=data['X'].astype(np.int16)
 groups=context_groups(data,train);n_total=sum(len(idx) for _,_,idx in groups)
 print('Discovery',train.sum(),'strata',len(groups),'conditional coverage',n_total,flush=True)
 pooled=np.zeros((len(FW),len(FW)));conditional=pooled.copy();rows=[]
 for ii,p in enumerate(FW):
  for jj in range(ii+1,len(FW)):
   q=FW[jj];pooled[ii,jj]=pooled[jj,ii]=mi(pair_table(X[train,p-1],X[train,q-1]))
   cmi,nvalid=conditional_pair(X[:,p-1],X[:,q-1],groups)
   conditional[ii,jj]=conditional[jj,ii]=cmi
   rows.append({'p':p,'q':q,'region_p':region(p),'region_q':region(q),'relation':'intra' if region(p)==region(q) else 'inter','pooled_mi_bits':pooled[ii,jj],'conditional_mi_bits':cmi,'valid_pair_records':nvalid,'hallmark_defining':p in HALL or q in HALL})
  if ii%10==0:print('Framework row',ii,flush=True)
 with (HERE/'framework_pair_mi.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 selected=sorted((r for r in rows if not r['hallmark_defining'] and r['valid_pair_records']>=.5*n_total),key=lambda r:r['conditional_mi_bits'],reverse=True)[:30]
 features=discretize(data,manifest['features']);feature_rows=[];cdmat=np.zeros((len(features),len(FW)));study_groups=context_groups(data,train,False)
 for fi,(name,y) in enumerate(features.items()):
  for pi,p in enumerate(FW):
   val,nvalid=conditional_pair(X[:,p-1],y,groups,21,4)
   cdmat[fi,pi]=val
   study_val,_=conditional_pair(X[:,p-1],y,study_groups,21,4)
   feature_rows.append({'feature':name,'position':p,'region':region(p),'conditional_mi_bits':val,'study_only_mi_bits':study_val,'valid_records':nvalid,'pooled_mi_bits':mi(pair_table(X[train,p-1],y[train],21,4)),'hallmark_defining':p in HALL})
 with (HERE/'cdr_framework_mi.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(feature_rows[0]));w.writeheader();w.writerows(feature_rows)
 selected_cdr=sorted((r for r in feature_rows if not r['hallmark_defining'] and r['valid_records']>=.5*n_total),key=lambda r:r['conditional_mi_bits'],reverse=True)[:30]
 hallmark_cdr=sorted((r for r in feature_rows if r['hallmark_defining']),key=lambda r:r['study_only_mi_bits'],reverse=True)[:10]
 (HERE/'discovery_shortlist.json').write_text(json.dumps({'pairs':selected,'cdr':selected_cdr,'hallmark_cdr':hallmark_cdr,'discovery_studies':manifest['discovery_studies'],'heldout_not_inspected':True,'conditional_strata_minimum':200,'conditional_rows':n_total,'minimum_valid_coverage':.5,'interpretation':'Descriptive MI; no null calibration or causal/functional interpretation. Rare states may inflate MI. Shortlist must be replicated independently.'},indent=2)+'\n')
 np.savez(HERE/'discovery_matrices.npz',positions=FW,pooled_mi=pooled,conditional_mi=conditional,cdr_features=list(features),cdr_conditional_mi=cdmat)
 from plot_matrices import main as plot_main
 plot_main()
 print('Matrices and discovery shortlist saved',flush=True)
if __name__=='__main__':main()
