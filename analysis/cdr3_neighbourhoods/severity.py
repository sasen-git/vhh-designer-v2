"""Does a less conservative single substitution accompany greater context change?"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import numpy as np,pandas as pd
from pathlib import Path
from Bio import Align
from Bio.Align import substitution_matrices
from context_statistics import programme_test,bh
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
q=pd.read_parquet(D/'substitution_features.parquet');p=pd.read_parquet(D/'domains.parquet');raw=np.load(D/'raw.npz')['raw'];m=substitution_matrices.load('BLOSUM62')
q['severity']=[(m[a,a]+m[b,b])/2-m[a,b]for a,b in zip(q.from_aa,q.to_aa)];q['conservative']=[m[a,b]>=0 for a,b in zip(q.from_aa,q.to_aa)]
FW=np.array(list(range(1,27))+list(range(39,56))+list(range(66,105))+list(range(118,129)))-1
ar=raw[q.a.to_numpy()][:,FW];br=raw[q.b.to_numpy()][:,FW];known=(ar>0)&(br>0)
q['framework_difference']=100*np.sum((ar!=br)&known,axis=1)/np.maximum(1,known.sum(1))
align=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
targets=['framework_difference']
for loop in ['cdr1','cdr2']:
    a=p[loop].to_numpy()[q.a];b=p[loop].to_numpy()[q.b];name=loop+'_difference';q[name]=[0. if x==y else -100*align.score(x,y)/max(len(x),len(y))for x,y in zip(a,b)];targets.append(name)
    for prop in ['length','charge']:
        name=loop+'_'+prop+'_abs';q[name]=abs(q[loop+'_'+prop]);targets.append(name)
q['rest_changed']=100*(~q.rest_identical).astype(float);targets.append('rest_changed')
rows=[]
for variant,part in [('primary',q),('provider',q[q.strict_provider]),('without_cevica',q[q.programme!='PRJNA756264'])]:
    for programme,g in part.groupby('programme'):
        if len(g)<100:continue
        cols=['study','V','J','species','length']
        if variant=='provider':
            g=g.copy();g['PV']=p.V_call.to_numpy()[g.a];g['PJ']=p.J_call.to_numpy()[g.a];cols=['study','PV','PJ','species','length']
        si=pd.MultiIndex.from_frame(g[cols]).factorize()[0];w=1/g.groupby('component').component.transform('size').to_numpy();n=np.bincount(si,weights=w)
        def dm(x):
            if x.ndim==1:return x-np.bincount(si,weights=w*x)[si]/n[si]
            return np.column_stack([dm(x[:,k])for k in range(x.shape[1])])
        x=dm(g.severity.to_numpy(float));Y=dm(g[targets].to_numpy(float))
        # Adjust mutation region and large chemical classes without using outcomes.
        z=np.column_stack([pd.get_dummies(g.region,dtype=float).to_numpy(),abs(g[['c3_charge','c3_cysteine','c3_proline','c3_glycine']].to_numpy(float))]);z=dm(z)
        sw=np.sqrt(w);x=x*sw;Y=Y*sw[:,None];z=z*sw[:,None]
        u,s,_=np.linalg.svd(z,full_matrices=False);rank=int((s>max(z.shape)*np.finfo(float).eps*(s[0]if len(s)else 1)).sum());U=u[:,:rank];x-=U@(U.T@x);Y-=U@(U.T@Y)
        den=x@x
        if den<1e-5 or len(g)-len(n)-rank<20:continue
        beta=x@Y/den
        for name,value in zip(targets,beta):rows.append({'variant':variant,'programme':programme,'outcome':name,'coefficient':value,'pairs':len(g),'components':g.component.nunique()})
pd.DataFrame(rows).to_csv(R/'severity_by_programme.csv',index=False);res=[]
for key,g in pd.DataFrame(rows).groupby(['variant','outcome']):res.append({'variant':key[0],'outcome':key[1],**programme_test(g.coefficient)})
for variant in ['primary','provider','without_cevica']:
    rr=[r for r in res if r['variant']==variant]
    for r,z in zip(rr,bh([r['p']for r in rr])):r['q_severity_8']=float(z)
pd.DataFrame(res).to_csv(R/'severity_associations.csv',index=False)
q.groupby(['programme','conservative']).agg(pairs=('a','size'),backgrounds=('component','nunique'),unchanged_rest=('rest_identical','mean'),framework_difference=('framework_difference','mean'),cdr1_difference=('cdr1_difference','mean'),cdr2_difference=('cdr2_difference','mean')).to_csv(R/'conservative_vs_dissimilar_descriptive.csv')
print(pd.DataFrame(res).query("variant=='primary'")[['outcome','effect','low','high','programmes','q_severity_8']].to_string(index=False))
