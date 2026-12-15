"""Direct chemical-state coupling under exact frameworks and the other CDR."""
from common import *
import importlib.util
spec=importlib.util.spec_from_file_location('coupling_common',ROOT/'analysis/cdr3_coupling_drivers/common.py');cc=importlib.util.module_from_spec(spec);spec.loader.exec_module(cc)
p=pd.read_parquet(D/'panel.parquet');p=p[p.single_programme].copy();raw=np.load(N/'raw.npz')['raw'];props={'charge':lambda s:charge(s)/len(s),'cysteine':lambda s:float('C'in s),'proline':lambda s:s.count('P')/len(s),'glycine':lambda s:s.count('G')/len(s),'aromatic':lambda s:sum(s.count(a)for a in'FYW')/len(s),'hydrophobic':lambda s:sum(s.count(a)for a in'AVILM')/len(s)}
for loop in ['cdr1','cdr2','cdr3']:
    for prop,fn in props.items():p[loop+'_'+prop]=p[loop].map(fn)
for pos in [36,37,38,57,64]:
    v=raw[p.panel_row.to_numpy(),pos-1];aa=np.array(['-']+list(AA))[v];p[f'p{pos}_cysteine']=(aa=='C').astype(float);p[f'p{pos}_charge']=np.array([1 if a in'KR'else-1 if a in'DE'else 0 for a in aa]);p[f'p{pos}_known']=v>0
p['cdr3_length']=p.cdr3.str.len();records=[];support=[]
tests=[]
for fixed,variable in [('cdr2','cdr1'),('cdr1','cdr2')]:
    for prop in props:tests.append((fixed,variable,variable+'_'+prop,'cdr3_'+prop))
    for pos in ([36,37,38]if variable=='cdr1'else[57,64]):
        for prop in ['cysteine','charge']:tests.append((fixed,variable,f'p{pos}_'+prop,'cdr3_'+prop))
for fixed,variable,pred,out in tests:
    for programme,g in p.groupby('programme'):
        if pred.startswith('p'):g=g[g[pred.split('_')[0]+'_known']]
        # Hold exact CDR3 length for chemical composition; variable CDR length
        # is an additional covariate, avoiding a trivial residue-count effect.
        st=pd.MultiIndex.from_frame(g[['framework_id',fixed,'study','species','cdr3_length']]).factorize()[0];w=1/g.groupby('framework_id').framework_id.transform('size').to_numpy();X=np.column_stack([g[pred],g[variable].str.len()]);y=g[out].to_numpy();xd=cc.demean(X,st,w);informative=g.loc[abs(xd[:,0])>1e-9,'framework_id'].nunique()
        support.append({'fixed':fixed,'predictor':pred,'outcome':out,'programme':programme,'informative_frameworks':informative,'domains':len(g)})
        if informative<10:continue
        beta,xw=cc.fit(X,y,st,w);G=xw.T@xw;proj=np.linalg.pinv(G)@G
        if abs(proj[0,0]-1)>1e-6:continue
        records.append({'fixed':fixed,'predictor':pred,'outcome':out,'programme':programme,'effect':float(beta[0]),'informative_frameworks':informative,'domains':len(g)})
pg=pd.DataFrame(records);pg.to_csv(R/'biochemistry_by_programme.csv',index=False);pd.DataFrame(support).to_csv(R/'biochemistry_support.csv',index=False);res=[]
for fixed,variable,pred,out in tests:
    g=pg[(pg.fixed==fixed)&(pg.predictor==pred)&(pg.outcome==out)];res.append({'fixed':fixed,'predictor':pred,'outcome':out,**programme_test(g.effect)})
for r,v in zip(res,bh([r['p']for r in res])):r['q_biochemistry_22']=float(v)
pd.DataFrame(res).to_csv(R/'biochemical_associations.csv',index=False);log(pd.DataFrame(res).sort_values('q_biochemistry_22').to_string(index=False))
