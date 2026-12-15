"""Structure-motivated cysteine architecture association, not mutation effects."""
from common import *
p=pd.read_parquet(N/'domains.parquet');raw=np.load(N/'raw.npz')['raw'];p['component']=np.load(N/'panel_components_r1.npy')[p.node.to_numpy()];p['c3_cys']=p.cdr3.str.count('C');p['c3_one_cys']=(p.c3_cys==1).astype(float);p['c3_multiple_cys']=(p.c3_cys>=2).astype(float);p['framework55_C']=(raw[:,54]==AA.index('C')+1).astype(float);p['cdr1_any_C']=p.cdr1_cys.gt(0).astype(float);p['cdr2_any_C']=p.cdr2_cys.gt(0).astype(float);p['cdr1_38_C']=(raw[:,37]==AA.index('C')+1).astype(float)
names=['c3_one_cys','c3_multiple_cys','framework55_C','V_mismatches'];targets=['cdr1_any_C','cdr2_any_C','cdr1_38_C'];p=p[p.single_programme&p.cdr3_length.ge(8)];rows=[]
for variant,part in [('primary',p),('provider',p[p.strict_provider]),('without_cevica',p[p.programme!='PRJNA756264'])]:
    for pg,g in part.groupby('programme'):
        if g.component.nunique()<40:continue
        cols=['study','species','V','J','cdr3_length','cdr1_length','cdr2_length']
        if variant=='provider':cols=['study','species','V_call','J_call','cdr3_length','cdr1_length','cdr2_length']
        st=codes(g,cols);w=1/g.groupby('component').component.transform('size').to_numpy();X=g[names].to_numpy(float);Y=100*g[targets].to_numpy(float);beta,xw=fit(X,Y,st,w);pr=np.linalg.pinv(xw.T@xw)@(xw.T@xw)
        for j,name in enumerate(names[:2]):
            if abs(pr[j,j]-1)>1e-6 or g.loc[g[name]!=0,'component'].nunique()<20:continue
            for k,target in enumerate(targets):rows.append({'variant':variant,'programme':pg,'predictor':name,'outcome':target,'effect':float(beta[j,k]),'domains':len(g)})
pg=pd.DataFrame(rows);pg.to_csv(R/'cysteine_states_by_programme.csv',index=False);results=[]
for key,g in pg.groupby(['variant','predictor','outcome']):results.append(dict(zip(['variant','predictor','outcome'],key))|programme_test(g.effect))
for variant in ['primary','provider','without_cevica']:
    rr=[x for x in results if x['variant']==variant]
    for r,z in zip(rr,bh([x['p']for x in rr])):r['q_cysteine_6']=float(z)
pd.DataFrame(results).to_csv(R/'cysteine_state_associations.csv',index=False);log(pd.DataFrame(results).query("variant=='primary'").to_string(index=False))
