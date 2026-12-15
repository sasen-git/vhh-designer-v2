"""Position, chemical and exact-exchange predictors of loop dissimilarity."""
from common import *
from scipy import stats
q=pd.read_parquet(D/'substitutions.parquet');zones=['N1','N2','N3','inner N','inner C','C3','C2','C1'];chem=['severity','abs_charge','abs_cysteine','abs_proline','abs_glycine','abs_aromatic','abs_hydrophobic'];targets=['cdr1_difference','cdr2_difference'];rows=[];exchange_rows=[]
for variant,part,fw in [('ancestry_only',q,False),('framework_adjusted',q,True),('same_loop_lengths',q[q.same_loop_lengths],True),('provider_labels',q[q.strict_provider],True),('without_cevica',q[q.programme!='PRJNA756264'],True)]:
    for pg,g in part.groupby('programme'):
        if len(g)<150 or g.component.nunique()<40:continue
        w=1/g.groupby('component').component.transform('size').to_numpy();st=codes(g,['study','species','V','J','length']);names=['zone_'+z for z in zones]+chem+(['framework_difference','framework_gaps']if fw else[])
        X=np.column_stack([[(v==z)for v in g.zone]for z in zones]+[g[k].to_numpy()for k in chem]+([g.framework_difference.to_numpy(),g.framework_gaps.to_numpy()]if fw else[])).astype(float);Y=g[targets].to_numpy(float)
        beta,xw=fit(X,Y,st,w);G=xw.T@xw;projection=np.linalg.pinv(G)@G
        for j,name in enumerate(names):
            # Report only individually identifiable columns, not arbitrary
            # coefficients of a rank-deficient fit.
            if abs(projection[j,j]-1)>1e-6:continue
            informative=g.loc[np.abs(X[:,j])>1e-9,'component'].nunique()
            if informative<20:continue
            for k,out in enumerate(targets):rows.append({'variant':variant,'programme':pg,'predictor':name,'outcome':out,'effect':float(beta[j,k]),'components':g.component.nunique(),'informative_components':informative,'pairs':len(g)})
        if variant not in ['framework_adjusted','same_loop_lengths']:continue
        # Exact AA-exchange contrasts, residualised on the above covariates.
        sw=np.sqrt(w);Yw=demean(Y,st,w)*sw[:,None];U,s,_=np.linalg.svd(xw,full_matrices=False);rank=int((s>max(xw.shape)*np.finfo(float).eps*(s[0]if len(s)else 1)).sum());U=U[:,:rank];Yr=Yw-U@(U.T@Yw)
        for exchange,h in g.groupby('exchange_id'):
            if h.component.nunique()<20:continue
            xx=demean((g.exchange_id==exchange).to_numpy(float),st,w)*sw;xx-=U@(U.T@xx);den=xx@xx
            if den<1 or np.sum(abs(xx)>1e-6)<30:continue
            effects=xx@Yr/den
            for k,out in enumerate(targets):exchange_rows.append({'variant':variant,'programme':pg,'exchange':exchange,'outcome':out,'effect':float(effects[k]),'informative_components':h.component.nunique(),'pairs':len(h)})
    log('Fitted '+variant)
pd.DataFrame(rows).to_csv(R/'driver_coefficients_by_programme.csv',index=False);pd.DataFrame(exchange_rows).to_csv(R/'exchange_coefficients_by_programme.csv',index=False)
res=[]
for key,g in pd.DataFrame(rows).groupby(['variant','predictor','outcome']):res.append(dict(zip(['variant','predictor','outcome'],key))|programme_test(g.effect))
for variant in sorted(set(r['variant']for r in res)):
    rr=[r for r in res if r['variant']==variant]
    for r,z in zip(rr,bh([r['p']for r in rr])):r['q_driver_family']=float(z)
pd.DataFrame(res).to_csv(R/'driver_associations.csv',index=False)
res=[]
for key,g in pd.DataFrame(exchange_rows).groupby(['variant','exchange','outcome']):res.append(dict(zip(['variant','exchange','outcome'],key))|programme_test(g.effect))
for variant in sorted(set(r['variant']for r in res)):
    rr=[r for r in res if r['variant']==variant]
    # All 190 possible unordered AA exchanges × 2 outcomes belong to the family.
    qq=bh([r['p']for r in rr]+[1.]*(380-len(rr)))
    for r,z in zip(rr,qq):r['q_exchange_380']=float(z)
pd.DataFrame(res).to_csv(R/'exact_exchange_associations.csv',index=False)
# Describe by exact CDR3 length and mutation coordinate, with no bin mixing.
g=q.copy();g['coordinate']=g.position+1;v=g.groupby(['programme','length','coordinate','component'])[targets+['framework_difference']].mean().reset_index();n=v.groupby(['programme','length','coordinate']).component.size();v=v.groupby(['programme','length','coordinate'])[targets+['framework_difference']].mean();v['components']=n;v=v[v.components>=5].reset_index();v.to_csv(R/'mutation_position_by_length_programme.csv',index=False)
z=v.groupby(['length','coordinate']).agg(cdr1_difference=('cdr1_difference','mean'),cdr2_difference=('cdr2_difference','mean'),framework_difference=('framework_difference','mean'),programmes=('programme','size'),components=('components','sum')).reset_index();z.to_csv(R/'mutation_position_by_length.csv',index=False)
log(pd.read_csv(R/'driver_associations.csv').query("variant=='framework_adjusted'").sort_values('q_driver_family').head(12).to_string(index=False))
