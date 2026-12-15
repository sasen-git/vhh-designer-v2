"""Within exact framework + fixed-loop + study associations, both directions."""
from common import *
# Import the fixed-effect algebra under an explicit module name to avoid the
# two analysis directories' common modules shadowing each other.
import importlib.util
spec=importlib.util.spec_from_file_location('coupling_common',ROOT/'analysis/cdr3_coupling_drivers/common.py');cc=importlib.util.module_from_spec(spec);spec.loader.exec_module(cc)
p=pd.read_parquet(D/'panel.parquet');q=pd.read_parquet(D/'pairs.parquet');q=q[q.same_study&q.same_species&q.single_programme_pair].copy()
targets=['cdr3_difference','cdr3_length_difference','same_cdr3_length','cdr3_charge_density_difference','cdr3_cysteine_difference','cdr3_aromatic_density_difference','cdr3_proline_density_difference','cdr3_glycine_density_difference','cdr3_N3_difference','cdr3_C3_difference'];records=[];descriptive=[];support=[]
for fixed,other,distance in [('cdr2','cdr1','d2'),('cdr1','cdr2','d1')]:
    base=q[q[distance]==0].copy();base['shell']=base['d1'if other=='cdr1'else'd2'].clip(upper=4).astype(int)
    # These curves are descriptive; each cell balances frameworks then sources.
    bl=base.groupby(['programme','shell','framework_id'])[targets].mean();pg=bl.groupby(['programme','shell']).mean();count=bl.groupby(['programme','shell']).size();pg=pg[count>=10].reset_index()
    for shell,g in pg.groupby('shell'):
        for out in targets:
            st=programme_test(g[out]);descriptive.append({'fixed':fixed,'variable':other,'edit_shell':shell,'metric':out,**st})
    for variant,part in [('primary',base),('same_cdr3_length',base[base.same_cdr3_length]),('different_cdr3_component',base[base.different_component]),('without_cevica',base[base.programme!='PRJNA756264'])]:
        for programme,g in part.groupby('programme'):
            if len(g)<100 or g.framework_id.nunique()<20:continue
            names=[other+'_difference',other+'_length_difference'];X=g[names].to_numpy(float);X[:,0]/=10;Y=g[targets].to_numpy(float);st=pd.factorize(g['stratum_'+fixed])[0];w=1/g.groupby('framework_id').framework_id.transform('size').to_numpy();beta,xw=cc.fit(X,Y,st,w);G=xw.T@xw;projection=np.linalg.pinv(G)@G
            varying=g.loc[abs(cc.demean(X[:,0],st,w))>1e-9,'framework_id'].nunique();support.append({'fixed':fixed,'variant':variant,'programme':programme,'pairs':len(g),'frameworks':g.framework_id.nunique(),'informative_frameworks':varying})
            if varying<10:continue
            for j,predictor in enumerate(names):
                if abs(projection[j,j]-1)>1e-6:continue
                for k,out in enumerate(targets):
                    if out=='same_cdr3_length'and variant=='same_cdr3_length':continue
                    records.append({'fixed':fixed,'variable':other,'variant':variant,'programme':programme,'predictor':predictor,'metric':out,'effect':float(beta[j,k]),'pairs':len(g),'frameworks':g.framework_id.nunique(),'informative_frameworks':varying})
    log(f'Fitted {fixed} fixed: {len(base):,} matched pairs')
pg=pd.DataFrame(records);pg.to_csv(R/'associations_by_programme.csv',index=False);pd.DataFrame(support).to_csv(R/'inference_support.csv',index=False);res=[]
for key,g in pg.groupby(['fixed','variable','variant','predictor','metric']):res.append(dict(zip(['fixed','variable','variant','predictor','metric'],key))|programme_test(g.effect))
# Each variant has both hierarchies, two predictors, ten outcomes (40 tests).
for variant in sorted(set(r['variant']for r in res)):
    selected=[r for r in res if r['variant']==variant];adj=bh([r['p']for r in selected]+[1.]*(40-len(selected)))
    for r,v in zip(selected,adj):r['q_family_40']=float(v)
pd.DataFrame(res).to_csv(R/'controlled_associations.csv',index=False);pd.DataFrame(descriptive).to_csv(R/'cdr3_similarity_by_other_loop_shell.csv',index=False)
# Completely unchanged outside-CDR3 sequence: empirical, balanced variability.
rows=[]
for (fw,c1,c2,study,species),g in p[p.single_programme].groupby(['framework_id','cdr1','cdr2','study','species']):
    if len(g)<2:continue
    seq=g.cdr3.tolist();L=np.array([len(x)for x in seq]);cys=np.array([s.count('C')for s in seq]);ch=np.array([charge(s)for s in seq]);rows.append({'framework_id':fw,'cdr1':c1,'cdr2':c2,'study':study,'species':species,'programme':g.programme.iloc[0],'domains':len(g),'components':g.component.nunique(),'cdr3_lengths':len(set(L)),'length_range':int(L.max()-L.min()),'length_sd':float(L.std()),'charge_sd':float(ch.std()),'cysteine_states':len(set(cys))})
exact=pd.DataFrame(rows);exact.to_csv(R/'identical_outside_cdr3_groups.csv',index=False)
log(pd.DataFrame(res).query("variant=='primary'").sort_values('q_family_40').head(22).to_string(index=False))
