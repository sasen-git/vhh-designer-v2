"""Audit the non-monotonic zero-edit baseline and near-CDR3 dependence."""
from common import *
import importlib.util
spec=importlib.util.spec_from_file_location('coupling_common',ROOT/'analysis/cdr3_coupling_drivers/common.py');cc=importlib.util.module_from_spec(spec);spec.loader.exec_module(cc)
q=pd.read_parquet(D/'pairs.parquet');q=q[q.same_study&q.same_species&q.single_programme_pair];targets=['cdr3_difference','cdr3_length_difference','same_cdr3_length','cdr3_charge_density_difference','cdr3_cysteine_difference','cdr3_N3_difference','cdr3_C3_difference'];records=[];nullrows=[]
for fixed,other,distance in [('cdr2','cdr1','d2'),('cdr1','cdr2','d1')]:
    base=q[q[distance]==0].copy();edit='d1'if other=='cdr1'else'd2';base['shell']=base[edit].clip(upper=4);base['exact_cdr3']=base.cdr3_distance.eq(0).astype(float);base['same_cdr3_component']=(~base.different_component).astype(float)
    a=base.groupby(['programme','framework_id','shell'])[['exact_cdr3','same_cdr3_component']].mean().groupby(['programme','shell']).mean().reset_index()
    for shell,g in a.groupby('shell'):nullrows.append({'fixed':fixed,'shell':int(shell),'programmes':len(g),'exact_cdr3_fraction':g.exact_cdr3.mean(),'same_cdr3_component_fraction':g.same_cdr3_component.mean()})
    for variant,part in [('categorical_primary',base),('categorical_different_component',base[base.different_component]),('positive_edit_only',base[base[edit]>0]),('positive_edit_different_component',base[(base[edit]>0)&base.different_component])]:
        for pg,g in part.groupby('programme'):
            if len(g)<100:continue
            if variant.startswith('categorical'):
                names=['zero_vs_one','two_vs_one','three_vs_one','four_plus_vs_one',other+'_length_difference'];X=np.column_stack([g.shell.eq(k)for k in [0,2,3,4]]+[g[other+'_length_difference']]).astype(float)
            else:names=[other+'_difference',other+'_length_difference'];X=g[names].to_numpy(float);X[:,0]/=10
            st=pd.factorize(g['stratum_'+fixed])[0];w=1/g.groupby('framework_id').framework_id.transform('size').to_numpy();Y=g[targets].to_numpy(float);beta,xw=cc.fit(X,Y,st,w);G=xw.T@xw;proj=np.linalg.pinv(G)@G;xd=cc.demean(X,st,w)
            for j,predictor in enumerate(names):
                informative=g.loc[abs(xd[:,j])>1e-9,'framework_id'].nunique()
                if informative<10 or abs(proj[j,j]-1)>1e-6:continue
                for k,out in enumerate(targets):records.append({'fixed':fixed,'variant':variant,'programme':pg,'predictor':predictor,'metric':out,'effect':float(beta[j,k]),'frameworks':g.framework_id.nunique(),'informative_frameworks':informative})
    log('Categorical/positive-edit follow-up '+fixed)
pg=pd.DataFrame(records);pg.to_csv(R/'categorical_by_programme.csv',index=False);pd.DataFrame(nullrows).to_csv(R/'clone_overlap_by_shell.csv',index=False);res=[]
for key,g in pg.groupby(['fixed','variant','predictor','metric']):res.append(dict(zip(['fixed','variant','predictor','metric'],key))|programme_test(g.effect))
for variant in sorted(set(r['variant']for r in res)):
    rr=[r for r in res if r['variant']==variant];m=70 if variant.startswith('categorical')else 28;adj=bh([r['p']for r in rr]+[1.]*(m-len(rr)))
    for r,v in zip(rr,adj):r['q_family']=float(v);r['family_size']=m
pd.DataFrame(res).to_csv(R/'categorical_associations.csv',index=False);log(pd.DataFrame(res).query("metric=='cdr3_difference'").to_string(index=False))
