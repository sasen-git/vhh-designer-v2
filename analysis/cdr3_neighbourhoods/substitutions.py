"""Single-CDR3 substitutions with matched loop background, study and V/J proxy."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import json,time
from pathlib import Path
import numpy as np,pandas as pd,duckdb
from context_statistics import programme_test,bh
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
AA='ACDEFGHIKLMNPQRSTVWY';FW=np.array(list(range(1,27))+list(range(39,56))+list(range(66,105))+list(range(118,129)))-1
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
p=pd.read_parquet(D/'domains.parquet');raw=np.load(D/'raw.npz')['raw'];nodes=pd.read_parquet(D/'panel_nodes.parquet')
out=D/'single_substitution_pairs.parquet'
if not out.exists():
    edges=np.memmap(D/'panel_edges_r4.bin',dtype=[('a','<u4'),('b','<u4'),('d','u1'),('p','<i2')],mode='r');one=pd.DataFrame(edges[edges['d']==1][['a','b']]).rename(columns={'a':'node_a','b':'node_b'})
    one=one[nodes.cdr3_length.to_numpy()[one.node_a]>=8]
    reps=pd.read_parquet(D/'context_representative_rows.parquet');contexts=p.iloc[reps.row.to_numpy()].copy()
    c=duckdb.connect();c.execute("SET memory_limit='4GB';SET threads=3");c.register('edges',one);c.register('contexts',contexts)
    log('Enumerating matched single-substitution background pairs')
    q=c.execute('''SELECT e.node_a,e.node_b,a.programme,a.study,a.V,a.J,a.species,
      arg_min(struct_pack(a:=a.row,b:=b.row),a.id||b.id) pair
      FROM edges e JOIN contexts a ON a.node=e.node_a JOIN contexts b ON b.node=e.node_b
      AND a.programme=b.programme AND a.study=b.study AND a.V=b.V AND a.J=b.J AND a.species=b.species
      GROUP BY e.node_a,e.node_b,a.programme,a.study,a.V,a.J,a.species''').df()
    q['a']=[v['a']for v in q['pair']];q['b']=[v['b']for v in q['pair']];q=q.drop(columns='pair')
    q.to_parquet(out,index=False)
else:q=pd.read_parquet(out)
a=q.a.to_numpy();b=q.b.to_numpy();s=p.cdr3.to_numpy()[a];t=p.cdr3.to_numpy()[b]
position=[];left=[];right=[];regions=[]
for x,y in zip(s,t):
    changed=[k for k,(c,d)in enumerate(zip(x,y))if c!=d];assert len(x)==len(y)and len(changed)==1
    k=changed[0];position.append(k);left.append(x[k]);right.append(y[k]);regions.append(f'N{k+1}'if k<3 else f'C{len(x)-k}'if k>=len(x)-3 else'middle')
q['length']=np.array([len(v)for v in s]);q['position']=position;q['from_aa']=left;q['to_aa']=right;q['region']=regions;q['exchange']=[x+'→'+y for x,y in zip(left,right)];q['event']=q.region+': '+q.exchange
q['component']=np.load(D/'panel_components_r1.npy')[q.node_a.to_numpy()]
q['strict_provider']=p.strict_provider.to_numpy()[a]&p.strict_provider.to_numpy()[b]&(p.V_call.to_numpy()[a]==p.V_call.to_numpy()[b])&(p.J_call.to_numpy()[a]==p.J_call.to_numpy()[b])
q['same_donor']=p.donor_available.to_numpy()[a]&p.donor_available.to_numpy()[b]&(p.donor.to_numpy()[a]==p.donor.to_numpy()[b])
q['rest_identical']=(p.framework_aa.to_numpy()[a]==p.framework_aa.to_numpy()[b])&(p.cdr1.to_numpy()[a]==p.cdr1.to_numpy()[b])&(p.cdr2.to_numpy()[a]==p.cdr2.to_numpy()[b])
targets=[]
for loop in ['cdr1','cdr2']:
    for prop in ['length','charge','cys']:
        name=loop+'_'+prop;targets.append(name);q[name]=p[name].to_numpy()[b]-p[name].to_numpy()[a]
props={'charge':{a:(a in'KR')-(a in'DE')for a in AA},'cysteine':{a:int(a=='C')for a in AA},'proline':{a:int(a=='P')for a in AA},'glycine':{a:int(a=='G')for a in AA},'aromatic':{a:int(a in'FWY')for a in AA},'hydrophobic':{a:int(a in'AVILMFWY')for a in AA}}
for prop,values in props.items():q['c3_'+prop]=[values[y]-values[x]for x,y in zip(left,right)]
for prop in ['charge','cysteine']:
    lookup=np.array([0]+[props[prop][v]for v in AA]);name='framework_'+prop;targets.append(name);q[name]=lookup[raw[b][:,FW]].sum(1)-lookup[raw[a][:,FW]].sum(1)
q.to_parquet(D/'substitution_features.parquet',index=False)
audit={'matched_pairs':len(q),'unique_cdr3_pairs':len(q[['node_a','node_b']].drop_duplicates()),'programmes':q.programme.nunique(),'near_components':q.component.nunique(),'with_unchanged_framework_and_cdr1_cdr2':int(q.rest_identical.sum()),'species_matching_same_provider_VJ':int(q.strict_provider.sum()),'same_nonplaceholder_donor':int(q.same_donor.sum()),'event_classes':q.event.nunique()}
(R/'substitution_audit.json').write_text(json.dumps(audit,indent=2));log(audit)
# Common biochemical substitution properties fitted together. No intercept:
# reversing both sides reverses X and y and must not change the coefficient.
predictors=['c3_'+v for v in props];slopes=[]
for variant,part in [('primary',q),('provider',q[q.strict_provider]),('same_donor',q[q.strict_provider&q.same_donor]),('without_cevica',q[q.programme!='PRJNA756264'])]:
    for pg,g in part.groupby('programme'):
        if len(g)<100 or g.component.nunique()<30:continue
        counts=g.groupby('component').component.transform('size').to_numpy();w=1/counts;X=g[predictors].to_numpy(float);Y=g[targets].to_numpy(float);sw=np.sqrt(w);xw=X*sw[:,None]
        if np.linalg.matrix_rank(xw)<len(predictors):continue
        beta=np.linalg.lstsq(xw,Y*sw[:,None],rcond=None)[0]
        for j,pred in enumerate(predictors):
            informative=g.loc[g[pred].ne(0),'component'].nunique()
            if informative<20:continue
            for k,target in enumerate(targets):slopes.append({'variant':variant,'programme':pg,'predictor':pred,'outcome':target,'coefficient':float(beta[j,k]),'informative_components':informative,'pairs':len(g)})
pd.DataFrame(slopes).to_csv(R/'substitution_slopes_by_programme.csv',index=False);results=[]
for key,g in pd.DataFrame(slopes).groupby(['variant','predictor','outcome']):results.append(dict(zip(['variant','predictor','outcome'],key))|programme_test(g.coefficient))
for variant in sorted(set(r['variant']for r in results)):
    rr=[r for r in results if r['variant']==variant]
    # Missing/non-estimable prespecified outcomes remain p=1 in the 48-test family.
    ps=[r['p']for r in rr]+[1.]*(48-len(rr));qq=bh(ps)
    for r,z in zip(rr,qq):r['q_property_48']=float(z)
pd.DataFrame(results).to_csv(R/'substitution_property_associations.csv',index=False)
# Specific AA exchange + stem/middle class, repeated in independent backgrounds.
event_results=[];event_pg=[]
for variant,part in [('primary',q),('provider',q[q.strict_provider])]:
    block=part.groupby(['event','programme','component'])[targets].mean().reset_index()
    for event,g in block.groupby('event'):
        support=g.groupby('programme').size();good=support[support>=3].index
        if len(g)<25 or len(good)<5:continue
        pg=g[g.programme.isin(good)].groupby('programme')[targets].mean()
        for target in targets:
            rr={'variant':variant,'event':event,'outcome':target,'backgrounds':len(g),**programme_test(pg[target])};event_results.append(rr)
            for name,value in pg[target].items():event_pg.append({'variant':variant,'event':event,'outcome':target,'programme':name,'effect':value})
for variant in ['primary','provider']:
    rr=[r for r in event_results if r['variant']==variant]
    for r,z in zip(rr,bh([r['p']for r in rr])):r['q_event_family']=float(z)
pd.DataFrame(event_results).to_csv(R/'specific_exchange_associations.csv',index=False);pd.DataFrame(event_pg).to_csv(R/'specific_exchange_by_programme.csv',index=False)
q.groupby(['event','programme']).agg(pairs=('a','size'),backgrounds=('component','nunique'),unchanged_rest=('rest_identical','sum'),strict_provider=('strict_provider','sum')).to_csv(R/'exchange_support.csv')
log(f'Substitution property models: {len(results)} results; specific exchange tests: {len(event_results)}')
