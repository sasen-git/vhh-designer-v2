"""Full-catalogue chemical associations using exact within-stratum moments."""
from common import *
import duckdb
c=duckdb.connect();c.execute("SET memory_limit='6GB';SET threads=3;SET max_temp_directory_size='20GB'");c.execute(f"SET temp_directory='{D}/full_inference_spill'")
props=['charge','cysteine','proline','glycine','aromatic','hydrophobic']
def prop_sql(loop,prop):
    count=lambda letters:f"length(regexp_replace({loop}, '[^{letters}]', '', 'g'))"
    if prop=='charge':return f"({count('KR')}-{count('DE')})::DOUBLE/length({loop})"
    if prop=='cysteine':return f"contains({loop},'C')::INTEGER"
    chars={'proline':'P','glycine':'G','aromatic':'FYW','hydrophobic':'AVILM'}[prop];return f"{count(chars)}::DOUBLE/length({loop})"
columns=', '.join(f'{prop_sql(loop,prop)} {loop}_{prop}'for loop in ['cdr1','cdr2','cdr3']for prop in props)
mapping='CASE study '+' '.join("WHEN '"+a+"' THEN '"+b+"'"for a,b in MERGE.items())+' ELSE study END'
c.execute(f"CREATE TEMP TABLE full_data AS SELECT d.framework_id,d.cdr1,d.cdr2,d.cdr3,d.cdr3_length,s.study,{mapping} programme,{columns},length(cdr1)l1,length(cdr2)l2 FROM read_parquet('{D}/shared_domains.parquet')d JOIN read_parquet('{D}/full_study_links.parquet')s USING(sequence_id) WHERE NOT contains(s.study,'|')")
size=c.execute('SELECT count(*) FROM full_data').fetchone()[0];c.execute('CREATE TEMP TABLE fw_counts AS SELECT framework_id,programme,count(*)fw_n FROM full_data GROUP BY framework_id,programme');records=[];support=[]
for fixed,other,z in [('cdr2','cdr1','l1'),('cdr1','cdr2','l2')]:
    terms=[]
    for prop in props:
        x=other+'_'+prop;y='cdr3_'+prop;terms += [f'var_pop({x}) {prop}_xx',f'covar_pop({x},{z}) {prop}_xz',f'covar_pop({x},{y}) {prop}_xy',f'covar_pop({z},{y}) {prop}_zy']
    log('Full-catalogue fixed '+fixed+' chemical moments')
    c.execute(f"CREATE OR REPLACE TEMP TABLE moments AS SELECT framework_id,programme,study,{fixed},cdr3_length,count(*)n,var_pop({z})zz,{', '.join(terms)} FROM full_data GROUP BY framework_id,programme,study,{fixed},cdr3_length HAVING count(*)>=2")
    for prop in props:
        pg=c.execute(f"SELECT m.programme,count(DISTINCT m.framework_id)frameworks,count(DISTINCT m.framework_id)FILTER(WHERE {prop}_xx>1e-12)informative_frameworks,sum(n)domains_in_repeated_strata,sum(n::DOUBLE/fw_n*{prop}_xx)xx,sum(n::DOUBLE/fw_n*{prop}_xz)xz,sum(n::DOUBLE/fw_n*zz)zz,sum(n::DOUBLE/fw_n*{prop}_xy)xy,sum(n::DOUBLE/fw_n*{prop}_zy)zy FROM moments m JOIN fw_counts f USING(framework_id,programme) GROUP BY m.programme").df()
        for row in pg.itertuples():
            support.append({'fixed':fixed,'property':prop,**row._asdict()})
            if row.informative_frameworks<10:continue
            G=np.array([[row.xx,row.xz],[row.xz,row.zz]]);b=np.array([row.xy,row.zy]);proj=np.linalg.pinv(G)@G
            if abs(proj[0,0]-1)>1e-6:continue
            beta=np.linalg.pinv(G)@b;records.append({'fixed':fixed,'property':prop,'programme':row.programme,'effect':float(beta[0]),'frameworks':row.frameworks,'informative_frameworks':row.informative_frameworks,'domains':row.domains_in_repeated_strata})
    # A separate length question cannot hold CDR3 length fixed in its strata.
    pg=c.execute(f"WITH m AS(SELECT framework_id,programme,study,{fixed},count(*)n,var_pop({z})xx,covar_pop({z},cdr3_length)xy FROM full_data GROUP BY framework_id,programme,study,{fixed} HAVING count(*)>=2)SELECT m.programme,count(DISTINCT m.framework_id)frameworks,count(DISTINCT m.framework_id)FILTER(WHERE xx>1e-12)informative_frameworks,sum(n)domains,sum(n::DOUBLE/fw_n*xx)xx,sum(n::DOUBLE/fw_n*xy)xy FROM m JOIN fw_counts f USING(framework_id,programme)GROUP BY programme").df()
    for r in pg.itertuples():
        if r.informative_frameworks>=10 and r.xx>1e-12:records.append({'fixed':fixed,'property':'length','programme':r.programme,'effect':r.xy/r.xx,'frameworks':r.frameworks,'informative_frameworks':r.informative_frameworks,'domains':r.domains})
pd.DataFrame(records).to_csv(R/'full_biochemistry_by_programme.csv',index=False);pd.DataFrame(support).drop(columns=['Index'],errors='ignore').to_csv(R/'full_biochemistry_support.csv',index=False);res=[]
for fixed in ['cdr2','cdr1']:
    for prop in props+['length']:
        g=pd.DataFrame(records);g=g[(g.fixed==fixed)&(g.property==prop)];res.append({'fixed':fixed,'property':prop,**programme_test(g.effect)})
for r,v in zip(res,bh([r['p']for r in res])):r['q_full_14']=float(v)
pd.DataFrame(res).to_csv(R/'full_biochemical_associations.csv',index=False)
(R/'full_inference_audit.json').write_text(json.dumps({'domains':size,'study_link':'one original study per sequence required; known overlapping studies merged for programme-level inference','strata':'exact four-part framework + fixed other CDR + original study + exact CDR3 length for chemistry; variable CDR length as covariate','weights':'equal total weight per framework within programme','species':'full-catalogue analysis controls study, not independently recovered per-domain species; species-matched detailed-panel sensitivity reported separately','clones':'full-domain deduplicated, but no verified clonotype identities'},indent=2));log(pd.DataFrame(res).to_string(index=False))
