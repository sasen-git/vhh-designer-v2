"""Paired attenuation and structural denominator audits after first fits."""
from common import *
q=pd.read_parquet(D/'framework_matched_pairs.parquet');q=q[q.fw_null>=0];results=[];pgrows=[]
for d,g in q.groupby('distance'):
    for loop in ['cdr1','cdr2']:
        a='null_'+loop+'_identity';b='fw_null_'+loop+'_identity';v=g[['anchor_programme','component',a,b]].copy();v['attenuation']=v[b]-v[a];z=v.groupby(['anchor_programme','component'])[[a,b,'attenuation']].mean();pg=z.groupby('anchor_programme').mean();n=z.groupby('anchor_programme').size();pg=pg[n>=20]
        results.append({'distance':int(d),'loop':loop,**programme_test(pg.attenuation)})
        for name,r in pg.iterrows():pgrows.append({'distance':int(d),'loop':loop,'programme':name,'old_control':r[a],'framework_control':r[b],'attenuation':r.attenuation})
for r,z in zip(results,bh([x['p']for x in results])):r['q_attenuation_6']=float(z)
pd.DataFrame(results).to_csv(R/'framework_attenuation_tests.csv',index=False);pd.DataFrame(pgrows).to_csv(R/'framework_attenuation_by_programme.csv',index=False)
d=pd.read_parquet(S/'domains.parquet');d=d[d.known_publication].set_index('instance');s=pd.read_parquet(S/'site_observations.parquet');s=s[s.instance.isin(d.index)&s.region.isin(['CDR1','CDR2'])].copy();s['publication']=s.instance.map(d.citation);rows=[]
for (L,pos),g in s.groupby(['length','position']):
    pg=g.groupby('publication').any_contact.mean();rows.append({'length':int(L),'position':pos,'structures':len(g),'publications':len(pg),'contact_probability':pg.mean()})
pd.DataFrame(rows).to_csv(R/'experimental_site_contacts_by_length.csv',index=False)
log(pd.DataFrame(results).to_string(index=False))
