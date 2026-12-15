"""Which sites are invariant inside repeated exact-CDR3 background groups?"""
from common import *
p=pd.read_parquet(N/'domains.parquet');raw=np.load(N/'raw.npz')['raw'];p['component']=np.load(N/'panel_components_r1.npy')[p.node.to_numpy()];p=p[p.single_programme&p.cdr3_length.ge(8)]
cols=['node','study','V','J','species'];p['group']=codes(p,cols);sizes=p.groupby('group').size();p=p[p.group.map(sizes)>=3].copy();meta=p.groupby('group').agg(length=('cdr3_length','first'),programme=('programme','first'),component=('component','first'),domains=('node','size'));rows=[]
for pos in POS:
    t=p[['group']].copy();t['code']=raw[p.index,pos-1];g=t.groupby('group').code.agg(['min','max']);v=meta.join(g);v=v[v['max']>0];v['fixed']=100*((v['min']==v['max'])&(v['min']>0));v['gap_variable']=100*((v['min']==0)&(v['max']>0));v['site']=int(pos)
    block=v.groupby(['length','programme','component'])[['fixed','gap_variable']].mean();pg=block.groupby(['length','programme']).mean();n=block.groupby(['length','programme']).size();pg=pg[n>=20].reset_index()
    for L,g in pg.groupby('length'):
        test=programme_test(g.fixed);rows.append({'length':int(L),'position':int(pos),'exact_groups':int((v.length==L).sum()),'fixed_fraction_percent':g.fixed.mean(),'variable_gap_fraction_percent':g.gap_variable.mean(),'programmes':len(g),'low':test.get('low'),'high':test.get('high')})
pd.DataFrame(rows).to_csv(R/'within_exact_cdr3_fixed_sites.csv',index=False);log(f'{len(meta):,} exact CDR3×study×V/J×species groups with ≥3 distinct full domains; {len(p):,} domains; {len(rows)} site cells')
