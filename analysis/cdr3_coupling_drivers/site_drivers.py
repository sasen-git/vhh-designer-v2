"""Which CDR1/2 sites differ in one-residue CDR3 neighbours?"""
from common import *
q=pd.read_parquet(D/'substitutions.parquet');raw=np.load(N/'raw.npz')['raw'];zones=['N1','N2','N3','inner N','inner C','C3','C2','C1'];chem=['severity','abs_charge','abs_cysteine','abs_proline','abs_glycine','abs_aromatic','abs_hydrophobic'];names=['zone_'+z for z in zones]+chem+['framework_difference','framework_gaps'];rows=[]
for pos in POS:
    a=raw[q.a.to_numpy(),pos-1];b=raw[q.b.to_numpy(),pos-1];good=(a>0)&(b>0);part=q.loc[good].copy();part['site_difference']=100*(a[good]!=b[good]).astype(float)
    for pg,g in part.groupby('programme'):
        if len(g)<150 or g.component.nunique()<40:continue
        w=1/g.groupby('component').component.transform('size').to_numpy();st=codes(g,['study','species','V','J','length']);X=np.column_stack([g.zone.eq(z).to_numpy()for z in zones]+[g[k].to_numpy()for k in chem+['framework_difference','framework_gaps']]).astype(float);beta,xw=fit(X,g.site_difference.to_numpy(),st,w);G=xw.T@xw;pr=np.linalg.pinv(G)@G
        for j,name in enumerate(names):
            if abs(pr[j,j]-1)>1e-6 or g.loc[abs(X[:,j])>1e-9,'component'].nunique()<20:continue
            rows.append({'position':int(pos),'programme':pg,'predictor':name,'effect':float(beta[j]),'pairs':len(g),'components':g.component.nunique()})
pg=pd.DataFrame(rows);pg.to_csv(R/'site_driver_by_programme.csv',index=False);out=[]
for key,g in pg.groupby(['position','predictor']):out.append(dict(zip(['position','predictor'],key))|programme_test(g.effect))
family=len(POS)*len(names);adj=bh([r['p']for r in out]+[1.]*(family-len(out)))
for r,v in zip(out,adj):r['q_site_driver_374']=float(v)
pd.DataFrame(out).to_csv(R/'site_driver_associations.csv',index=False)
log(pd.DataFrame(out).sort_values('q_site_driver_374').head(24).to_string(index=False))
