"""Experimental contacts and structure-informed position hypotheses."""
from common import *
import json,collections
from scipy.stats import spearmanr
d=pd.read_parquet(S/'domains.parquet');input_total=len(d);d=d[d.known_publication].reset_index(drop=True);e=pd.read_parquet(S/'partner_edges.parquet');sites=pd.read_parquet(S/'site_observations.parquet');e=e[e.instance.isin(d.instance)];sites=sites[sites.instance.isin(d.instance)];p=d.set_index('instance')
# Rebuild close-loop blocks independently in this small structure set.
parent=np.arange(len(d))
def root(i):
    while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
    return i
for L,g in d.groupby('cdr3_length'):
    ids=g.index.to_numpy();seq=g.cdr3.tolist()
    for i in range(len(g)):
        for j in range(i):
            if sum(a!=b for a,b in zip(seq[i],seq[j]))<=1:
                a,b=root(ids[i]),root(ids[j]);parent[max(a,b)]=min(a,b)
d['block']=[root(i)for i in range(len(d))];p=d.set_index('instance');e['publication']=e.instance.map(p.citation);sites['publication']=sites.instance.map(p.citation);sites['block']=sites.instance.map(p.block)
cd=e[e.other_region.isin(['CDR1','CDR2'])].copy();cd['cdr3_zone']=[zone(i,L)for i,L in zip(cd.cdr3_index,cd.length)]
contactrows=[];site_rows=[];maprows=[]
for pos,g in sites[sites.region.isin(['CDR1','CDR2'])].groupby('position'):
    v=g.groupby(['publication','block']).any_contact.mean();pg=v.groupby('publication').mean();r=programme_test(pg);site_rows.append({'position':pos,'region':g.region.iloc[0],'structures':len(g),'publications':len(pg),'contact_frequency':pg.mean(),'raw_contact_frequency':g.any_contact.mean(),'low':r.get('low'),'high':r.get('high')})
    for zz in ['N1','N2','N3','inner N','middle','inner C','C3','C2','C1']:
        observed=set(cd.loc[(cd.other_position==pos)&(cd.cdr3_zone==zz),'instance']);q=g[['instance','publication','block']].copy();q['contact']=q.instance.isin(observed).astype(float);v=q.groupby(['publication','block']).contact.mean().groupby('publication').mean();maprows.append({'position':pos,'region':g.region.iloc[0],'zone':zz,'contact_frequency':float(v.mean()),'publications':len(v)})
pd.DataFrame(site_rows).to_csv(R/'experimental_site_contacts.csv',index=False);pd.DataFrame(maprows).to_csv(R/'experimental_zone_site_contacts.csv',index=False)
# Exact CDR3 length and exact index maps. Denominator includes all complete
# loops at this length, including structures without a contact at that index.
for L,g in d.groupby('cdr3_length'):
    for index in range(L):
        for region in ['CDR1','CDR2']:
            has=set(cd.loc[(cd.length==L)&(cd.cdr3_index==index)&(cd.other_region==region),'instance']);q=g[['instance','citation','block']].copy();q['contact']=q.instance.isin(has).astype(float);v=q.groupby(['citation','block']).contact.mean().groupby('citation').mean();contactrows.append({'length':int(L),'position':index,'coordinate':index+1,'region':region,'contact_probability':v.mean(),'structures':len(g),'publications':len(v),'blocks':g.block.nunique()})
contact=pd.DataFrame(contactrows);contact.to_csv(R/'experimental_cdr3_contact_positions.csv',index=False)
zone_rows=[]
for zz in ['N1','N2','N3','inner N','middle','inner C','C3','C2','C1']:
    for region in ['CDR1','CDR2']:
        rr=[]
        for _,r in d.iterrows():
            ix=[i for i in range(r.cdr3_length)if zone(i,r.cdr3_length)==zz]
            if not ix:continue
            hit=set(cd.loc[(cd.instance==r.instance)&(cd.other_region==region),'cdr3_index']);rr.append({'citation':r.citation,'block':r.block,'fraction':len(set(ix)&hit)/len(ix)})
        v=pd.DataFrame(rr).groupby(['citation','block']).fraction.mean().groupby('citation').mean();st=programme_test(v);zone_rows.append({'zone':zz,'region':region,'fraction':v.mean(),'low':st.get('low'),'high':st.get('high'),'publications':len(v)})
pd.DataFrame(zone_rows).to_csv(R/'experimental_zone_contact_fractions.csv',index=False)
partners=cd.groupby(['other_position','other_aa','cdr3_aa','cdr3_zone']).agg(structures=('instance','nunique'),publications=('publication','nunique'),distance=('distance','mean'),disulfide=('disulfide','sum')).reset_index().sort_values(['publications','structures'],ascending=False);partners.to_csv(R/'experimental_partner_amino_acids.csv',index=False)
cd.groupby(['other_region','atom_contact_type']).agg(residue_pairs=('instance','size'),structures=('instance','nunique')).to_csv(R/'experimental_contact_types.csv')
cd.groupby(['other_position','atom_contact_type']).agg(residue_pairs=('instance','size'),structures=('instance','nunique'),publications=('publication','nunique')).to_csv(R/'experimental_site_atom_types.csv')
cd.groupby(['other_position','N_offset','C_offset','cdr3_aa','other_aa']).agg(structures=('instance','nunique'),publications=('publication','nunique')).reset_index().to_csv(R/'experimental_exact_partner_positions.csv',index=False)
bond=cd[cd.disulfide].groupby(['other_position','other_region','cdr3_zone']).agg(structures=('instance','nunique'),publications=('publication','nunique')).reset_index();bond.to_csv(R/'experimental_loop_disulfides.csv',index=False)
audit={'input_structures':input_total,'excluded_unresolved_publication':input_total-len(d),'unique_full_sequence_structures':len(d),'publications':d.citation.nunique(),'near_cdr3_blocks':d.block.nunique(),'cdr3_cdr1_residue_pairs':int((cd.other_region=='CDR1').sum()),'cdr3_cdr2_residue_pairs':int((cd.other_region=='CDR2').sum()),'structures_contacting_cdr1':cd.loc[cd.other_region=='CDR1','instance'].nunique(),'structures_contacting_cdr2':cd.loc[cd.other_region=='CDR2','instance'].nunique(),'contact_definition':'minimum nonhydrogen atom distance <=4.5 A; sequence separation >=4; complete loops; best-resolution representative per exact full sequence','note':'known-publication subset, publication and near-loop balanced; antigen binding and crystallographic sampling remain possible influences'}
(R/'structure_audit.json').write_text(json.dumps(audit,indent=2));log(audit)

# Map the independently measured positional contact propensity onto sequence
# changes; test whether it predicts dissimilarity beyond lineage and chemistry.
q=pd.read_parquet(D/'substitutions.parquet');pred=[]
for region in ['CDR1','CDR2']:
    v=contact[(contact.region==region)&(contact.publications>=5)&(contact.structures>=15)][['length','position','contact_probability']].rename(columns={'contact_probability':'contact_propensity'})
    qq=q.merge(v,on=['length','position'],how='inner',validate='many_to_one');qq['contact_propensity']*=10 # coefficient per 10 percentage points
    qq['contact_severity_interaction']=qq.contact_propensity*qq.severity
    for variant,part in [('primary',qq),('same_loop_lengths',qq[qq.same_loop_lengths])]:
        for pg,g in part.groupby('programme'):
            if len(g)<150 or g.component.nunique()<40:continue
            names=['contact_propensity','contact_severity_interaction','severity','framework_difference','framework_gaps','abs_charge','abs_cysteine','abs_proline','abs_glycine','abs_aromatic','abs_hydrophobic'];X=g[names].to_numpy(float);Y=g[[region.lower()+'_difference']].to_numpy();w=1/g.groupby('component').component.transform('size').to_numpy();st=codes(g,['study','species','V','J','length']);beta,xw=fit(X,Y,st,w);pr=np.linalg.pinv(xw.T@xw)@(xw.T@xw)
            for j,name in enumerate(names[:2]):
                if abs(pr[j,j]-1)>1e-6:continue
                pred.append({'variant':variant,'region':region,'programme':pg,'predictor':name,'effect':float(beta[j,0]),'pairs':len(g),'components':g.component.nunique()})
pg=pd.DataFrame(pred);pg.to_csv(R/'contact_predictor_by_programme.csv',index=False);rows=[]
for key,g in pg.groupby(['variant','region','predictor']):rows.append(dict(zip(['variant','region','predictor'],key))|programme_test(g.effect))
for r,z in zip(rows,bh([x['p']for x in rows])):r['q_contact_predictor_8']=float(z)
pd.DataFrame(rows).to_csv(R/'contact_predictor_tests.csv',index=False);log(pd.DataFrame(rows).to_string(index=False))
