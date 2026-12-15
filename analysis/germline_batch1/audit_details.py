"""Reference collisions, provider disagreement and exact model support tables."""
from common import *

seq=pd.read_parquet(D/'sequences.parquet');st=pd.read_parquet(D/'structures.parquet')
refs=json.load(open(ROOT/'analysis/association_atlas/references/translated.json'))['functional_references']
arr=np.load(ROOT/'data_library/derived/cdr3-prediction-v1/reference_arrays.npz')
names=[x['name'] for x in refs];byname={x['name']:x['aa'] for x in refs}
details=[];profiles=[]
for mode,positions in [('unmasked',arr['v_positions']),('masked',[p for p in arr['v_positions'] if p not in SITES])]:
    signatures={}
    for r in refs:
        sig=''.join(r['aa'][p-1] for p in positions);signatures.setdefault(sig,[]).append(r['name'])
    for sig,nn in signatures.items():profiles.append({'mode':mode,'signature':sig,'n_genes':len(nn),'genes':'|'.join(nn)})
pd.DataFrame(profiles).to_csv(R/'reference_profile_collisions.csv',index=False)
for species,g in seq.groupby('species'):
    details.append({'species':species,'n':len(g),'metadata_available':int(g.provider_observations.notna().sum()),'unique_unmasked':int(g.unmasked_V_ties.eq(1).sum()),'unique_masked':int(g.V_ties.eq(1).sum()),'disjoint_assignments':int(g.mask_sets_disjoint.sum()),'median_masked_mismatches':float(g.V_mismatches.median()),'strict_provider_calls':int(g.strict_provider.fillna(False).sum())})
pd.DataFrame(details).to_csv(R/'assignment_by_species.csv',index=False)
strict=seq[seq.near_keep & seq.strict_provider.fillna(False)].copy();rows=[]
for p in SITES:
    for (v,aa),g in strict.groupby(['V_call',f'aa{p}']):
        ref=byname[v][p-1] if v in byname and len(byname[v])>=p else '?'
        rows.append({'site':p,'V_call':v,'observed_aa':aa,'reference_aa':ref,'matches_reference':aa==ref,'n':len(g),'source_study_sets':g.study.nunique(),'programmes':g.programme.nunique(),'mean_cdr3_length':float(g.cdr3_length.mean()),'sd_cdr3_length':float(g.cdr3_length.std())})
pd.DataFrame(rows).to_csv(R/'gene_site_state_counts.csv',index=False)
# Structure identifiers for every exact-overlap cell, including sparse cells.
rows=[]
for p,a,b in CONTRASTS:
    d=st[st.near_keep & st[f'aa{p}'].isin([a,b])].copy()
    key=codes(d,['citation','V','J','species']);x=d[f'aa{p}'].eq(a).to_numpy();n=np.bincount(key);sa=np.bincount(key,weights=x);k=((sa>0)&(sa<n))[key]
    for _,r in d[k].iterrows():
        rows.append({'contrast':f'{a}{p} − {b}{p}','instance':r.instance,'pdb':r.pdb,'chain':r.chain,'species':r.species,'citation':r.citation,'known_publication':r.known_publication,'V_masked':r.V,'J_masked':r.J,'state':r[f'aa{p}'],'cdr3_length':r.cdr3_length,'midpoint_framework_contact_fraction':r.framework_mid_fraction,'reach_A':r.reach})
pd.DataFrame(rows).to_csv(R/'experimental_structure_overlap.csv',index=False)
dump(R/'reference_audit.json',{'available_functional_alpaca_V_references':len(refs),'framework_positions_before_mask':len(arr['v_positions']),'framework_positions_after_mask':len([p for p in arr['v_positions'] if p not in SITES]),'distinct_unmasked_reference_profiles':sum(x['mode']=='unmasked' for x in profiles),'distinct_masked_reference_profiles':sum(x['mode']=='masked' for x in profiles),'position_62_in_framework_proxy':bool(62 in arr['v_positions']),'near_representatives_with_species_matching_provider_calls':len(strict)})
print('Additional assignment and structure support tables written.')
