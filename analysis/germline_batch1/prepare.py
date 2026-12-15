"""Build frozen cohorts, masked ancestry audit and provider-call summaries."""
import time
import numpy as np
import pandas as pd
from common import *
MERGE={'PRJNA1148326':'Wang_Zhang','PRJNA1291406':'Wang_Zhang','PRJNA638614':'Hanke','PRJNA814713':'Hanke'}
def log(s):print(time.strftime('%H:%M:%S'),s,flush=True)
def joined(s):return '|'.join(sorted(set(s.dropna().astype(str))-{''}))

def providers():
    out=D/'provider_calls.parquet'
    if out.exists():return pd.read_parquet(out)
    o=pd.read_parquet(D/'provider_observations.parquet')
    o=o[o.study_accession.map(lambda x:MERGE.get(x,x))==o.programme].copy()
    for col in ['v_call','j_call','species','v_call_species','j_call_species','subject_label','v_call_2','v_call_3']:
        o[col]=o[col].fillna('').astype(str)
    o['V_match']=o.v_call_species_matches_organism.astype(str).str.lower().eq('true')
    o['J_match']=o.j_call_species_matches_organism.astype(str).str.lower().eq('true')
    o['v_identity']=pd.to_numeric(o.v_identity,errors='coerce')
    o['alternate_present']=o.v_call_2.ne('')|o.v_call_3.ne('')
    s1=pd.to_numeric(o.v_support,errors='coerce');s2=pd.to_numeric(o.v_support_2,errors='coerce')
    # Treat provider support as E-values only for a descriptive equality flag,
    # not a calibrated posterior or a universal confidence threshold.
    o['alternate_equal_support']=(s1.notna()&s2.notna()&np.isclose(np.log10(s1.clip(lower=1e-300)),np.log10(s2.clip(lower=1e-300)),atol=.01,rtol=0))
    outcols={'V_call':('v_call',joined),'J_call':('j_call',joined),'species':('species',joined),'V_reference_species':('v_call_species',joined),'J_reference_species':('j_call_species',joined),'subjects':('subject_label',joined),'provider_observations':('id','size'),'V_species_match':('V_match','all'),'J_species_match':('J_match','all'),'v_identity_min':('v_identity','min'),'alternate_present':('alternate_present','any'),'alternate_equal_support':('alternate_equal_support','any')}
    log('Summarizing source calls and donor labels')
    p=o.groupby('id',sort=False).agg(**outcols).reset_index()
    p['consistent_VJ']=p.V_call.ne('')&p.J_call.ne('')&~p.V_call.str.contains(r'[,;|]')&~p.J_call.str.contains(r'[,;|]')
    p['strict_provider']=p.consistent_VJ&p.V_species_match&p.J_species_match&~p.species.str.contains('|',regex=False)
    p['donor_available']=~p.subjects.str.lower().isin(['','no','none','unknown','nan','na','n/a','not available'])&~p.subjects.str.contains('|',regex=False)
    p.to_parquet(out,index=False)
    dump(R/'provider_audit.json',{'matched_observations':len(o),'sequences_with_metadata':len(p),'consistent_primary_VJ':int(p.consistent_VJ.sum()),'strict_species_matching_VJ':int(p.strict_provider.sum()),'alternate_present':int(p.alternate_present.sum()),'alternate_equal_support':int(p.alternate_equal_support.sum()),'single_nonplaceholder_donor_label':int(p.donor_available.sum()),'species':p.species.value_counts().to_dict(),'no_true_clone_identifier':True})
    return p

def augment(df,raw,kind):
    log(f'Calculating masked and unmasked ancestry: {kind} {len(df):,}')
    u=ancestry(raw);m=ancestry(raw,SITES)
    for c in m:df[c]=m[c].to_numpy()
    for c in ['V','J','V_ties','V_mismatches']:df['unmasked_'+c]=u[c].to_numpy()
    df['mask_changed_tie_set']=df.V!=df.unmasked_V
    df['mask_sets_disjoint']=[not bool(set(a.split('|'))&set(b.split('|'))) for a,b in zip(df.V,df.unmasked_V)]
    for p in SITES:df[f'aa{p}']=np.array(['-']+list(AA))[raw[:,p-1]]
    audit={'n':len(df),'unique_V_unmasked':int((df.unmasked_V_ties==1).sum()),'unique_V_masked':int((df.V_ties==1).sum()),'tie_set_changed':int(df.mask_changed_tie_set.sum()),'disjoint_before_after':int(df.mask_sets_disjoint.sum()),'complete_masked_FW_coverage':int((df.V_coverage==1).sum()),'masked_mismatch_quantiles':df.V_mismatches.quantile([0,.25,.5,.75,.95,1]).to_dict(),'masked_tie_count_distribution':df.V_ties.value_counts().sort_index().to_dict()}
    if 'V_call' in df:
        known=df.consistent_VJ.fillna(False)
        df['provider_in_masked_set']=[v in set(a.split('|')) if isinstance(v,str) and v else False for v,a in zip(df.V_call,df.V)]
        audit['provider_primary_in_masked_tie_set']=int((known&df.provider_in_masked_set).sum());audit['provider_consistent_denominator']=int(known.sum())
    dump(R/f'{kind}_ancestry_audit.json',audit)
    return df

def structure_clusters(df):
    parent=np.arange(len(df))
    def root(i):
        while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
        return i
    seen={}
    for i,seq in enumerate(df.cdr3):
        for k in range(len(seq)):
            key=(len(seq),k,seq[:k]+seq[k+1:])
            if key in seen:
                a,b=root(i),root(seen[key]);parent[a]=b
            else:seen[key]=i
    return np.array([root(i) for i in range(len(df))])

if __name__=='__main__':
    p=providers()
    f=np.load(ROOT/'data_library/derived/cdr3-prediction-v1/features.npz');near=np.load(ROOT/'data_library/derived/cdr3-prediction-v1/near_representatives.npz')
    idx=np.flatnonzero(f['primary']);assert np.array_equal(idx,near['primary_row_index'])
    df=pd.read_parquet(ROOT/'data_library/derived/cdr3-prediction-v1/provenance.parquet').iloc[idx].copy().reset_index(drop=True)
    df=df.rename(columns={'sequence_id':'id','y':'cdr3_length'})
    df['sample_index']=idx;df['near_keep']=near['keep'][idx];df['near_component']=near['component']
    df=df.merge(p,on='id',how='left',validate='one_to_one')
    # No guessed species: preserve lack of source metadata explicitly.
    df['species']=df.species.fillna('unknown');df['cluster']=df.programme
    df=augment(df,f['raw_positions'][idx],'sequence')
    df.to_parquet(D/'sequences.parquet',index=False)
    sf=pd.read_parquet(ROOT/'data_library/derived/cdr3-support-v1/controlled/domains.parquet')
    sx=np.load(ROOT/'data_library/derived/cdr3-support-v1/controlled/positions.npz')
    assert np.array_equal(sf.instance.to_numpy(),sx['instance'])
    sf['cluster']=sf.citation;sf['near_component']=structure_clusters(sf)
    reps=sf.sort_values(['resolution','instance'],na_position='last').drop_duplicates('near_component').index
    sf['near_keep']=sf.index.isin(reps)
    sf=augment(sf,sx['raw'],'structure');sf.to_parquet(D/'structures.parquet',index=False)
    counts={'sequence_primary_exact_cdr3':len(df),'sequence_near_representatives':int(df.near_keep.sum()),'sequence_programmes':df.programme.nunique(),'structure_domains':len(sf),'structure_near_representatives':int(sf.near_keep.sum()),'structure_publication_or_pdb_groups':sf.citation.nunique(),'structure_known_publication_domains':int(sf.known_publication.sum())}
    dump(R/'cohort_audit.json',counts)
    df.groupby('programme').agg(n=('id','size'),near_representatives=('near_keep','sum'),metadata=('provider_observations','count'),strict_provider=('strict_provider','sum'),donor_available=('donor_available','sum')).to_csv(R/'sequence_study_audit.csv')
    log(counts)
