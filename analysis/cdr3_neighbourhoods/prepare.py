"""Preserve full-domain contexts and recover metadata for the study-balanced panel."""
import os,time,json,importlib.util
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
from pathlib import Path
import numpy as np,pandas as pd,duckdb
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent
D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=HERE/'results'
OLD=ROOT/'data_library/derived/cdr3-prediction-v1'
MERGE={'PRJNA1148326':'Wang_Zhang','PRJNA1291406':'Wang_Zhang','PRJNA638614':'Hanke','PRJNA814713':'Hanke'}
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
c=duckdb.connect();c.execute("SET memory_limit='5GB';SET threads=3;SET max_temp_directory_size='16GB'");c.execute(f"SET temp_directory='{D}/metadata_spill'")
p=pd.read_parquet(OLD/'provenance.parquet').rename(columns={'sequence_id':'id','y':'cdr3_length'});p['sample_index']=np.arange(len(p))
c.register('panel',p)
log('Checking panel rows against full verified annotations')
valid=c.execute(f"SELECT p.* FROM panel p JOIN read_parquet('{ROOT}/data_library/derived/hallmark-v1/annotations/*.parquet') a ON from_hex(p.id)=a.sequence_id WHERE a.numbering_matches_inventory AND p.cdr1=a.cdr1 AND p.cdr2=a.cdr2 AND p.cdr3=a.cdr3 AND length(a.cdr1)>0 AND length(a.cdr2)>0 AND length(a.cdr3)>0 ORDER BY p.sample_index").df()
raw=np.load(OLD/'features.npz')['raw_positions'];sample=pd.read_parquet(OLD/'sample.parquet',columns=['sequence_aa','framework_aa','source_mask'])
for col in sample:valid[col]=sample.iloc[valid.sample_index][col].to_numpy()
valid['programmes']=valid.study.map(lambda x:'|'.join(sorted(set(MERGE.get(v,v)for v in x.split('|')))))
valid['single_programme']=~valid.programmes.str.contains('|',regex=False)
valid['programme']=np.where(valid.single_programme,valid.programmes,'multiple')
meta=D/'panel_provider_observations.parquet'
if not meta.exists():
    c.register('wanted',valid[['id','study']])
    log('Recovering original metadata for every retained full-domain context')
    c.execute(f"CREATE TEMP TABLE inputs AS SELECT DISTINCT m.input_id,w.id,w.study FROM read_parquet('{ROOT}/data_library/derived/crossdb-v1/input_domain_map.parquet') m JOIN wanted w ON m.sequence_id=from_hex(w.id) WHERE m.complete")
    source=str(ROOT/'data_library/derived/oas-core-v1/*.parquet')
    c.execute(f"COPY (SELECT DISTINCT i.id,o.study_accession,o.run_accession,o.subject_label,o.v_call,o.j_call,o.species,o.v_call_species_matches_organism,o.j_call_species_matches_organism,o.source_file_id,o.source_row FROM read_parquet('{source}',union_by_name=true) o JOIN inputs i ON o.aa_sha256=i.input_id WHERE list_contains(string_split(i.study,'|'),o.study_accession)) TO '{meta}' (FORMAT PARQUET,COMPRESSION ZSTD)")
q=c.execute(f"""SELECT id,string_agg(DISTINCT v_call,'|' ORDER BY v_call) V_call,string_agg(DISTINCT j_call,'|' ORDER BY j_call) J_call,
 string_agg(DISTINCT species,'|' ORDER BY species) species,string_agg(DISTINCT subject_label,'|' ORDER BY subject_label) donor,
 bool_and(lower(cast(v_call_species_matches_organism AS VARCHAR))='true') V_match,
 bool_and(lower(cast(j_call_species_matches_organism AS VARCHAR))='true') J_match,count(*) provider_observations
 FROM read_parquet('{meta}') GROUP BY id""").df()
q['strict_provider']=q.V_match.eq(True)&q.J_match.eq(True)&q.V_call.fillna('').ne('')&q.J_call.fillna('').ne('')&~q.V_call.fillna('').str.contains(r'[,;|]')&~q.J_call.fillna('').str.contains(r'[,;|]')&~q.species.fillna('').str.contains('|',regex=False)
q['donor_available']=q.donor.fillna('').ne('')&~q.donor.fillna('').str.lower().isin(['no','none','unknown','nan','na','n/a'])&~q.donor.fillna('').str.contains('|',regex=False)
valid=valid.merge(q,on='id',how='left',validate='one_to_one').sort_values('sample_index').reset_index(drop=True)
valid['species']=valid.species.fillna('unknown');valid['strict_provider']=valid.strict_provider.eq(True);valid['donor_available']=valid.donor_available.eq(True)
log('Assigning tied protein ancestry proxies, excluding all CDR3 positions')
spec=importlib.util.spec_from_file_location('batch1common',ROOT/'analysis/germline_batch1/common.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
ancestry=m.ancestry(raw[valid.sample_index.to_numpy()])
for col in ancestry:valid[col]=ancestry[col].to_numpy()
valid['tetrad']=[''.join('-' if v==0 else m.AA[v-1]for v in row[[41,48,49,51]])for row in raw[valid.sample_index.to_numpy()]]
for loop in ['cdr1','cdr2']:
    valid[loop+'_length']=valid[loop].str.len()
    valid[loop+'_charge']=valid[loop].map(lambda s:s.count('K')+s.count('R')-s.count('D')-s.count('E'))
    valid[loop+'_cys']=valid[loop].str.count('C')
nodes=valid.groupby('cdr3').size().rename('panel_domains').reset_index();nodes['cdr3_length']=nodes.cdr3.str.len();nodes=nodes.sort_values(['cdr3_length','cdr3']).reset_index(drop=True);nodes['node']=np.arange(len(nodes),dtype=np.uint32)
valid=valid.merge(nodes[['cdr3','node']],on='cdr3',how='left',validate='many_to_one').sort_values('sample_index').reset_index(drop=True)
valid['row']=np.arange(len(valid),dtype=np.uint32)
valid.to_parquet(D/'domains.parquet',index=False,compression='zstd');np.savez_compressed(D/'raw.npz',raw=raw[valid.sample_index.to_numpy()],ids=np.asarray(valid.id.to_numpy(),dtype="U64"))
nodes.to_parquet(D/'panel_nodes.parquet',index=False);nodes[['node','cdr3']].to_csv(D/'panel_nodes.tsv',sep='\t',header=False,index=False)
audit={'sample_original_domains':len(p),'verified_domains':len(valid),'excluded_annotation_or_empty_loops':len(p)-len(valid),'distinct_cdr3':len(nodes),'single_programme_domains':int(valid.single_programme.sum()),'programme_count':valid.loc[valid.single_programme,'programme'].nunique(),'metadata_domains':int(valid.provider_observations.notna().sum()),'species_matching_provider_calls':int(valid.strict_provider.sum()),'domains_in_repeated_cdr3_groups':int(valid.cdr3.duplicated(keep=False).sum()),'length_min':int(valid.cdr3_length.min()),'length_max':int(valid.cdr3_length.max())}
(R/'panel_audit.json').write_text(json.dumps(audit,indent=2));log(audit)
