"""Recover provider nucleotide-derived gene calls with full source provenance."""
import json
from pathlib import Path
import duckdb
import pandas as pd
import residue_switch_data as data
from common import ROOT,log
from prepare import programme

D=data.D;R=data.R
out=D/'provider_gene_observations.parquet'
if not out.exists():
    con=duckdb.connect();con.execute("SET memory_limit='3GB';SET threads=2")
    q=pd.read_parquet(D/'cohort.parquet',columns=['id','programme']);con.register('wanted',q)
    mapping=str(ROOT/'data_library/derived/crossdb-v1/input_domain_map.parquet')
    log('Linking canonical domains to original input hashes')
    con.execute('CREATE TEMP TABLE inputs AS SELECT m.input_id,w.id,w.programme FROM read_parquet(?) m JOIN wanted w ON m.sequence_id=from_hex(w.id) WHERE m.complete',[mapping])
    log(f'Linked {con.execute("SELECT count(*) FROM inputs").fetchone()[0]:,} input forms')
    source=str(ROOT/'data_library/derived/oas-core-v1/*.parquet')
    sql='''SELECT DISTINCT i.id,i.programme,o.study_accession,o.run_accession,o.subject_label,o.v_call,o.v_call_2,o.v_call_3,
       o.j_call,o.v_call_species,o.j_call_species,o.v_call_species_matches_organism,o.j_call_species_matches_organism,
       try_cast(o.v_identity AS DOUBLE) v_identity,try_cast(o.j_identity AS DOUBLE) j_identity,o.species,
       o.source_file_id,o.source_row
       FROM read_parquet(?,union_by_name=true) o JOIN inputs i ON o.aa_sha256=i.input_id'''
    # J-species match is absent in some releases; discover rather than invent it.
    schema=con.execute('DESCRIBE SELECT * FROM read_parquet(?,union_by_name=true)',[source]).df().column_name.tolist()
    if 'j_call_species_matches_organism'not in schema:sql=sql.replace('o.j_call_species_matches_organism','NULL::VARCHAR j_call_species_matches_organism')
    con.execute('COPY ('+sql.replace('?',"'"+source.replace("'","''")+"'")+") TO '"+str(out).replace("'","''")+"' (FORMAT PARQUET, COMPRESSION ZSTD)")
    con.close();log('Recovered source gene-call observations')
o=pd.read_parquet(out);o=o[o.study_accession.fillna('').map(programme)==o.programme].copy()
rows=[]
for sid,d in o.groupby('id'):
    good=d.v_call.notna()&d.j_call.notna()&d.v_call.ne('')&d.j_call.ne('')
    dd=d[good];v=sorted(set(dd.v_call));j=sorted(set(dd.j_call));species=sorted(set(dd.species.dropna()));match=dd.v_call_species_matches_organism.astype(str).str.lower().eq('true')
    rows.append(dict(id=sid,source_observations=len(d),calls_present=len(dd),V_call='|'.join(v),J_call='|'.join(j),
        species_call='|'.join(species),unique_V_call=len(v)==1,unique_J_call=len(j)==1,
        all_V_species_match=bool(len(dd)and match.all()),any_V_species_match=bool(match.any()),
        v_identity_min=dd.v_identity.min(),j_identity_min=dd.j_identity.min(),
        V_call_reference_species='|'.join(sorted(set(dd.v_call_species.dropna()))),
        J_call_reference_species='|'.join(sorted(set(dd.j_call_species.dropna()))),
        n_subject_labels=d.subject_label.nunique(),subject_labels='|'.join(sorted(set(d.subject_label.dropna().astype(str))))))
s=pd.DataFrame(rows)
s['consistent_primary_VJ']=s.unique_V_call&s.unique_J_call&~s.V_call.str.contains(r'[,;|]',regex=True)&~s.J_call.str.contains(r'[,;|]',regex=True)&~s.V_call_reference_species.str.contains('|',regex=False)&~s.J_call_reference_species.str.contains('|',regex=False)
s.to_parquet(D/'provider_gene_calls.parquet',index=False)
q=pd.read_parquet(D/'cohort.parquet');joined=q.merge(s,on='id',how='left');joined['strict_calls']=joined.unique_V_call.fillna(False)&joined.unique_J_call.fillna(False)&joined.all_V_species_match.fillna(False)
coverage=joined.groupby(['tetrad','programme']).agg(n=('id','size'),with_calls=('calls_present',lambda x:int((x>0).sum())),strict_calls=('strict_calls','sum'))
coverage.to_csv(R/'provider_gene_call_coverage.csv')
meta={'observations_after_matching_programme':len(o),'canonical_sequences_with_provider_metadata':len(s),
 'sequences_with_calls':int((s.calls_present>0).sum()),'consistent_primary_VJ':int(s.consistent_primary_VJ.sum()),
 'unique_VJ_and_matching_V_reference_species':int(joined.strict_calls.sum()),
 'limitations':['Provider calls are inferred, not experimentally verified germline genotypes.',
 'Many records use a reference species different from the source organism; those are separated in strict sensitivity.',
 'Calls were derived from nucleotide sequences that include the outcome position; compare with the target-masked ancestry analysis.']}
(R/'provider_gene_call_audit.json').write_text(json.dumps(meta,indent=2)+'\n');log(meta)
