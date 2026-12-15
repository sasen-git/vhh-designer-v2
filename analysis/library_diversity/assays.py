"""Retain measured endpoints without collapsing experiments or averaging values."""
import hashlib,json
import pyarrow as pa
import pyarrow.parquet as pq
import duckdb
from build import OUT,LIB,q,log
from curated import domains,choose,NAMES

def measurement_sequence(row,nb_records):
    seq=row['sequence_aa']
    if row['source']=='nbthermo_repository':
        native=nb_records.get(str(row['source_record_id']))
        if native is not None:seq=choose(row['source'],native,{'sequence_aa':seq})[0]
    return seq

def main():
    original=LIB/'derived/curated-v1/measured_assays.parquet'
    rows=pq.read_table(original).to_pylist();links=[]
    nb_records={}
    for r in pq.read_table(LIB/'derived/curated-v1/nbthermo_repository.parquet').to_pylist():
        native=json.loads(r['record_json']);nb_records[str(native['id'])]=native
    for i,r in enumerate(rows):
        seq=measurement_sequence(r,nb_records)
        candidates=domains(seq)
        linked=[]
        for d,fw,c3,ok,start,end,identity,warning in candidates:
            if ok:linked.append(hashlib.sha256(d.encode()).digest())
        r.update(assay_observation_id=hashlib.sha256((str(original)+':'+str(i)).encode()).hexdigest(),
            native_assay_row=i,source_name=NAMES.get(r['source'],r['source']),candidate_sequence_ids=linked,
            attribution='construct_context; not an independent per-domain assay' if len(linked)>1 else 'source_record_context')
        links.append(r)
    schema=pq.read_schema(original)
    schema=pa.schema(list(schema)+[pa.field('assay_observation_id',pa.string()),pa.field('native_assay_row',pa.int64()),
        pa.field('source_name',pa.string()),pa.field('candidate_sequence_ids',pa.list_(pa.binary(32))),pa.field('attribution',pa.string())])
    pq.write_table(pa.Table.from_pylist(links,schema=schema),OUT/'measured_assay_observations.parquet',compression='zstd')
    db=duckdb.connect();db.execute("set memory_limit='1GB';set threads=1")
    # Only domain IDs actually present in the strict complete inventory join.
    sql='SELECT DISTINCT a.assay_observation_id,s.sequence_id FROM read_parquet('+q(OUT/'measured_assay_observations.parquet')+') a,unnest(a.candidate_sequence_ids) k(id) JOIN read_parquet('+q(OUT/'sequences.parquet')+') s ON k.id=s.sequence_id'
    db.execute('COPY ('+sql+') TO '+q(OUT/'sequence_assays.parquet')+' (FORMAT PARQUET,COMPRESSION ZSTD)')
    n=db.execute('SELECT count(distinct assay_observation_id),count(distinct sequence_id) FROM read_parquet('+q(OUT/'sequence_assays.parquet')+')').fetchone()
    (OUT/'assays.json').write_text(json.dumps({'measured_observations_retained':len(rows),'linked_to_complete_inventory':n[0],
       'unique_sequences_with_these_measurements':n[1],'independent_experiments':None,
       'note':'All source-native assay fields remain in the original indexed records. This explicit endpoint table covers the thermal/yield/refolding subset. Repeated database records are not independent experiments; no values were averaged or imputed.'},indent=2))
    log('Measured assay observations',len(rows),'linked',n)

if __name__=='__main__':main()
