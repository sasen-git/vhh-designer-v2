"""Full-inventory background diversity and portable bounded bucket assignments."""
import json,time
from pathlib import Path
import duckdb,numpy as np,pandas as pd,pyarrow as pa,pyarrow.parquet as pq
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
c=duckdb.connect();c.execute("SET memory_limit='5GB';SET threads=3;SET max_temp_directory_size='24GB'");c.execute(f"SET temp_directory='{D}/context_spill'")
out=D/'exact_context_diversity.parquet'
if not out.exists():
    log('Counting exact CDR3 framework and CDR1/2 length variation across the full inventory')
    c.execute(f"COPY (SELECT a.cdr3,count(DISTINCT s.framework_id)::INTEGER n_frameworks,min(length(a.cdr1))::SMALLINT min_cdr1,max(length(a.cdr1))::SMALLINT max_cdr1,min(length(a.cdr2))::SMALLINT min_cdr2,max(length(a.cdr2))::SMALLINT max_cdr2,bit_or(s.source_mask) source_mask FROM read_parquet('{ROOT}/data_library/derived/hallmark-v1/annotations/*.parquet') a JOIN read_parquet('{ROOT}/data_library/derived/crossdb-v1/sequences.parquet') s USING(sequence_id) WHERE a.numbering_matches_inventory AND length(a.cdr1)>0 AND length(a.cdr2)>0 AND length(a.cdr3)>0 GROUP BY a.cdr3) TO '{out}' (FORMAT PARQUET,COMPRESSION ZSTD)")
summary=c.execute(f"SELECT count(*) groups,count(*)FILTER(WHERE n_frameworks>1) varying_frameworks,count(*)FILTER(WHERE min_cdr1!=max_cdr1) varying_cdr1_length,count(*)FILTER(WHERE min_cdr2!=max_cdr2) varying_cdr2_length FROM read_parquet('{out}')").df().iloc[0].to_dict()
(R/'full_context_summary.json').write_text(json.dumps({k:int(v)for k,v in summary.items()},indent=2));log(summary)
dtype=np.dtype([('centre','<u4'),('distance','u1'),('penalty2','<i2')]);m1=np.memmap(D/'full_buckets_r1.bin',dtype=dtype,mode='r');m2=np.memmap(D/'full_buckets_r2.bin',dtype=dtype,mode='r');assert len(m1)==len(m2)
out=D/'bucket_assignments.parquet'
if not out.exists():
    writer=None
    for start in range(0,len(m1),250000):
        end=min(len(m1),start+250000)
        t=pa.table({'node_id':np.arange(start,end,dtype=np.uint32),'centre_r1':np.array(m1['centre'][start:end]),'distance_r1':np.array(m1['distance'][start:end]),'penalty2_r1':np.array(m1['penalty2'][start:end]),'centre_r2':np.array(m2['centre'][start:end]),'distance_r2':np.array(m2['distance'][start:end]),'penalty2_r2':np.array(m2['penalty2'][start:end])})
        if writer is None:writer=pq.ParquetWriter(out,t.schema,compression='zstd')
        writer.write_table(t)
    writer.close()
c.execute(f"SELECT n.cdr3_length,count(*) nodes,sum(n.n_domains) domains,count(*)FILTER(WHERE b.distance_r1=0) radius1_buckets,count(*)FILTER(WHERE b.distance_r2=0) radius2_buckets FROM read_parquet('{D}/nodes.parquet') n JOIN read_parquet('{out}') b USING(node_id) GROUP BY n.cdr3_length ORDER BY 1").df().to_csv(R/'full_bucket_counts_by_length.csv',index=False)
summary['radius1_buckets']=int((m1['distance']==0).sum());summary['radius2_buckets']=int((m2['distance']==0).sum());summary['radius2_shells']={str(i):int((m2['distance']==i).sum())for i in range(3)}
(R/'full_context_summary.json').write_text(json.dumps({k:int(v)if isinstance(v,np.integer)else v for k,v in summary.items()},indent=2))
log('Full bounded bucket assignments exported')
