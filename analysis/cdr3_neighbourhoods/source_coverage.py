"""Original-study coverage of exact CDR3 groups across the full catalogue."""
import json,time
from pathlib import Path
import duckdb
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
c=duckdb.connect();c.execute("SET memory_limit='5GB';SET threads=3;SET max_temp_directory_size='24GB'");c.execute(f"SET temp_directory='{D}/source_spill'")
out=D/'cdr3_study_coverage.parquet'
if not out.exists():
    programme="CASE s.study WHEN 'PRJNA1148326' THEN 'Wang_Zhang' WHEN 'PRJNA1291406' THEN 'Wang_Zhang' WHEN 'PRJNA638614' THEN 'Hanke' WHEN 'PRJNA814713' THEN 'Hanke' ELSE s.study END"
    print('Counting original studies and merged programmes for all exact CDR3s',flush=True)
    c.execute(f"COPY (SELECT a.cdr3,count(DISTINCT s.study)::SMALLINT studies,count(DISTINCT {programme})::SMALLINT programmes FROM read_parquet('{ROOT}/data_library/derived/hallmark-v1/annotations/*.parquet') a JOIN read_parquet('{ROOT}/data_library/derived/crossdb-v1/sequence_studies.parquet') s USING(sequence_id) WHERE a.numbering_matches_inventory AND length(a.cdr1)>0 AND length(a.cdr2)>0 AND length(a.cdr3)>0 GROUP BY a.cdr3) TO '{out}' (FORMAT PARQUET,COMPRESSION ZSTD)")
rows=[]
for lower in [1,8,12,16]:
    r=c.execute(f"SELECT count(*) cdr3_groups,sum(n.n_domains) domains,count(*) FILTER(WHERE n.n_domains>1) repeated_cdr3_groups,count(*)FILTER(WHERE x.n_frameworks>1) multiple_frameworks,count(*)FILTER(WHERE n.n_cdr1>1) multiple_cdr1,count(*)FILTER(WHERE n.n_cdr2>1) multiple_cdr2,count(*)FILTER(WHERE n.n_tetrads>1) multiple_tetrads,count(*)FILTER(WHERE x.min_cdr1!=x.max_cdr1) multiple_cdr1_lengths,count(*)FILTER(WHERE x.min_cdr2!=x.max_cdr2) multiple_cdr2_lengths,count(*)FILTER(WHERE s.programmes>1) multiple_programmes,max(s.programmes) max_programmes FROM read_parquet('{D}/nodes.parquet') n JOIN read_parquet('{D}/exact_context_diversity.parquet') x USING(cdr3) LEFT JOIN read_parquet('{out}') s USING(cdr3) WHERE n.cdr3_length>={lower}").df().iloc[0].to_dict();r={k:int(v)for k,v in r.items()};r['minimum_length']=lower;rows.append(r)
(R/'full_context_by_length_cut.json').write_text(json.dumps(rows,indent=2))
c.execute(f"SELECT n.cdr3_length,count(*) groups,count(*)FILTER(WHERE s.programmes>1) multi_programme_groups,max(s.programmes) max_programmes FROM read_parquet('{D}/nodes.parquet') n LEFT JOIN read_parquet('{out}') s USING(cdr3) GROUP BY n.cdr3_length ORDER BY 1").df().to_csv(R/'full_cdr3_replication_by_length.csv',index=False)
c.close()
db=duckdb.connect(str(D/'catalogue.duckdb'))
for name,file in [('nodes','nodes.parquet'),('buckets','bucket_assignments.parquet'),('edges','full_edges_r2.parquet'),('exact_context','exact_context_diversity.parquet'),('source_coverage','cdr3_study_coverage.parquet')]:
    if (D/file).exists():db.execute(f"CREATE OR REPLACE VIEW {name} AS SELECT * FROM read_parquet('{D/file}')")
db.close();print(json.dumps(rows,indent=2),flush=True)
