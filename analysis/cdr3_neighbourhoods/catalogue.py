"""Exhaustive fixed-length and identical-CDR3 catalogue over the full inventory."""
import json,time,shutil
from pathlib import Path
import duckdb
ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1'
R=HERE/'results'
for p in (D,R):p.mkdir(parents=True,exist_ok=True)
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
if shutil.disk_usage(D).free<170*1024**3:raise RuntimeError('Preserve 170 GiB free-space reserve')
c=duckdb.connect();c.execute("SET memory_limit='6GB';SET threads=4;SET max_temp_directory_size='24GB';SET preserve_insertion_order=false")
c.execute(f"SET temp_directory='{D}/spill'")
source=str(ROOT/'data_library/derived/hallmark-v1/annotations/*.parquet')
c.execute(f"CREATE VIEW annotations AS SELECT * FROM read_parquet('{source}')")
counts=c.execute("SELECT count(*) total,count(*) FILTER(WHERE numbering_matches_inventory AND length(cdr3)>0 AND length(cdr1)>0 AND length(cdr2)>0) included FROM annotations").fetchone()
(R/'catalogue_input_audit.json').write_text(json.dumps(dict(total=counts[0],included=counts[1],excluded=counts[0]-counts[1]),indent=2))
c.execute('CREATE VIEW valid AS SELECT * FROM annotations WHERE numbering_matches_inventory AND length(cdr3)>0 AND length(cdr1)>0 AND length(cdr2)>0')
out=D/'cdr3_catalogue.parquet'
if not out.exists():
    log(f'Grouping all {counts[1]:,} annotated domains by exact CDR3')
    c.execute(f"COPY (SELECT cdr3,length(cdr3)::SMALLINT cdr3_length,count(*)::INTEGER n_domains,count(DISTINCT cdr1)::INTEGER n_cdr1,count(DISTINCT cdr2)::INTEGER n_cdr2,count(DISTINCT hallmark)::INTEGER n_tetrads FROM valid GROUP BY cdr3) TO '{out}' (FORMAT PARQUET,COMPRESSION ZSTD)")
summary=c.execute(f"SELECT count(*) distinct_cdr3,sum(n_domains) domains,sum(n_domains)FILTER(WHERE n_domains>1) domains_with_shared_cdr3,count(*)FILTER(WHERE n_domains>1) shared_cdr3_groups,max(n_domains) max_domains_in_exact_group,count(*)FILTER(WHERE n_cdr1>1) groups_varying_cdr1,count(*)FILTER(WHERE n_cdr2>1) groups_varying_cdr2,count(*)FILTER(WHERE n_tetrads>1) groups_varying_tetrad FROM read_parquet('{out}')").df().iloc[0].to_dict()
summary={k:int(v)for k,v in summary.items()}
(R/'full_catalogue_summary.json').write_text(json.dumps(summary,indent=2))
c.execute(f"SELECT cdr3_length,count(*) unique_cdr3,sum(n_domains) domains,count(*)FILTER(WHERE n_domains>1) shared_cdr3_groups,sum(n_domains)FILTER(WHERE n_domains>1) domains_with_shared_cdr3 FROM read_parquet('{out}') GROUP BY cdr3_length ORDER BY cdr3_length").df().to_csv(R/'full_length_buckets.csv',index=False)
log(summary)
