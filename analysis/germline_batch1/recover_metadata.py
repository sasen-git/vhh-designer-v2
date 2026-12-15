"""Read original OAS provider metadata for the existing primary sequence sample."""
import json, time
from pathlib import Path
import duckdb
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / 'data_library/derived/germline-batch1-v1'
D.mkdir(parents=True, exist_ok=True)
def log(s): print(time.strftime('%H:%M:%S'), s, flush=True)

out = D / 'provider_observations.parquet'
if not out.exists():
    f = np.load(ROOT/'data_library/derived/cdr3-prediction-v1/features.npz')
    wanted = pd.DataFrame({'id':f['sequence_id'][f['primary']], 'programme':f['programme'][f['primary']]})
    c = duckdb.connect()
    c.execute("SET memory_limit='4GB'; SET threads=3; SET max_temp_directory_size='16GB'")
    c.execute(f"SET temp_directory='{D}/tmp'")
    c.register('wanted', wanted)
    mapping = str(ROOT/'data_library/derived/crossdb-v1/input_domain_map.parquet')
    log(f'Linking {len(wanted):,} canonical sequences to original inputs')
    c.execute('CREATE TEMP TABLE inputs AS SELECT DISTINCT m.input_id,w.id,w.programme FROM read_parquet(?) m JOIN wanted w ON m.sequence_id=from_hex(w.id) WHERE m.complete', [mapping])
    log(f'Linked {c.execute("SELECT count(*) FROM inputs").fetchone()[0]:,} original input forms')
    source = str(ROOT/'data_library/derived/oas-core-v1/*.parquet')
    fields = ['study_accession','run_accession','subject_label','v_call','v_call_2','v_call_3','v_support','v_support_secondary','v_support_2','v_support_3','j_call','d_call','v_call_species','j_call_species','v_call_species_matches_organism','j_call_species_matches_organism','v_identity','j_identity','species','source_file_id','source_row','validation_role']
    schema = set(c.execute('DESCRIBE SELECT * FROM read_parquet(?,union_by_name=true)',[source]).df().column_name)
    columns = ','.join('o.'+x if x in schema else 'NULL AS '+x for x in fields)
    c.execute(f"COPY (SELECT DISTINCT i.id,i.programme,{columns} FROM read_parquet('{source}',union_by_name=true) o JOIN inputs i ON o.aa_sha256=i.input_id) TO '{out}' (FORMAT PARQUET,COMPRESSION ZSTD)")
    c.close()
    log('Provider metadata recovered')
log(f'Cache ready: {out}')
