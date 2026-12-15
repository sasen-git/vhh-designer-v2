"""Reproduce context IDs, BLOSUM matrices, graph export, and study links.
Run --prepare, compile/run context_neighbours.cpp, then run --export-edges.
Use --study-links separately to rebuild the original-study join.
"""
from common import *
import argparse,duckdb
from Bio.Align import substitution_matrices
ap=argparse.ArgumentParser();ap.add_argument('--prepare',action='store_true');ap.add_argument('--export-edges',action='store_true');ap.add_argument('--study-links',action='store_true');a=ap.parse_args();c=duckdb.connect();c.execute("SET threads=3;SET memory_limit='6GB'")
if a.prepare:
 c.execute(f"COPY(SELECT(row_number()OVER(ORDER BY framework_id,cdr1,cdr2)-1)::UINTEGER context_id,(dense_rank()OVER(ORDER BY framework_id)-1)::UINTEGER fw_index,* FROM read_parquet('{D}/bins_both.parquet')ORDER BY context_id)TO '{D}/contexts.parquet'(FORMAT PARQUET,COMPRESSION ZSTD)")
 c.execute(f"COPY(SELECT context_id,fw_index,cdr1,cdr2 FROM read_parquet('{D}/contexts.parquet')ORDER BY context_id)TO '{D}/contexts.tsv'(FORMAT CSV,DELIMITER '\t',HEADER FALSE)")
 m=substitution_matrices.load('BLOSUM62');np.savetxt(D/'blosum62.txt',[[m[x,y]for y in AA]for x in AA],fmt='%d')
if a.export_edges:
 dtype=np.dtype([('context_a','<u4'),('context_b','<u4'),('edit_distance','<u2'),('blosum_penalty2','<i2')])
 for fixed in ['cdr2','cdr1']:
  arr=np.memmap(D/f'context_edges_{fixed}.bin',dtype=dtype,mode='r');pd.DataFrame.from_records(arr).to_parquet(D/f'context_edges_{fixed}.parquet',index=False,compression='zstd');log((fixed,len(arr)))
if a.study_links:
 c.execute(f"COPY(SELECT s.sequence_id,string_agg(DISTINCT s.study,'|'ORDER BY s.study)study FROM read_parquet('{ROOT}/data_library/derived/crossdb-v1/sequence_studies.parquet')s JOIN read_parquet('{D}/shared_domains.parquet')d USING(sequence_id)GROUP BY s.sequence_id)TO '{D}/full_study_links.parquet'(FORMAT PARQUET,COMPRESSION ZSTD)")
