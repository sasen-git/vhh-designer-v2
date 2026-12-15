"""Stable full-catalogue node IDs and BLOSUM scoring table."""
from pathlib import Path
import duckdb
from Bio.Align import substitution_matrices
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1'
c=duckdb.connect();c.execute("SET threads=4;SET memory_limit='4GB'")
out=D/'nodes.parquet'
if not out.exists():c.execute(f"COPY (SELECT (row_number() OVER(ORDER BY cdr3_length,cdr3)-1)::UINTEGER node_id,* FROM read_parquet('{D}/cdr3_catalogue.parquet')) TO '{out}' (FORMAT PARQUET,COMPRESSION ZSTD)")
c.execute(f"COPY (SELECT node_id,cdr3 FROM read_parquet('{out}') ORDER BY cdr3_length,cdr3) TO '{D}/nodes.tsv' (HEADER false,DELIMITER '\t')")
m=substitution_matrices.load('BLOSUM62');aa='ACDEFGHIKLMNPQRSTVWY'
(D/'blosum62.txt').write_text(''.join(f'{a} {b} {int(m[a,b])}\n' for a in aa for b in aa))
print('Exported full-catalogue nodes and substitution matrix.',flush=True)
