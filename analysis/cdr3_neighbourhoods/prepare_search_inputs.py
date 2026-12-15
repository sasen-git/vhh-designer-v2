"""Reconstruct native search/bucket inputs deterministically from portable data."""
from pathlib import Path
import pandas as pd,duckdb
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1'
p=pd.read_parquet(D/'domains.parquet')
z=p[p.single_programme&p.cdr3_length.ge(8)].sort_values('id').groupby(['node','programme','V','J','species'],sort=False).head(2)
old=D/'context_representative_rows.parquet'
if old.exists():assert z.row.tolist()==pd.read_parquet(old).row.tolist()
z[['row']].to_parquet(old,index=False)
names=sorted(p.loc[p.single_programme,'programme'].unique());lookup={v:k for k,v in enumerate(names)}
tsv=z[['row','node','programme']].copy();tsv.programme=tsv.programme.map(lookup)
oldtsv=D/'context_representatives.tsv';text=tsv.to_csv(index=False,header=False,sep='\t')
if oldtsv.exists():assert oldtsv.read_text()==text
oldtsv.write_text(text)
c=duckdb.connect();c.execute(f"COPY (SELECT n_domains FROM read_parquet('{D}/nodes.parquet') ORDER BY node_id) TO '{D}/node_weights.txt' (HEADER false)")
print(f'Prepared {len(z):,} context representatives and full-catalogue centre weights')
