"""Inspect either exact-framework hierarchy from any full-catalogue context ID.
Example: .venv/bin/python analysis/identical_framework_cdr3/inspect_context.py --context 1 --fixed cdr2
Ranks edit distance first, conservative BLOSUM62 substitutions second.
"""
from common import *
import argparse,duckdb
ap=argparse.ArgumentParser();ap.add_argument('--context',type=int,required=True);ap.add_argument('--fixed',choices=['cdr1','cdr2'],default='cdr2');ap.add_argument('--limit',type=int,default=20);ap.add_argument('--output',type=Path);a=ap.parse_args()
if not 1<=a.limit<=200:ap.error('--limit must be 1..200')
c=duckdb.connect();contexts=str(D/'contexts.parquet');edges=str(D/f'context_edges_{a.fixed}.parquet')
anchor=c.execute(f"SELECT * FROM read_parquet('{contexts}')WHERE context_id=?",[a.context]).df()
if not len(anchor):ap.error('Context not found')
row=anchor.iloc[0];other='cdr1'if a.fixed=='cdr2'else'cdr2'
near=c.execute(f"WITH near AS(SELECT CASE WHEN context_a=? THEN context_b ELSE context_a END context_id,edit_distance,blosum_penalty2 FROM read_parquet('{edges}')WHERE context_a=? OR context_b=? UNION ALL SELECT ?,0,0)SELECT c.context_id,edit_distance,blosum_penalty2,c.cdr1,c.cdr2,n_domains,min_cdr3,max_cdr3,mean_length,sd_length,mean_charge,sd_charge,cys_frequency,source_mask FROM near JOIN read_parquet('{contexts}')c USING(context_id)ORDER BY edit_distance,blosum_penalty2,context_id LIMIT ?",[a.context,a.context,a.context,a.context,a.limit]).df()
out={'anchor_context':a.context,'framework_id':bytes(row.framework_id).hex(),'identical_loop':a.fixed,'ranked_loop':other,'ranking':'minimum global unit edit distance; then BLOSUM62 penalty among minimum-edit alignments, gap score -6','neighbors':[]}
for r in near.to_dict('records'):
 sample=c.execute(f"SELECT d.cdr3,d.cdr3_length,hex(d.sequence_id)sequence_id,s.study,d.source_mask FROM read_parquet('{D}/shared_domains.parquet')d LEFT JOIN read_parquet('{D}/full_study_links.parquet')s USING(sequence_id)WHERE d.framework_id=? AND d.cdr1=? AND d.cdr2=? ORDER BY d.sequence_id LIMIT 8",[bytes(row.framework_id),r['cdr1'],r['cdr2']]).df()
 r['examples']=sample.where(pd.notnull(sample),None).to_dict('records');out['neighbors'].append(r)
text=json.dumps(out,indent=2)
if a.output:a.output.write_text(text+'\n')
else:print(text)
