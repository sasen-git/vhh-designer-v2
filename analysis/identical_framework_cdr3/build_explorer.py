"""Small embedded views into the exhaustive, provenance-linked context catalogue."""
from common import *
import duckdb
c=duckdb.connect();c.execute("SET threads=3;SET memory_limit='5GB'")
fws=c.execute(f"SELECT * FROM read_parquet('{D}/framework_catalogue.parquet')WHERE n_cdr1>=4 AND n_cdr2>=4 ORDER BY n_domains DESC LIMIT 4").df();output=[]
for f in fws.itertuples():
 anchor=c.execute(f"SELECT * FROM read_parquet('{D}/contexts.parquet')WHERE framework_id=? ORDER BY n_domains DESC,context_id LIMIT 1",[bytes(f.framework_id)]).df().iloc[0]
 item={'framework_id':bytes(f.framework_id).hex(),'framework_key':f.framework_key,'domains':int(f.n_domains),'anchor_context':int(anchor.context_id),'anchor_cdr1':anchor.cdr1,'anchor_cdr2':anchor.cdr2,'directions':{}}
 for fixed in ['cdr2','cdr1']:
  edge=D/f'context_edges_{fixed}.parquet';n=int(anchor.context_id)
  near=c.execute(f"WITH near AS(SELECT CASE WHEN context_a=? THEN context_b ELSE context_a END context_id,edit_distance,blosum_penalty2 FROM read_parquet('{edge}')WHERE context_a=? OR context_b=? UNION ALL SELECT ?,0,0)SELECT c.*,edit_distance,blosum_penalty2 FROM near JOIN read_parquet('{D}/contexts.parquet')c USING(context_id)ORDER BY edit_distance,blosum_penalty2,context_id LIMIT 8",[n,n,n,n]).df()
  c.register('wanted',near[['context_id','cdr1','cdr2']]);c.execute(f"CREATE OR REPLACE TEMP TABLE selected AS SELECT w.context_id,d.sequence_id,d.cdr3,d.cdr3_length,d.cdr3_charge,d.source_mask FROM read_parquet('{D}/shared_domains.parquet')d JOIN wanted w USING(cdr1,cdr2)WHERE framework_id=?",[bytes(f.framework_id)])
  hist=c.execute('SELECT context_id,cdr3_length,count(*)n FROM selected GROUP BY context_id,cdr3_length ORDER BY cdr3_length').df()
  example=c.execute(f"SELECT context_id,hex(sequence_id)sequence_id,cdr3,study,source_mask FROM(SELECT *,row_number()OVER(PARTITION BY context_id ORDER BY sequence_id)rank FROM selected)LEFT JOIN read_parquet('{D}/full_study_links.parquet')USING(sequence_id)WHERE rank<=3").df()
  records=[]
  for r in near.drop(columns=['framework_id']).to_dict('records'):
   r['histogram']=hist[hist.context_id.eq(r['context_id'])][['cdr3_length','n']].to_dict('records');r['examples']=example[example.context_id.eq(r['context_id'])].drop(columns='context_id').where(pd.notnull(example),None).to_dict('records');records.append(r)
  item['directions'][fixed]=records
 output.append(item);log('Explorer family '+item['framework_id'][:10])
(R/'hierarchy_examples.json').write_text(json.dumps(output,separators=(',',':')))
