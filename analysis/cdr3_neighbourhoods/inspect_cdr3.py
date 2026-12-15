"""Find every exact radius-1/2 neighbour of a CDR3 in the full catalogue."""
import argparse,json
from pathlib import Path
import duckdb
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1'
parser=argparse.ArgumentParser();parser.add_argument('sequence');parser.add_argument('--radius',type=int,choices=[1,2],default=2);parser.add_argument('--output',type=Path,required=True);a=parser.parse_args();seq=a.sequence.upper().strip()
if not seq or any(x not in 'ACDEFGHIKLMNPQRSTVWY'for x in seq):parser.error('Provide an unambiguous amino-acid CDR3 sequence')
c=duckdb.connect(str(D/'catalogue.duckdb'),read_only=True);node=c.execute('SELECT node_id FROM nodes WHERE cdr3=?',[seq]).fetchone()
if not node:raise SystemExit('CDR3 is not in the verified catalogue')
query='''WITH neighbours AS (SELECT CASE WHEN node_a=? THEN node_b ELSE node_a END node_id,substitutions distance,blosum_penalty2/2.0 blosum_penalty FROM edges WHERE (node_a=? OR node_b=?) AND substitutions<=? UNION ALL SELECT ?,0,0)
 SELECT n.*,e.distance,e.blosum_penalty,x.n_frameworks,x.min_cdr1,x.max_cdr1,x.min_cdr2,x.max_cdr2,s.studies,s.programmes FROM neighbours e JOIN nodes n USING(node_id) JOIN exact_context x USING(cdr3) LEFT JOIN source_coverage s USING(cdr3) ORDER BY e.distance,e.blosum_penalty,n.cdr3'''
result=c.execute(query,[node[0],node[0],node[0],a.radius,node[0]]).df();a.output.parent.mkdir(parents=True,exist_ok=True);result.to_csv(a.output,index=False)
print(json.dumps({'query':seq,'length':len(seq),'exact_group_domains':int(result.iloc[0].n_domains),'neighbours_excluding_query':len(result)-1,'output':str(a.output)},indent=2))
