"""Independent numerical checks of identities, alignments, and shape assignments."""
from common import *
import duckdb,re,random
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.SVDSuperimposer import SVDSuperimposer
from scipy import stats
import antpack
c=duckdb.connect();c.execute("SET threads=3;SET memory_limit='5GB'");checks=[]
def passed(name,details):checks.append({'check':name,'status':'passed','details':details});log(name)

sample=c.execute(f"SELECT * FROM read_parquet('{D}/shared_domains.parquet')USING SAMPLE 500 ROWS (reservoir, 2811)").df()
ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
for r in sample.itertuples():
 p=r.framework_key.split('|');assert len(p)==4
 assert p[0]+r.cdr1+p[1]+r.cdr2+p[2]+r.cdr3+p[3]==r.sequence_aa
 assert bytes(r.framework_id).hex()==fw_id(r.framework_key)
 result=ann.analyze_seq(r.sequence_aa);seq,lab,_,_=ann.trim_alignment(r.sequence_aa,result)
 assert seq==r.sequence_aa
 base=[int(re.match(r'\d+',x)[0])for x in lab]
 seg=[''.join(a for a,b in zip(seq,base)if lo<=b<=hi)for lo,hi in [(1,26),(39,55),(66,104),(118,128)]]
 assert seg==p
passed('Independent IMGT annotation and four-segment reconstruction',len(sample))

matrix=substitution_matrices.load('BLOSUM62')
lev=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
def penalty(a,b):
 # Independent full-matrix lexicographic alignment (C++ uses rolling arrays).
 dp=[[(0,0)]*(len(b)+1)for _ in range(len(a)+1)]
 for i in range(len(a)+1):dp[i][0]=(i,6*i)
 for j in range(len(b)+1):dp[0][j]=(j,6*j)
 for i in range(1,len(a)+1):
  for j in range(1,len(b)+1):
   x=dp[i-1][j-1];u=dp[i-1][j];v=dp[i][j-1]
   dp[i][j]=min((x[0]+(a[i-1]!=b[j-1]),x[1]-matrix[a[i-1],b[j-1]]),(u[0]+1,u[1]+6),(v[0]+1,v[1]+6))
 d,negative_score=dp[-1][-1];return d,int(sum(matrix[x,x]for x in a+b)+2*negative_score)
for fixed,other in [('cdr2','cdr1'),('cdr1','cdr2')]:
 file=D/f'context_edges_{fixed}.parquet'
 actual=c.execute(f"SELECT count(*) FROM read_parquet('{file}')").fetchone()[0]
 expected=int(c.execute(f"SELECT sum(n*(n-1)/2)FROM(SELECT count(*)n FROM read_parquet('{D}/contexts.parquet')GROUP BY framework_id,{fixed})").fetchone()[0]);assert expected==actual
 edges=c.execute(f"WITH e AS(SELECT * FROM read_parquet('{file}')USING SAMPLE 500 ROWS(reservoir,2811))SELECT e.*,a.framework_id fa,b.framework_id fb,a.{fixed} fixa,b.{fixed} fixb,a.{other} a,b.{other} b FROM e JOIN read_parquet('{D}/contexts.parquet')a ON e.context_a=a.context_id JOIN read_parquet('{D}/contexts.parquet')b ON e.context_b=b.context_id").df()
 for r in edges.itertuples():
  assert r.context_a<r.context_b and r.fa==r.fb and r.fixa==r.fixb
  assert -lev.score(r.a,r.b)==r.edit_distance
  assert penalty(r.a,r.b)==(r.edit_distance,r.blosum_penalty2)
 passed(f'Exhaustive {fixed}-fixed context count and independent edit/BLOSUM checks',{'total':actual,'sample':len(edges)})

raw={}
for line in (S.parent/'experimental_structures.jsonl').open():
 r=json.loads(line);raw[r['instance']]=r
pairs=pd.read_csv(R/'experimental_exact_framework_pairs.csv');differences=[]
for r in pairs.itertuples():
 A=raw[r.instance_a]['ca_trace'];B=raw[r.instance_b]['ca_trace'];a={x['position']:x for x in A};b={x['position']:x for x in B};labels=sorted(x for x in a.keys()&b.keys()if a[x]['region']in['framework','FR2'])
 X=np.array([a[x]['xyz']for x in labels]);Y=np.array([b[x]['xyz']for x in labels]);svd=SVDSuperimposer();svd.set(Y,X);svd.run();assert abs(svd.get_rms()-r.framework_rmsd)<1e-8
 if r.same_length:
  rot,tran=svd.get_rotran();X=np.array([x['xyz']for x in A if x['region']=='CDR3']);Y=np.array([x['xyz']for x in B if x['region']=='CDR3']);assert len(X)==r.length_a==len(Y)
  rms=np.sqrt(np.sum((X@rot+tran-Y)**2,axis=1).mean());differences.append(abs(rms-r.cdr3_shape_rmsd));assert differences[-1]<1e-8
passed('Independent BioPython framework superpositions and CDR3 RMSDs',{'pairs':len(pairs),'same_length':len(differences),'max_error':max(differences)})

pred=pd.read_csv(R/'predicted_exact_framework_pairs.csv');buckets=pd.read_csv(R/'predicted_shape_buckets.csv')
for (source,cut,bucket),g in buckets.groupby(['source','threshold_angstrom','shape_bucket']):
 assert g.framework_id.nunique()==g.length.nunique()==1
 ids=set(g.id);p=pred[pred.id_a.isin(ids)&pred.id_b.isin(ids)&pred.source.eq(source)]
 assert len(p)==len(ids)*(len(ids)-1)//2
 if len(p):assert p.shape_rmsd.max()<=cut+1e-10
passed('Every predicted shape bucket obeys its maximum pairwise RMSD bound',len(buckets))

run=json.loads((R/'prediction_run.json').read_text());assert all(x['status']=='ok'for x in run['cases'])
geom=pd.read_csv(R/'predicted_ensemble_geometry.csv');assert len(geom)==4*len(run['cases'])
assert geom.groupby('id').member.nunique().eq(4).all()
assert geom.groupby('id').selected.sum().eq(1).all()
expected=np.where(geom.framework_mid_fraction>=.5,'contacting',np.where(geom.framework_mid_fraction==0,'detached','mixed'))
assert np.all(expected==geom.framework_class)
passed('All predictions have four members, one selected model, and consistent class labels',len(run['cases']))

full=pd.read_csv(R/'full_biochemical_associations.csv');assert len(full)==14
assert np.allclose(stats.false_discovery_control(full.p),full.q_full_14)
pg=pd.read_csv(R/'full_biochemistry_by_programme.csv')
for r in full.itertuples():
 g=pg[(pg.fixed==r.fixed)&(pg.property==r.property)];assert len(g)==r.programmes;assert abs(g.effect.mean()-r.effect)<1e-10
passed('Full-catalogue programme averaging and multiple-testing adjustment',14)

# Check the SQL moment regression against an independent explicit dummy fit.
link=D/'full_study_links.parquet'
small=c.execute(f"SELECT d.*,s.study FROM read_parquet('{D}/shared_domains.parquet')d JOIN read_parquet('{link}')s USING(sequence_id)WHERE d.framework_id=(SELECT framework_id FROM read_parquet('{D}/framework_catalogue.parquet')WHERE n_domains BETWEEN 150 AND 200 ORDER BY framework_id LIMIT 1)AND NOT contains(study,'|')").df()
small['x']=small.cdr1.map(lambda s:charge(s)/len(s));small['y']=small.cdr3.map(lambda s:charge(s)/len(s));small['z']=small.cdr1.str.len();small['stratum']=pd.MultiIndex.from_frame(small[['study','cdr2','cdr3_length']]).factorize()[0]
M=pd.get_dummies(small.stratum,dtype=float).to_numpy();X=small[['x','z']].to_numpy();y=small.y.to_numpy();Z=np.column_stack([X,M]);beta=np.linalg.lstsq(Z,y,rcond=None)[0]
xd=X-M@np.linalg.lstsq(M,X,rcond=None)[0];yd=y-M@np.linalg.lstsq(M,y,rcond=None)[0];G=xd.T@xd;within=np.linalg.pinv(G)@(xd.T@yd)
if np.linalg.matrix_rank(G)==2:assert np.max(abs(beta[:2]-within))<1e-8
c.register('small',small);v=c.execute('SELECT sum(n*xx)xx,sum(n*xz)xz,sum(n*zz)zz,sum(n*xy)xy,sum(n*zy)zy FROM(SELECT count(*)n,var_pop(x)xx,covar_pop(x,z)xz,var_pop(z)zz,covar_pop(x,y)xy,covar_pop(z,y)zy FROM small GROUP BY stratum)').fetchone();sqlbeta=np.linalg.pinv([[v[0],v[1]],[v[1],v[2]]])@np.array([v[3],v[4]]);assert np.max(abs(sqlbeta-within))<1e-8
passed('SQL moment estimates agree with independent within-stratum regression',len(small))
(R/'verification.json').write_text(json.dumps({'checks':checks,'all_passed':True},indent=2))
