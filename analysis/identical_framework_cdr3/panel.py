"""Exact framework panel, all within-framework pairs, both loop hierarchies."""
from common import *
from Bio import Align
from Bio.Align import substitution_matrices
import pyarrow as pa,pyarrow.parquet as pq,itertools
p=pd.read_parquet(N/'domains.parquet');p['panel_row']=np.arange(len(p));keys=[split_framework(r.sequence_aa,r.cdr1,r.cdr2,r.cdr3,r.framework_aa)for r in p.itertuples()];p['framework_key']=keys
audit={'original_panel':len(p),'ambiguous_segmentation':int(p.framework_key.isna().sum())};p=p[p.framework_key.notna()].copy();p['framework_id']=p.framework_key.map(fw_id);sz=p.groupby('framework_id').size();p=p[p.framework_id.isin(sz[sz>1].index)].copy().reset_index(drop=True);p['row']=np.arange(len(p));p['component']=np.load(N/'panel_components_r1.npy')[p.node.to_numpy()]
for fixed in ['cdr1','cdr2','both']:
    cols=['framework_id','study','species']+(['cdr1','cdr2']if fixed=='both'else[fixed]);p['stratum_'+fixed]=pd.MultiIndex.from_frame(p[cols]).factorize()[0]
p.to_parquet(D/'panel.parquet',index=False,compression='zstd')
align=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
bl=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
cache={}
def loop_distance(a,b):
    if a==b:return 0,0.
    key=tuple(sorted([a,b]))
    if key not in cache:cache[key]=(int(-align.score(a,b)),float((bl.score(a,a)+bl.score(b,b))/2-bl.score(a,b)))
    return cache[key]
rows=[];writer=None;total=0
def flush():
    global rows,writer,total
    if not rows:return
    table=pa.Table.from_pylist(rows)
    if writer is None:writer=pq.ParquetWriter(D/'pairs.parquet',table.schema,compression='zstd')
    writer.write_table(table);total+=len(rows);rows=[]
for fi,(fw,g)in enumerate(p.groupby('framework_id',sort=False)):
    records=list(g.itertuples())
    for x,y in itertools.combinations(records,2):
        d1,b1=loop_distance(x.cdr1,y.cdr1);d2,b2=loop_distance(x.cdr2,y.cdr2);dc=-align.score(x.cdr3,y.cdr3);Lx=len(x.cdr3);Ly=len(y.cdr3)
        r={'a':x.row,'b':y.row,'framework_id':fw,'d1':d1,'d2':d2,'blosum1':b1,'blosum2':b2,'cdr1_difference':100*d1/max(len(x.cdr1),len(y.cdr1)),'cdr2_difference':100*d2/max(len(x.cdr2),len(y.cdr2)),'cdr1_length_difference':abs(len(x.cdr1)-len(y.cdr1)),'cdr2_length_difference':abs(len(x.cdr2)-len(y.cdr2)),'cdr3_difference':100*dc/max(Lx,Ly),'cdr3_distance':int(dc),'cdr3_length_difference':abs(Lx-Ly),'cdr3_length_mean':(Lx+Ly)/2,'same_cdr3_length':Lx==Ly,'cdr3_charge_difference':abs(charge(x.cdr3)-charge(y.cdr3)),'cdr3_charge_density_difference':abs(charge(x.cdr3)/Lx-charge(y.cdr3)/Ly),'cdr3_cysteine_difference':abs(x.cdr3.count('C')-y.cdr3.count('C')),'cdr3_cysteine_presence_match':int(('C'in x.cdr3)==('C'in y.cdr3)),'cdr3_aromatic_density_difference':abs(sum(x.cdr3.count(a)for a in 'FYW')/Lx-sum(y.cdr3.count(a)for a in 'FYW')/Ly),'cdr3_proline_density_difference':abs(x.cdr3.count('P')/Lx-y.cdr3.count('P')/Ly),'cdr3_glycine_density_difference':abs(x.cdr3.count('G')/Lx-y.cdr3.count('G')/Ly),'cdr3_N3_difference':100*sum(a!=b for a,b in zip(x.cdr3[:3],y.cdr3[:3]))/3,'cdr3_C3_difference':100*sum(a!=b for a,b in zip(x.cdr3[-3:],y.cdr3[-3:]))/3,'same_study':x.study==y.study,'same_species':x.species==y.species,'single_programme_pair':x.single_programme and y.single_programme and x.programme==y.programme,'programme':x.programme if x.programme==y.programme else'across','different_component':x.component!=y.component,'stratum_cdr1':x.stratum_cdr1,'stratum_cdr2':x.stratum_cdr2}
        rows.append(r)
        if len(rows)>=100000:flush()
    if fi%2000==0:log(f'{fi:,} frameworks, {total+len(rows):,} pairs')
flush();writer.close();audit.update(repeated_frameworks=p.framework_id.nunique(),domains=len(p),pairs=total)
(R/'panel_audit.json').write_text(json.dumps(audit,indent=2));log(audit)
