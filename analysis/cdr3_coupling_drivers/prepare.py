from common import *
from Bio import Align
from Bio.Align import substitution_matrices
p=pd.read_parquet(N/'domains.parquet');raw=np.load(N/'raw.npz')['raw'];q=pd.read_parquet(N/'substitution_features.parquet');m=substitution_matrices.load('BLOSUM62')
q['zone']=[zone(i,L)for i,L in zip(q.position,q.length)];q['relative_position']=(q.position+.5)/q.length;q['N_offset']=q.position+1;q['C_offset']=q.length-q.position
q['severity']=[(m[a,a]+m[b,b])/2-m[a,b]for a,b in zip(q.from_aa,q.to_aa)];q['exchange_id']=q.from_aa+q.to_aa
q['same_loop_lengths']=(q.cdr1_length==0)&(q.cdr2_length==0)
a=q.a.to_numpy();b=q.b.to_numpy();ar=raw[a][:,FW];br=raw[b][:,FW];known=(ar>0)&(br>0)
q['framework_difference']=100*((ar!=br)&known).sum(1)/known.sum(1);q['framework_gaps']=np.count_nonzero((ar==0)!=(br==0),axis=1)
q['framework_identical']=p.framework_aa.to_numpy()[a]==p.framework_aa.to_numpy()[b]
q['V_mismatch_mean']=(p.V_mismatches.to_numpy()[a]+p.V_mismatches.to_numpy()[b])/2
q['V_mismatch_difference']=abs(p.V_mismatches.to_numpy()[a]-p.V_mismatches.to_numpy()[b])
al=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
for loop in ['cdr1','cdr2']:
    s=p[loop].to_numpy()[a];t=p[loop].to_numpy()[b];q[loop+'_difference']=[-100*al.score(x,y)/max(len(x),len(y))for x,y in zip(s,t)]
    q[loop+'_exact_difference']=100*(s!=t).astype(float)
    q[loop+'_length_abs']=abs(q[loop+'_length'])
q['loop_mean_difference']=(q.cdr1_difference+q.cdr2_difference)/2
for prop in ['charge','cysteine','proline','glycine','aromatic','hydrophobic']:q['abs_'+prop]=abs(q['c3_'+prop])
def charge(s):return s.count('K')+s.count('R')-s.count('D')-s.count('E')
q['cdr3_charge_mean']=[(charge(x)+charge(y))/2 for x,y in zip(p.cdr3.to_numpy()[a],p.cdr3.to_numpy()[b])]
q['cdr3_cys_mean']=[(x.count('C')+y.count('C'))/2 for x,y in zip(p.cdr3.to_numpy()[a],p.cdr3.to_numpy()[b])]
q.to_parquet(D/'substitutions.parquet',index=False,compression='zstd');log(f'Prepared {len(q):,} substitutions, {q.framework_identical.sum():,} same-framework pairs, {q.same_loop_lengths.sum():,} same-loop-length pairs')
