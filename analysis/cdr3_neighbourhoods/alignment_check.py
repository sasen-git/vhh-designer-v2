"""Check whether gapped CDR3 alignment changes the fixed-length interpretation."""
import json,time
from pathlib import Path
import numpy as np,pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
pairs=pd.read_parquet(D/'pair_features.parquet',columns=['node_a','node_b','distance']);q=pairs.drop_duplicates(['node_a','node_b']).copy();nodes=pd.read_parquet(D/'panel_nodes.parquet');strings=nodes.cdr3.to_numpy()
m=substitution_matrices.load('BLOSUM62');align=Align.PairwiseAligner(mode='global',substitution_matrix=m,open_gap_score=-10,extend_gap_score=-1)
matrix=np.zeros((256,256),float)
for a in 'ACDEFGHIKLMNPQRSTVWY':
 for b in 'ACDEFGHIKLMNPQRSTVWY':matrix[ord(a),ord(b)]=m[a,b]
flags=[];improvements=[]
for i,j in zip(q.node_a,q.node_b):
 a,b=strings[i],strings[j]
 if i==j:flags.append(False);improvements.append(0.);continue
 ungapped=sum(matrix[x,y]for x,y in zip(a.encode(),b.encode()));gapped=align.score(a,b);delta=gapped-ungapped
 flags.append(delta>1e-8);improvements.append(delta)
q['gap_preferred']=flags;q['gapped_score_gain']=improvements
q[['node_a','node_b','gap_preferred','gapped_score_gain']].to_parquet(D/'cdr3_alignment_flags.parquet',index=False)
q.groupby('distance').agg(unique_directed_cdr3_pairs=('node_a','size'),gap_preferred=('gap_preferred','sum'),gap_preferred_fraction=('gap_preferred','mean')).to_csv(R/'cdr3_alignment_audit.csv')
print('CDR3 gapped-alignment check complete',len(q),sum(flags),flush=True)
