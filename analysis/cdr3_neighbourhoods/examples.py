"""Illustrative sequence alignments: fixed anchors, no example-based inference."""
import json,re
from pathlib import Path
import numpy as np,pandas as pd
import antpack
from Bio import Align
from Bio.Align import substitution_matrices
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
p=pd.read_parquet(D/'domains.parquet');q=pd.read_parquet(D/'pair_features.parquet');nodes=pd.read_parquet(D/'panel_nodes.parquet')
raw=np.load(D/'raw.npz')['raw'];ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
mat=substitution_matrices.load('BLOSUM62');al=Align.PairwiseAligner(mode='global',substitution_matrix=mat,open_gap_score=-10,extend_gap_score=-1)
def alignment(a,b):
    z=al.align(a,b)[0];x='';y=''
    for i in range(z.coordinates.shape[1]-1):
        a0,a1=z.coordinates[0,i:i+2];b0,b1=z.coordinates[1,i:i+2];da=a1-a0;db=b1-b0
        if da and db:x+=a[a0:a1];y+=b[b0:b1]
        elif da:x+=a[a0:a1];y+='-'*da
        else:x+='-'*db;y+=b[b0:b1]
    assert x.replace('-','')==a and y.replace('-','')==b
    return [x,y]
cache={}
def domain(i):
    i=int(i)
    if i in cache:return cache[i]
    r=p.iloc[i];seq,nums,_,_=ann.trim_alignment(r.sequence_aa,ann.analyze_seq(r.sequence_aa))
    assert seq==r.sequence_aa
    z={k:str(r[k]) for k in ['id','programme','study','species','V','J','V_call','J_call','tetrad','cdr1','cdr2','cdr3','sequence_aa']}
    z.update(row=i,positions=nums,strict_provider=bool(r.strict_provider),V_ties=int(r.V_ties),J_ties=int(r.J_ties),panel_contexts_for_cdr3=int(nodes.loc[r.node,'panel_domains']))
    cache[i]=z;return z
def make(a,b,label,description):
    a=int(a);b=int(b);u=domain(a);v=domain(b);s=u['cdr3'];t=v['cdr3'];assert len(s)==len(t)
    diff=[i for i,(x,y)in enumerate(zip(s,t))if x!=y];pen=sum((mat[x,x]+mat[y,y])/2-mat[x,y]for x,y in zip(s,t)if x!=y)
    fwpos=list(range(1,27))+list(range(39,56))+list(range(66,105))+list(range(118,129))
    fw=[{'position':k,'a':'-'if raw[a,k-1]==0 else 'ACDEFGHIKLMNPQRSTVWY'[raw[a,k-1]-1],'b':'-'if raw[b,k-1]==0 else 'ACDEFGHIKLMNPQRSTVWY'[raw[b,k-1]-1]} for k in fwpos if raw[a,k-1]!=raw[b,k-1]]
    return dict(label=label,description=description,a=u,b=v,length=len(s),distance=len(diff),penalty=float(pen),changed_indices=diff,cdr1_alignment=alignment(u['cdr1'],v['cdr1']),cdr2_alignment=alignment(u['cdr2'],v['cdr2']),framework_changes=fw,same_VJ=u['V']==v['V']and u['J']==v['J'],same_programme=u['programme']==v['programme'])

# Each length explorer uses one fixed anchor for every displayed distance.
# Choose support/source coverage without consulting non-CDR3 similarities.
within=q[(q.relation==0)&q.cdr3_length.between(8,35)].copy();shells=within.groupby('a').distance.nunique();anchors=[]
for L,part in within.groupby('cdr3_length'):
    choices=p.loc[part.a.unique()].copy();choices['shells']=choices.index.map(shells);choices['support']=choices.node.map(nodes.set_index('node').panel_domains);choices['natural_preference']=choices.programme.ne('PRJNA756264')
    choices=choices.sort_values(['shells','natural_preference','strict_provider','support','id'],ascending=[False,False,False,False,True]);a=int(choices.index[0]);rows=[]
    for _,pair in part[part.a==a].sort_values('distance').iterrows():rows.append(make(a,pair.b,f"{int(pair.distance)} differences",'Closest available biochemical neighbour at this exact substitution count, within the same programme. Other residues did not determine example selection.'))
    anchors.append({'length':int(L),'anchor':domain(a),'comparisons':rows})

curated=[]
z=q[q.distance.eq(0)&q.same_VJ&q.same_study&q.cdr3_length.between(12,25)&((q.near_cdr1_length_difference>0)|(q.near_cdr2_length_difference>0))]
z=z[p.strict_provider.to_numpy()[z.a]&p.strict_provider.to_numpy()[z.b]]
r=z.sort_values(['near_framework_identity','a'],ascending=[False,True]).iloc[0]
curated.append(make(r.a,r.b,'Same CDR3, different CDR2 length','Illustrative extreme: identical CDR3 and the same inferred V/J and study, with a CDR2 insertion/deletion. Selected for this contrast; not independent evidence of biological tolerance.'))
z=q[q.distance.eq(0)&q.relation.eq(1)&q.cdr3_length.between(12,25)&((q.near_cdr1_length_difference>0)|(q.near_cdr2_length_difference>0))]
r=z.sort_values(['near_framework_identity','a'],ascending=[False,True]).iloc[0]
curated.append(make(r.a,r.b,'Same CDR3 across source programmes','An exact loop shared across registered programmes with differing CDR1 length. Separate accessions do not establish independent biological origin; this example has ambiguous ancestry.'))
s=pd.read_parquet(D/'substitution_features.parquet')
for tag,mask,description in [('Conservative change, rest identical',s.rest_identical&s.strict_provider,'A one-residue CDR3 exchange can occur without any change elsewhere in the observed full sequence. These are observational sequences, not a controlled mutation experiment.'),('Cysteine change with context differences',s.c3_cysteine.ne(0)&s.strict_provider&~s.rest_identical,'Inspect a cysteine exchange and accompanying residues. Co-occurrence does not establish a disulfide bond or compensatory mechanism.')]:
    z=s[mask&s.length.between(12,25)].copy();z['penalty']=[(mat[a,a]+mat[b,b])/2-mat[a,b]for a,b in zip(z.from_aa,z.to_aa)];r=z.sort_values(['penalty','a']).iloc[0]
    curated.append(make(r.a,r.b,tag,description))
out={'explorer':anchors,'curated':curated,'note':'Selected illustrations, not an exhaustive alignment viewer. Complete groups and distances are in the portable catalogue. IMGT numbering from AntPack; paired CDR1/2 visual alignment uses global BLOSUM62, gap open −10/extend −1. Statistical CDR1/2 similarity uses unit edit cost, including gaps.'}
(R/'alignment_examples.json').write_text(json.dumps(out,separators=(',',':')))
rows=[]
for k,x in enumerate(curated+[z for a in anchors for z in a['comparisons']]):
    for side in ['a','b']:
        y=x[side];rows.append(f">example_{k}_{side} length={x['length']} distance={x['distance']} id={y['id']} programme={y['programme']}\n{y['sequence_aa']}\n")
(R/'alignment_examples.fasta').write_text(''.join(rows))
print(f"{len(anchors)} length-specific anchor sets; {sum(len(x['comparisons'])for x in anchors)} comparisons; {len(curated)} curated examples",flush=True)
