"""Independent scientific checks; no full-catalogue re-analysis required."""
import json,itertools,subprocess,tempfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from Bio.Align import substitution_matrices
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent;D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=HERE/'results'
rng=np.random.default_rng(20261127);AA=np.array(list('ACDEFGHIKLMNPQRSTVWY'));m=substitution_matrices.load('BLOSUM62');out={}
with tempfile.TemporaryDirectory(prefix='vhh-neighbour-verification-') as temp:
    t=Path(temp);binary=t/'search';subprocess.run(['clang++','-std=c++17','-O2',str(HERE/'neighbours.cpp'),'-o',str(binary)],check=True)
    seq=set()
    for L in [1,2,3,5,8,13]:
        for _ in range(14):
            s=''.join(rng.choice(AA,L));seq.add(s)
            for k in range(min(4,L)):
                z=list(s)
                for j in rng.choice(L,k+1,replace=False):z[j]=str(rng.choice(AA))
                seq.add(''.join(z))
    seq=sorted(seq,key=lambda x:(len(x),x));(t/'nodes.tsv').write_text(''.join(f'{i}\t{s}\n'for i,s in enumerate(seq)))
    for radius in range(1,5):
        subprocess.run([str(binary),str(t/'nodes.tsv'),str(t/'edges.bin'),str(radius),str(D/'blosum62.txt')],check=True,capture_output=True)
        edges=np.fromfile(t/'edges.bin',dtype=[('a','<u4'),('b','<u4'),('d','u1'),('penalty2','<i2')]);actual=set(tuple(map(int,row))for row in edges)
        expected=set()
        for a,b in itertools.combinations(range(len(seq)),2):
            s,u=seq[a],seq[b]
            if len(s)!=len(u):continue
            diff=sum(x!=y for x,y in zip(s,u))
            if 1<=diff<=radius:
                pen=sum(m[x,x]+m[y,y]-2*m[x,y]for x,y in zip(s,u)if x!=y);expected.add((a,b,diff,int(pen)))
        assert actual==expected and len(actual)==len(edges)
        out[f'brute_force_radius_{radius}']={'nodes':len(seq),'edges':len(edges),'exact_match':True,'no_duplicates':True}

# Reconstruct programme means and BH correction independently from CSVs.
x=pd.read_csv(R/'context_associations.csv');g=pd.read_csv(R/'context_by_programme.csv')
for _,r in x.query("relation == 'within'").iterrows():
    z=g[(g.variant==r.variant)&(g.distance==r.distance)&(g.relation=='within')&(g.metric==r.metric)]
    assert np.isclose(z.delta.mean(),r.effect,atol=1e-5)
for variant,z in x.query("relation == 'within'").groupby('variant'):
    assert len(z)==45;assert np.allclose(stats.false_discovery_control(z.p),z.q_within_45)
out['all_context_programme_means_and_45_test_BH_families_verified']=True

# Fixed-effects weighted demeaning + projection must equal an explicit model.
n=500;group=rng.integers(0,12,n);Z=rng.normal(size=(n,3));v=rng.normal(size=n);w=rng.uniform(.1,1,n);y=2*v+Z@np.array([1,-2,3])+rng.normal(size=n)+group/2
sw=np.sqrt(w);dummy=np.eye(12)[group];X=np.column_stack([v,Z,dummy]);direct=np.linalg.lstsq(X*sw[:,None],y*sw,rcond=None)[0][0]
def demean(a):return a-np.bincount(group,weights=w*a)[group]/np.bincount(group,weights=w)[group]
vv=demean(v)*sw;yy=demean(y)*sw;zz=np.column_stack([demean(Z[:,j])*sw for j in range(3)])
u,s,_=np.linalg.svd(zz,full_matrices=False);vv-=u@(u.T@vv);yy-=u@(u.T@yy);assert np.isclose(vv@yy/(vv@vv),direct)
# Lexical orientation must not change no-intercept signed co-change fits.
X=rng.normal(size=(n,6));Y=rng.normal(size=(n,4));flip=rng.choice([-1,1],n)
assert np.allclose(np.linalg.lstsq(X,Y,rcond=None)[0],np.linalg.lstsq(X*flip[:,None],Y*flip[:,None],rcond=None)[0])
out['weighted_fixed_effects_vs_explicit_design_verified']=True;out['signed_models_invariant_to_pair_orientation']=True
out['full_catalogue_verification']=json.loads((R/'full_search_verification.json').read_text())
(R/'verification.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
