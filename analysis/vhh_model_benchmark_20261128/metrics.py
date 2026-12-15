"""Reference-blind structure mapping and explicit VHH structure endpoints."""
from pathlib import Path
import re, json, math
import numpy as np
from scipy.spatial.distance import cdist
from scipy.spatial import cKDTree
from Bio import Align
from Bio.SeqUtils import seq1, seq3
import gemmi

BB={'N','CA','C','O'}
def region(label):
    n=int(re.match(r'\d+',str(label))[0])
    return 'CDR1' if 27<=n<=38 else 'CDR2' if 56<=n<=65 else 'CDR3' if 105<=n<=117 else 'framework'

def load_npz(path):
    a=np.load(path)
    return {(int(i),str(n)):np.array(x,float) for i,n,x in zip(a['indices'],a['names'],a['xyz'])}

def save_npz(path,atoms):
    keys=sorted(atoms);np.savez_compressed(path,indices=[k[0] for k in keys],names=[k[1] for k in keys],xyz=[atoms[k] for k in keys])

def parse_prediction(path,case):
    st=gemmi.read_structure(str(path));choices=[]
    aligner=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-5,open_gap_score=-5,extend_gap_score=-.5)
    for chain in st[0]:
        residues=[r for r in chain if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
        if not residues:continue
        s=''.join(seq1(r.name,custom_map={'MSE':'M'}) for r in residues)
        al=aligner.align(case['sequence'],s)[0]
        mapping={int(j):int(i) for i,j in zip(*al.indices) if i>=0 and j>=0}
        mismatch=[(i,j) for j,i in mapping.items() if case['sequence'][i]!=s[j]]
        choices.append((len(mapping)-10*len(mismatch),chain.name,residues,s,mapping,mismatch))
    if not choices:raise ValueError('No protein chain')
    _,chain,residues,s,mapping,mismatch=max(choices,key=lambda x:x[0])
    if mismatch:raise ValueError(f'Sequence mismatch: {mismatch}')
    atoms={};occupancies={};bfactors={}
    for j,i in mapping.items():
        for a in residues[j]:
            if a.element.name in ['H','D'] or a.occ<=0:continue
            k=(i,a.name)
            if k not in atoms or a.occ>occupancies[k]:
                atoms[k]=np.array([a.pos.x,a.pos.y,a.pos.z]);occupancies[k]=a.occ;bfactors[k]=float(a.b_iso)
    return atoms,dict(chain=chain,predicted_sequence=s,mapped_residues=len(mapping),query_length=len(case['sequence']),exact_sequence=s==case['sequence'],mismatches=0),bfactors

def transform(a,b):
    """Row-vector rigid transform maps a onto b, excluding reflections."""
    a=np.asarray(a);b=np.asarray(b);ac=a.mean(0);bc=b.mean(0)
    u,_,vt=np.linalg.svd((a-ac).T@(b-bc));d=np.eye(3);d[2,2]=np.linalg.det(u@vt)
    rot=u@d@vt;return rot,bc-ac@rot

def rmsd(a,b):return float(np.sqrt(np.mean(np.sum((np.asarray(a)-np.asarray(b))**2,axis=1)))) if len(a) else None

def contact_distances(atoms,case,keys=None):
    keys=sorted(atoms if keys is None else keys)
    h3={i for i,l in enumerate(case['imgt_labels']) if region(l)=='CDR3'}
    a=[k for k in keys if k[0] in h3];b=[k for k in keys if k[0] not in h3]
    out={}
    if not a or not b:return out
    ds=cdist([atoms[k] for k in a],[atoms[k] for k in b])
    ia,ib=np.where(ds<=8.)
    for x,y in zip(ia,ib):
        i,j=a[x][0],b[y][0]
        if abs(i-j)<4:continue
        k=(i,j);d=float(ds[x,y])
        if k not in out or d<out[k]:out[k]=d
    return out

def contact_scores(ref,pred):
    tp=len(ref&pred);fn=len(ref-pred);fp=len(pred-ref)
    return dict(native_contacts=len(ref),predicted_contacts=len(pred),tp=tp,fp=fp,fn=fn,
        precision=tp/(tp+fp) if tp+fp else None,recall=tp/(tp+fn) if tp+fn else None,
        f1=2*tp/(2*tp+fp+fn) if 2*tp+fp+fn else None,jaccard=tp/(tp+fp+fn) if tp+fp+fn else None)

def angle(a,b,c):
    u=a-b;v=c-b;return float(np.degrees(np.arccos(np.clip(np.dot(u,v)/(np.linalg.norm(u)*np.linalg.norm(v)),-1,1))))

def torsion(a,b,c,d):
    b0=-(b-a);b1=c-b;b2=d-c;b1=b1/np.linalg.norm(b1)
    v=b0-np.dot(b0,b1)*b1;w=b2-np.dot(b2,b1)*b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1,v),w),np.dot(v,w))))

def bond_geometry(atoms,i,j):
    if (i,'SG') not in atoms or (j,'SG') not in atoms:return dict(distance=None,angle1=None,angle2=None,chi3=None)
    b,c=atoms[i,'SG'],atoms[j,'SG'];out=dict(distance=float(np.linalg.norm(b-c)),angle1=None,angle2=None,chi3=None)
    if (i,'CB') in atoms:out['angle1']=angle(atoms[i,'CB'],b,c)
    if (j,'CB') in atoms:out['angle2']=angle(b,c,atoms[j,'CB'])
    if (i,'CB') in atoms and (j,'CB') in atoms:out['chi3']=torsion(atoms[i,'CB'],b,c,atoms[j,'CB'])
    return out

def geometry(atoms,case):
    bad=[]
    for i in range(len(case['sequence'])-1):
        if (i,'C') in atoms and (i+1,'N') in atoms:
            d=float(np.linalg.norm(atoms[i,'C']-atoms[i+1,'N']))
            if not 1.15<=d<=1.55:bad.append([i,i+1,d])
    keys=sorted(atoms);tree=cKDTree([atoms[k] for k in keys]);clashes=[]
    for a,b in sorted(tree.query_pairs(1.5)):
        ka,kb=keys[a],keys[b]
        if abs(ka[0]-kb[0])>=2:clashes.append([list(ka),list(kb),float(np.linalg.norm(atoms[ka]-atoms[kb]))])
    h3=[i for i,l in enumerate(case['imgt_labels']) if region(l)=='CDR3']
    missing=[[i,n] for i in h3 for n in sorted(BB) if (i,n) not in atoms]
    return dict(peptide_outliers=bad,peptide_outlier_count=len(bad),severe_clashes=clashes,severe_clash_count=len(clashes),missing_h3_backbone=missing,complete_h3_backbone=not missing)

def score(pred,ref,case):
    common=set(pred)&set(ref);fw=sorted(k for k in common if k[1] in BB and region(case['imgt_labels'][k[0]])=='framework')
    if len(fw)<60:raise ValueError('Insufficient framework fit atoms')
    rot,tr=transform([pred[k] for k in fw],[ref[k] for k in fw]);aligned={k:v@rot+tr for k,v in pred.items()}
    h3=sorted(k for k in common if k[1] in BB and region(case['imgt_labels'][k[0]])=='CDR3')
    ca=[k for k in h3 if k[1]=='CA'];localrot,localtr=transform([pred[k] for k in h3],[ref[k] for k in h3])
    out=dict(framework_rmsd=rmsd([aligned[k] for k in fw],[ref[k] for k in fw]),
        cdr3_backbone_rmsd=rmsd([aligned[k] for k in h3],[ref[k] for k in h3]),
        cdr3_ca_rmsd=rmsd([aligned[k] for k in ca],[ref[k] for k in ca]),
        cdr3_internal_rmsd=rmsd([pred[k]@localrot+localtr for k in h3],[ref[k] for k in h3]),
        common_atoms=len(common),reference_atoms=len(ref),atom_coverage=len(common)/len(ref),h3_backbone_atoms=len(h3),framework_fit_atoms=len(fw))
    rd=contact_distances(ref,case,common);pd=contact_distances(pred,case,common)
    ids=sorted({k[0] for k in ca});ends=set(ids[:3]+ids[-3:]);contacts={}
    for threshold in [4.,4.5,5.]:
        r={p for p,d in rd.items() if d<=threshold};p={p for p,d in pd.items() if d<=threshold}
        scores=contact_scores(r,p)
        for group in ['framework','CDR1','CDR2','ends']:
            keep=lambda x: x[0] in ends if group=='ends' else region(case['imgt_labels'][x[1]])==group
            scores[group]=contact_scores(set(filter(keep,r)),set(filter(keep,p)))
        contacts[str(threshold)]=scores
    out['contacts']=contacts
    out['contact_pairs']=[dict(i=i,j=j,ref_distance=rd.get((i,j)),pred_distance=pd.get((i,j))) for i,j in sorted(set(rd)|set(pd))]
    out['residue_errors']=[dict(index=i,imgt=case['imgt_labels'][i],aa=case['sequence'][i],ca_error=float(np.linalg.norm(aligned[i,'CA']-ref[i,'CA']))) for i in ids]
    cysteines=[i for i,a in enumerate(case['sequence']) if a=='C'];bonds=[]
    for ix,i in enumerate(cysteines):
        for j in cysteines[ix+1:]:
            r=bond_geometry(ref,i,j);p=bond_geometry(pred,i,j)
            canonical={case['imgt_labels'][i],case['imgt_labels'][j]}=={'23','104'}
            native=r['distance'] is not None and r['distance']<=2.5
            predicted=p['distance'] is not None and 1.8<=p['distance']<=2.5
            if native or predicted or canonical:
                bonds.append(dict(i=i,j=j,imgt_i=case['imgt_labels'][i],imgt_j=case['imgt_labels'][j],canonical=canonical,native=native,predicted=predicted,reference=r,prediction=p))
    out['disulfides']=bonds
    out['native_disulfides']=sum(b['native'] for b in bonds)
    out['recovered_disulfides']=sum(b['native'] and b['predicted'] for b in bonds)
    out['nonnative_disulfides']=sum(not b['native'] and b['predicted'] for b in bonds)
    degrees={i:sum(b['native'] and i in [b['i'],b['j']] for b in bonds) for i in cysteines}
    out['ambiguous_reference_disulfides']=any(d>1 for d in degrees.values())
    out['all_reference_cys_sg_observed']=all((i,'SG') in ref for i in cysteines)
    out['quality']=geometry(pred,case)
    return out,aligned

def write_pdb(path,atoms,case,bfactors=None):
    lines=[]
    for n,((i,name),xyz) in enumerate(sorted(atoms.items()),1):
        aa=seq3(case['sequence'][i]).upper();bf=(bfactors or {}).get((i,name),0.)
        atomname=f' {name:<3}' if len(name)<4 else name
        lines.append(f'ATOM  {n:5d} {atomname} {aa:3s} H{i+1:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{1.:6.2f}{bf:6.2f}          {name[0]:>2s}')
    Path(path).write_text('\n'.join(lines)+'\nTER\nEND\n')

def self_test():
    rng=np.random.default_rng(13);a=rng.normal(size=(60,3));q,_=np.linalg.qr(rng.normal(size=(3,3)))
    if np.linalg.det(q)<0:q[:,0]*=-1
    b=a@q+np.array([8.,2.,-5.]);r,t=transform(a,b);assert rmsd(a@r+t,b)<1e-10
    c=contact_scores({(1,5),(1,6)},{(1,5),(2,7)});assert c['f1']==.5 and c['jaccard']==1/3
    assert abs(angle(np.array([1.,0,0]),np.zeros(3),np.array([0.,1,0]))-90)<1e-10
    return dict(rigid_transform=True,contact_set_math=True,angle=True)

if __name__=='__main__':print(json.dumps(self_test()))
