from common import *
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
ATOMSET={'N','CA','C','O','CB'};parser=PDBParser(QUIET=True)
def read_model(path,c):
 res=[r for r in parser.get_structure('x',path)[0]['H']if r.id[0]==' '];assert ''.join(seq1(r.resname)for r in res)==c['sequence'];return {(i,a.name):a.coord.astype(float)for i,r in enumerate(res)for a in r if a.name in ATOMSET and not(a.name=='CB'and c['sequence'][i]=='G')}
def transform(a,b,keys):
 x=np.array([a[k]for k in keys]);y=np.array([b[k]for k in keys]);mx=x.mean(0);my=y.mean(0);u,s,v=np.linalg.svd((x-mx).T@(y-my));rot=u@np.diag([1,1,np.linalg.det(u@v)])@v;return{p:(x-mx)@rot+my for p,x in a.items()}
def errors(a,b,c):
 common=set(a)&set(b);fw=[(i,'CA')for i,p in enumerate(c['imgt_labels'])if region(p)=='framework'and(i,'CA')in common];loop=[(i,'CA')for i,p in enumerate(c['imgt_labels'])if region(p)=='CDR3'];assert len(fw)>60 and all(k in common for k in loop);aligned=transform(a,b,fw);rms=lambda keys:float(np.sqrt(np.mean([np.sum((aligned[k]-b[k])**2)for k in keys])))
 local=transform(a,b,loop);return {'cdr3_rmsd':rms(loop),'framework_rmsd':rms(fw),'loop_only_fitted_rmsd':float(np.sqrt(np.mean([np.sum((local[k]-b[k])**2)for k in loop]))),'cdr1_rmsd':rms([(i,'CA')for i,p in enumerate(c['imgt_labels'])if region(p)=='CDR1'and(i,'CA')in common]),'cdr2_rmsd':rms([(i,'CA')for i,p in enumerate(c['imgt_labels'])if region(p)=='CDR2'and(i,'CA')in common])}
def contact(a,c):
 valid={(i,n):x for(i,n),x in a.items()if n in ATOMSET and not(n=='CB'and c['sequence'][i]=='G')};keys=list(valid);ix=np.array([k[0]for k in keys]);xyz=np.array([valid[k]for k in keys]);dm=cdist(xyz,xyz);L=len(c['sequence']);mins=np.full((L,L),np.inf);np.minimum.at(mins,(np.repeat(ix,len(ix)),np.tile(ix,len(ix))),dm.ravel());regions=[region(p)for p in c['imgt_labels']];loop=[i for i,r in enumerate(regions)if r=='CDR3'];out=[i for i,r in enumerate(regions)if r!='CDR3'];mid=[i for j,i in enumerate(loop)if abs(j-(len(loop)-1)/2)<=2];edges={(c['imgt_labels'][i],c['imgt_labels'][j])for i in loop for j in out if abs(i-j)>=4 and mins[i,j]<=4.5};midf=np.mean([any(mins[i,j]<=4.5 for j in out if regions[j]=='framework'and abs(i-j)>=4)for i in mid]);return edges,('contacting'if midf>=.5 else'detached'if midf==0 else'mixed')
def score(a,b,c):
 allowed={(i,n)for(i,n)in a.keys()&b.keys()if n in ATOMSET and not(n=='CB'and c['sequence'][i]=='G')};aa={k:a[k]for k in allowed};bb={k:b[k]for k in allowed};ea,ca=contact(aa,c);eb,cb=contact(bb,c);return errors(aa,bb,c)|{'edge_jaccard':len(ea&eb)/len(ea|eb)if ea|eb else 1.,'predicted_class':ca,'observed_class':cb,'correct_class':ca==cb,'shared_atoms':len(allowed)}
def template_drift(a,t,c):
 shared=set(a)&set(t);fw=[(i,'CA')for i,p in enumerate(c['imgt_labels'])if region(p)=='framework'and(i,'CA')in shared];aligned=transform(a,t,fw);keys=[k for k in shared if k[1]=='CA'];d=np.array([np.linalg.norm(aligned[k]-t[k])for k in keys]);return {'outside_ca_template_rmsd':float(np.sqrt(np.mean(d*d))),'outside_ca_template_max':float(d.max())}
