import os,sys,json,re,hashlib,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent;R=HERE/'results';I=HERE/'inputs';D=ROOT/'data_library/derived/scaffold-conditioned-cdr3-v1';PREV=ROOT/'analysis/independent_structure_validation';PD=ROOT/'data_library/derived/independent-structure-validation-v1';OD=ROOT/'data_library/derived/identical-framework-cdr3-v1'
os.environ.setdefault('OPENBLAS_NUM_THREADS','2');os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache/matplotlib'))
import numpy as np,pandas as pd
for p in [R,I,D]:p.mkdir(parents=True,exist_ok=True)
def region(p):
 n=int(re.match(r'\d+',str(p))[0]);return 'CDR1'if 27<=n<=38 else'CDR2'if 56<=n<=65 else'CDR3'if 105<=n<=117 else'framework'
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save_atoms(path,a):
 keys=sorted(a);np.savez_compressed(path,indices=np.array([k[0]for k in keys]),names=np.array([k[1]for k in keys]),xyz=np.array([a[k]for k in keys]))
def load_atoms(path):
 z=np.load(path);return {(int(i),str(n)):x for i,n,x in zip(z['indices'],z['names'],z['xyz'])}
