import os,sys,time,json,hashlib
os.environ.setdefault('OPENBLAS_NUM_THREADS','2');os.environ.setdefault('OMP_NUM_THREADS','2')
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent;R=HERE/'results';D=ROOT/'data_library/derived/identical-framework-cdr3-v1';N=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';S=ROOT/'data_library/derived/cdr3-support-v1/controlled'
for p in [R,D]:p.mkdir(exist_ok=True,parents=True)
sys.path.insert(0,str(ROOT/'analysis/cdr3_neighbourhoods'))
from context_statistics import programme_test,bh
AA='ACDEFGHIKLMNPQRSTVWY';MERGE={'PRJNA1148326':'Wang_Zhang','PRJNA1291406':'Wang_Zhang','PRJNA638614':'Hanke','PRJNA814713':'Hanke'}
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
def split_framework(seq,c1,c2,c3,expected=None):
    """Recover unique annotated FR segments; reject boundary ambiguity."""
    solutions=[];i=seq.find(c1)
    while i>=0:
        j=seq.find(c2,i+len(c1))
        while j>=0:
            k=seq.find(c3,j+len(c2))
            while k>=0:
                parts=(seq[:i],seq[i+len(c1):j],seq[j+len(c2):k],seq[k+len(c3):])
                if all(parts)and(expected is None or ''.join(parts)==expected):
                    solutions.append('|'.join(parts))
                    if len(solutions)>1:return None
                k=seq.find(c3,k+1)
            j=seq.find(c2,j+1)
        i=seq.find(c1,i+1)
    return solutions[0]if len(solutions)==1 else None
def fw_id(key):return hashlib.sha256(key.encode()).hexdigest()
def charge(s):return s.count('K')+s.count('R')-s.count('D')-s.count('E')
def region(n):
    return 'CDR1'if 27<=n<=38 else'CDR2'if 56<=n<=65 else'CDR3'if 105<=n<=117 else'framework'
