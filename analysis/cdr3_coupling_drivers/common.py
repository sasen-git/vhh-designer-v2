import os,sys,time
os.environ.setdefault('OPENBLAS_NUM_THREADS','2');os.environ.setdefault('OMP_NUM_THREADS','2')
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent;R=HERE/'results';D=ROOT/'data_library/derived/cdr3-coupling-drivers-v1';N=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';S=ROOT/'data_library/derived/cdr3-support-v1/controlled'
for p in [R,D]:p.mkdir(exist_ok=True,parents=True)
sys.path.insert(0,str(ROOT/'analysis/cdr3_neighbourhoods'))
from context_statistics import programme_test,bh,summarise
AA='ACDEFGHIKLMNPQRSTVWY';POS=np.array(list(range(27,39))+list(range(56,66)));FW=np.array(list(range(1,27))+list(range(39,56))+list(range(66,105))+list(range(118,129)))-1
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
def codes(frame,columns):return pd.MultiIndex.from_frame(frame[columns].fillna('unknown').astype(str)).factorize()[0]
def demean(x,g,w):
    den=np.bincount(g,weights=w)
    if x.ndim==1:return x-np.bincount(g,weights=x*w)[g]/den[g]
    return np.column_stack([demean(x[:,i],g,w)for i in range(x.shape[1])])
def fit(x,y,g,w):
    x=np.asarray(x,float);y=np.asarray(y,float);xd=demean(x,g,w);yd=demean(y,g,w);sw=np.sqrt(w);X=xd*sw[:,None];Y=yd*sw[:,None]if yd.ndim==2 else yd*sw
    return np.linalg.lstsq(X,Y,rcond=None)[0],X
def zone(index,L):
    if index<3:return 'N'+str(index+1)
    if index>=L-3:return 'C'+str(L-index)
    t=(index-3+.5)/(L-6)
    return 'inner N'if t<1/3 else'inner C'if t>=2/3 else'middle'
