import os,sys,json,hashlib,re,time
from pathlib import Path
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[2]/'.cache/matplotlib'))
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent;R=HERE/'results';I=HERE/'inputs';D=ROOT/'data_library/derived/independent-structure-validation-v1';OLD=ROOT/'analysis/identical_framework_cdr3/results';OD=ROOT/'data_library/derived/identical-framework-cdr3-v1'
for p in [R,I,D]:p.mkdir(parents=True,exist_ok=True)
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
def region(label):
 n=int(re.match(r'\d+',str(label))[0]);return 'CDR1'if 27<=n<=38 else'CDR2'if 56<=n<=65 else'CDR3'if 105<=n<=117 else'framework'
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb')as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
