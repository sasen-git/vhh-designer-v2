import os,sys,json,time
from pathlib import Path
os.environ.setdefault('OMP_NUM_THREADS','4')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent
OUT=ROOT/'data_library/derived/cdr3-support-v1';OLD=ROOT/'data_library/derived/cdr3-prediction-v1';RESULTS=HERE/'results'
sys.path.insert(0,str(ROOT/'analysis/cdr3_prediction'))
from model import data,weights,evaluate,fit_model,features,metrics
from prepare import AA,HALL,FW,CDR12,POS
def log(s):print(time.strftime('%H:%M:%S'),s,flush=True)
