"""Reproduce the controlled follow-up from the existing local structural cohort."""
import subprocess,sys
from pathlib import Path
base=Path(__file__).resolve().parent;res=base/'results/controlled';res.mkdir(parents=True,exist_ok=True)
jobs=[('controlled_prepare',[]),('controlled_contacts',[]),('controlled_stems',['prediction']),('controlled_stems',['motifs']),('controlled_maps',[]),('controlled_robustness',[]),('controlled_extensions',[]),('controlled_crosspairs',[]),('controlled_figures',[]),('verify_controlled',[]),('controlled_report',[])]
if __name__=='__main__':
    for script,args in jobs:
        with (res/(script+('_'+args[0]if args else'')+'.log')).open('w')as f:subprocess.run([sys.executable,str(base/(script+'.py')),*args],stdout=f,stderr=subprocess.STDOUT,check=True)
        print('Completed',script,*args,flush=True)
