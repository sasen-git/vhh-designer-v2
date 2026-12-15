"""Evaluate pinned ITsFlexible predictors with explicit sequential/IMGT mapping."""
from pathlib import Path
import json,re,os
os.environ.setdefault('OMP_NUM_THREADS','4')
os.environ.setdefault('MKL_NUM_THREADS','4')
import pandas as pd
import torch
from ITsFlexible import classify

H=Path(__file__).resolve().parent

def main():
    torch.set_num_threads(4)
    cs=json.loads((H/'inputs/run_cases.json').read_text())
    allrows=[]
    for definition,lo,hi in [('loop',107,116),('anchors',105,118)]:
        rows=[]
        for c in cs:
            start=c['imgt_labels'].index(str(lo))+1;end=c['imgt_labels'].index(str(hi))+1
            paths={'reference':H/'inputs/references'/f'{c["id"]}.pdb'}
            paths.update({m:H/'results/normalized'/f'{c["id"]}_{m}.pdb' for m in ['nbforge','boltz','protenix']})
            for model,path in paths.items():
                if not path.exists():continue
                rows.append(dict(id=c['id'],instance=c['instance'],model=model,definition=definition,pdb=str(path),ab_chains='H',chain='H',resi_start=start,resi_end=end,window_sequence=c['sequence'][start-1:end]))
        df=pd.DataFrame(rows);ip=H/f'inputs/itsflexible_{definition}.csv';op=H/f'results/itsflexible_{definition}.csv'
        df.to_csv(ip)
        classify(infile=str(ip),outfile=str(op),predictor=definition,accelerator='cpu')
        result=pd.read_csv(op,index_col=0);assert len(result)==len(df) and result.preds.notna().all()
        allrows.extend(result.to_dict('records'));print(definition,len(result),'evaluated',flush=True)
    (H/'results/flexibility.json').write_text(json.dumps(allrows,indent=2))

if __name__=='__main__':main()
