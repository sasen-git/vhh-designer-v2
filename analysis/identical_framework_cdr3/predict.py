"""Local, bounded NBB2 ensemble; geometry kept separate from experimental data."""
import os,json,sys,time,hashlib,importlib.metadata
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent;R=HERE/'results';D=ROOT/'data_library/derived/identical-framework-cdr3-v1';OUT=D/'nbb2';OUT.mkdir(exist_ok=True)
os.environ.update(OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='2',HF_HUB_OFFLINE='1');os.environ['PATH']=str(Path(sys.executable).parent)+os.pathsep+os.environ['PATH']
import numpy as np,torch
from ImmuneBuilder import NanoBodyBuilder2
torch.set_num_threads(4);torch.set_num_interop_threads(1);torch.manual_seed(2811);np.random.seed(2811)
payload=json.loads((R/'prediction_inputs.json').read_text());predictor=NanoBodyBuilder2(weights_dir=str(ROOT/'.cache/nanobodybuilder2/weights'),numbering_scheme='imgt');records=[]
for i,c in enumerate(payload['cases']):
    dest=OUT/c['id'];dest.mkdir(exist_ok=True);audit=dest/'record.json'
    if audit.exists():records.append(json.loads(audit.read_text()));continue
    r={'id':c['id'],'source':c['source'],'device':predictor.device};start=time.time()
    try:
        pred=predictor.predict({'H':c['sequence']});numbered=pred.numbered_sequences['H'];seq=''.join(x[1]for x in numbered);assert seq==c['sequence'];r['numbered_labels']=[str(x[0][0])+str(x[0][1]).strip()for x in numbered];r['input_numbering_agrees']=r['numbered_labels']==c['imgt_labels'];r['ranking']=[int(x)for x in pred.ranking]
        for k in range(4):pred.save_single_unrefined(str(dest/f'model_{k}.pdb'),index=k)
        np.save(dest/'error_estimates.npy',pred.error_estimates.mean(0).sqrt().cpu().numpy());r['status']='ok';r['seconds']=time.time()-start
    except Exception as e:r['status']='error';r['error']=repr(e)
    audit.write_text(json.dumps(r,indent=2));records.append(r)
    if (i+1)%10==0 or r['status']!='ok':print(time.strftime('%H:%M:%S'),i+1,'/',len(payload['cases']),r['status'],flush=True)
summary={'cases':records,'input_sha256':hashlib.sha256((R/'prediction_inputs.json').read_bytes()).hexdigest(),'versions':{x:importlib.metadata.version(x)for x in ['ImmuneBuilder','torch','numpy']},'weights':{p.name:hashlib.sha256(p.read_bytes()).hexdigest()for p in (ROOT/'.cache/nanobodybuilder2/weights').glob('nanobody_model_*')},'selection':'lowest native ensemble dispersion, no experimental coordinates supplied','refinement':'none; coarse architecture screen, not a stability score'}
(R/'prediction_run.json').write_text(json.dumps(summary,indent=2));print('Completed',len(records),flush=True)
