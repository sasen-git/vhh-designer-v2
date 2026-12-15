"""Independent predictor on the frozen panel; four native ensemble members retained."""
import os,sys,json,time,hashlib,importlib.metadata
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent;R=HERE/'results';D=ROOT/'data_library/derived/independent-structure-validation-v1/igfold';D.mkdir(parents=True,exist_ok=True)
os.environ.update(HF_HOME=str(ROOT/'.cache/huggingface'),HF_HUB_OFFLINE='1',OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='2');os.environ['PATH']=str(Path(sys.executable).parent)+os.pathsep+os.environ['PATH']
import numpy as np,torch,igfold
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from igfold import IgFoldRunner
from igfold.model.interface import IgFoldInput
from igfold.utils.folding import process_prediction
from igfold.utils.checkpoint import find_weights
torch.set_num_threads(4);torch.set_num_interop_threads(1);torch.manual_seed(2811);np.random.seed(2811)
runner=IgFoldRunner(num_models=4,device='cpu',verbose=False);inputfile=HERE/'inputs/cases.json';cases=json.loads(inputfile.read_text())['cases'];records=[]
for i,c in enumerate(cases):
 folder=D/c['id'];folder.mkdir(exist_ok=True);record=folder/'record.json'
 if record.exists()and json.loads(record.read_text()).get('status')=='ok':records.append(json.loads(record.read_text()));continue
 start=time.time();r={'id':c['id'],'source':c['source'],'instance':c.get('instance','')}
 try:
  E,A=runner.antiberty.embed([c['sequence']],return_attention=True);inp=IgFoldInput(embeddings=[x[1:-1].unsqueeze(0)for x in E],attentions=[x[:,:,1:-1,1:-1].unsqueeze(0)for x in A],template_coords=None,template_mask=None,return_embeddings=True);scores=[];errors=[]
  with torch.no_grad():
   for k,model in enumerate(runner.models):
    out=model(inp);out=model.gradient_refine(inp,out);scores.append(float(out.prmsd.quantile(.9)));path=folder/f'model_{k}.pdb';process_prediction(out,str(path),{'H':c['sequence']},do_refine=False,do_renum=False);errors.append(out.prmsd.detach().cpu().numpy().reshape(-1,4))
    seq=''.join(seq1(x.resname)for x in PDBParser(QUIET=True).get_structure('m',str(path))[0]['H']);assert seq==c['sequence']
  np.save(folder/'predicted_rmsd.npy',np.array(errors));r.update(status='ok',ranking=np.argsort(scores).tolist(),scores=scores,sequence_verified=True,seconds=time.time()-start)
 except Exception as e:r.update(status='error',error=repr(e),seconds=time.time()-start)
 record.write_text(json.dumps(r,indent=2));records.append(r)
 if(i+1)%5==0 or r['status']!='ok':print(time.strftime('%H:%M:%S'),i+1,'/',len(cases),r['status'],round(r['seconds'],2),flush=True)
 (R/'igfold_progress.json').write_text(json.dumps({'completed':len(records),'total':len(cases),'records':records},indent=2))
weights={Path(p).name:hashlib.sha256(Path(p).read_bytes()).hexdigest()for p in find_weights(num_models=4)}
report={'cases':records,'input_sha256':hashlib.sha256(inputfile.read_bytes()).hexdigest(),'versions':{x:importlib.metadata.version(x)for x in ['igfold','antiberty','torch','numpy']},'weights':weights,'device':'cpu','selection':'minimum 90th-percentile native predicted RMSD; experimental reference not provided','refinement':'Native IgFold gradient backbone idealization; no optional Rosetta/OpenMM refinement. Outputs have N,CA,C,O,CB only.','contact_comparison':'Compare N,CA,C,O and nonglycine CB only, identically for both predictors and experiment; do not compare IgFold backbone-only contacts with NBB2 full-sidechain contacts.'}
(R/'igfold_run.json').write_text(json.dumps(report,indent=2));print('COMPLETE',sum(r['status']=='ok'for r in records),'/',len(records),flush=True)
