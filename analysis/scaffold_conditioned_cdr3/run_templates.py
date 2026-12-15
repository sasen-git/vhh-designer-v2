"""Native IgFold inference reads only sanitized, CDR3-free template arrays."""
import os,sys,json,time,hashlib,importlib.metadata,re
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent;R=HERE/'results';D=ROOT/'data_library/derived/scaffold-conditioned-cdr3-v1';PREV=ROOT/'data_library/derived/independent-structure-validation-v1'
os.environ.update(HF_HOME=str(ROOT/'.cache/huggingface'),HF_HUB_OFFLINE='1',OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='2');os.environ['PATH']=str(Path(sys.executable).parent)+os.pathsep+os.environ['PATH']
import numpy as np,torch
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from igfold import IgFoldRunner
from igfold.model.interface import IgFoldInput
from igfold.utils.folding import process_prediction
from igfold.utils.coordinates import place_fourth_atom
torch.set_num_threads(4);torch.set_num_interop_threads(1);torch.manual_seed(2811);np.random.seed(2811)
runner=IgFoldRunner(num_models=4,device='cpu',verbose=False);cases=json.loads((HERE/'inputs/cases.json').read_text())['cases'];cases=sorted(cases,key=lambda c:(not c['primary'],c['instance']));records=[];parser=PDBParser(QUIET=True)
def atoms(path):return np.array([a.coord for r in parser.get_structure('x',path)[0]['H']for a in r])
for ci,c in enumerate(cases):
 E,A=runner.antiberty.embed([c['sequence']],return_attention=True);emb=[x[1:-1].unsqueeze(0)for x in E];att=[x[:,:,1:-1,1:-1].unsqueeze(0)for x in A];loop=torch.tensor([105<=int(re.match(r'\d+',p)[0])<=117 for p in c['imgt_labels']])
 for condition in ['own','cross']+(['control']if ci==0 else[]):
  outdir=D/'igfold'/c['id']/condition;outdir.mkdir(parents=True,exist_ok=True);recpath=outdir/'record.json'
  if recpath.exists()and json.loads(recpath.read_text()).get('status')=='ok':records.append(json.loads(recpath.read_text()));continue
  start=time.time();record={'id':c['id'],'instance':c['instance'],'primary':c['primary'],'condition':condition}
  try:
   if condition=='control':tc=tm=None
   else:
    path=D/'sanitized_templates'/f"{c['id']}_{condition}_input.npz";z=np.load(path);tc=torch.from_numpy(z['coords'].copy());tm=torch.from_numpy(z['mask'].copy());assert not tm[loop].any()and torch.count_nonzero(tc[loop])==0
    # Build virtual/missing CB strictly from that residue's supplied N/CA/C.
    can=tm[:,:3].all(1)&~tm[:,3];idx=torch.where(can)[0]
    if len(idx):tc[idx,3]=place_fourth_atom(tc[idx,2],tc[idx,0],tc[idx,1],torch.tensor(1.522),torch.tensor(1.927),torch.tensor(-2.143));tm[idx,3]=True
    assert torch.isfinite(tc).all();tc=tc.reshape(1,-1,3);tm=tm.reshape(1,-1);record['input_sha256']=hashlib.sha256(path.read_bytes()).hexdigest();record['masked_cdr3_atoms']=int(loop.sum()*4);record['template_residues']=int(tm.reshape(-1,4).all(1).sum())
   scores=[];errors=[]
   with torch.no_grad():
    for k,model in enumerate(runner.models):
     inp=IgFoldInput(embeddings=emb,attentions=att,template_coords=tc.clone()if tc is not None else None,template_mask=tm.clone()if tm is not None else None,return_embeddings=True)
     out=model(inp);out=model.gradient_refine(inp,out);scores.append(float(out.prmsd.quantile(.9)));p=outdir/f'model_{k}.pdb';process_prediction(out,str(p),{'H':c['sequence']},do_refine=False,do_renum=False);errors.append(out.prmsd.detach().cpu().numpy().reshape(-1,4));assert ''.join(seq1(r.resname)for r in parser.get_structure('x',p)[0]['H'])==c['sequence']
     if condition=='control':assert np.max(np.abs(atoms(p)-atoms(PREV/'igfold'/c['id']/f'model_{k}.pdb')))<.002
     if ci==0 and condition=='own'and k==0:
      # Demonstrate that masked coordinates cannot enter clean_input or the network.
      clean=IgFoldInput(embeddings=emb,attentions=att,template_coords=tc.clone(),template_mask=tm.clone());poison=IgFoldInput(embeddings=emb,attentions=att,template_coords=tc.clone(),template_mask=tm.clone());poison.template_coords[~tm]=123456.
      clean=model.clean_input(clean)[0];poison=model.clean_input(poison)[0];assert torch.equal(clean.template_coords,poison.template_coords);assert torch.equal(clean.template_mask,poison.template_mask);record['masked_coordinate_invariance']='passed'
   np.save(outdir/'predicted_rmsd.npy',np.array(errors));record.update(status='ok',ranking=np.argsort(scores).tolist(),scores=scores,seconds=time.time()-start,sequence_verified=True)
  except Exception as e:record.update(status='error',error=repr(e),seconds=time.time()-start)
  recpath.write_text(json.dumps(record,indent=2));records.append(record);(R/'progress.json').write_text(json.dumps({'done':len(records),'total':87,'records':records},indent=2));print(time.strftime('%H:%M:%S'),len(records),'/87',c['instance'],condition,record['status'],flush=True)
(R/'inference.json').write_text(json.dumps({'cases':records,'versions':{n:importlib.metadata.version(n)for n in ['igfold','torch','antiberty','numpy']},'selection':'Native minimum 90th percentile predicted RMSD, no experimental reference supplied','scope':'43 experimental references × own/cross sanitized templates × four members; one no-template numerical reproduction control'},indent=2));print('Completed',len(records),flush=True)
