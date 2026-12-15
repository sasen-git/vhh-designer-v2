"""Download public PDB coordinates and authoritative entry metadata for the handoff."""
import concurrent.futures,importlib.util,json,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
SKILL=Path('/Users/sasenefrem/.codex/plugins/cache/openai-curated-remote/life-science-research/1.0.3/skills/rcsb-pdb-skill/scripts/rest_request.py')
spec=importlib.util.spec_from_file_location('rcsb_rest',SKILL);rest=importlib.util.module_from_spec(spec);spec.loader.exec_module(rest)
PDBS=['5IVN','1XFP','2P45','4QGY','8HR2','6JB2','8TNG','7F5G','8V62','9YC3','8EW6','5U65','5FOJ','5TP3','1ZMY','3DWT','9ATO','7R20','9R09','4B50','6U55','5U4L']
def fetch(job):
    pdb,kind=job;directory=HERE/('structures/original'if kind=='cif'else'source_metadata/rcsb');directory.mkdir(parents=True,exist_ok=True);dest=directory/(pdb+('.cif'if kind=='cif'else'.json'))
    if dest.exists():return{'pdb':pdb,'kind':kind,'ok':True,'cached':True,'path':str(dest.relative_to(HERE))}
    request={'base_url':'https://files.rcsb.org/download'if kind=='cif'else'https://data.rcsb.org/rest/v1','path':pdb+'.cif'if kind=='cif'else'core/entry/'+pdb,'response_format':'text'if kind=='cif'else'json','max_depth':1,'save_raw':True,'raw_output_path':str(dest),'timeout_sec':45}
    r=rest.execute(request);out={'pdb':pdb,'kind':kind,'ok':r.get('ok',False),'url':request['base_url']+'/'+request['path'],'path':str(dest.relative_to(HERE))}
    if not out['ok']:out['error']=r.get('error')
    return out
if __name__=='__main__':
    jobs=[(p,k)for p in PDBS for k in ['cif','metadata']];results=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4)as pool:
        for result in pool.map(fetch,jobs):results.append(result);print(result['pdb'],result['kind'],'ok'if result['ok']else result.get('error'),flush=True)
    (HERE/'source_metadata/download_audit.json').write_text(json.dumps(results,indent=2)+'\n')
    if not all(x['ok']for x in results):sys.exit(1)
