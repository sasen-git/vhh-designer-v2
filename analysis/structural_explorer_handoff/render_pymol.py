"""Build actual PyMOL scenes/previews; no predicted or reconstructed atoms."""
import importlib.util,json,sys,time
from pathlib import Path
import pymol
pymol.finish_launching(['pymol','-cq'])
from pymol import cmd
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('vhh_scenes',HERE/'pymol/load_explorer.py');module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
checks=[]
for rec in module.STRUCTURES:
    sid=rec['id'];obj=module.object_name(sid);ann=json.loads((HERE/rec['files']['annotation_json']).read_text());expected_ca=sum(r['ca_observed']for r in ann['residues']);actual_ca=cmd.count_atoms(obj+' and name CA');assert expected_ca==actual_ca,(sid,expected_ca,actual_ca)
    for p in ['42','49','50','52','55','57','66']:
        rr=next((r for r in ann['residues']if r['imgt']==p),None)
        if rr and rr['ca_observed']:
            assert cmd.count_atoms(obj+' and resi '+p+' and name CA')==1
    module.activate(sid);cmd.png(str(HERE/'previews'/f'{sid}.png'),width=900,height=800,dpi=120,ray=1,quiet=1)
    checks.append({'id':sid,'expected_CA':expected_ca,'observed_CA':actual_ca,'png':f'previews/{sid}.png'});print(sid,'rendered',flush=True)
module.activate('5IVN_A');cmd.save(str(HERE/'pymol/VHH_structure_explorer.pse'))
(HERE/'source_metadata/pymol_verification.json').write_text(json.dumps({'passed':True,'version':cmd.get_version(),'cases':checks,'pse':'pymol/VHH_structure_explorer.pse','note':'Actual molecular coordinates rendered with PyMOL; alignment is rigid, no structural remodeling.'},indent=2)+'\n')
cmd.quit()
