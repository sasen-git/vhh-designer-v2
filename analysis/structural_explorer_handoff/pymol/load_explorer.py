"""Load portable, actually numbered molecular scenes in desktop PyMOL.

Run this file from PyMOL, or use the local render script to build the .pse session.
"""
import json
from pathlib import Path
from pymol import cmd

BASE=Path(__file__).resolve().parents[1]
MANIFEST=json.loads((BASE/'data/structure_manifest.json').read_text())
STRUCTURES=MANIFEST['structures'];INDEX={r['id']:r for r in STRUCTURES}

def object_name(sid):return 'vhh_'+sid

def activate(sid):
    cmd.set('grid_mode',0);cmd.disable('all');obj=object_name(sid);cmd.enable('case_'+sid);cmd.enable(obj)
    for b in INDEX[sid].get('disulfides',[]):
        name=f"ss_{sid}_{b['a_imgt']}_{b['b_imgt']}"
        if name in cmd.get_names():cmd.enable(name)
    cmd.reset();cmd.zoom(obj,buffer=5);cmd.turn('x',8);cmd.turn('y',-12)

def load_all():
    cmd.reinitialize();cmd.bg_color('white');cmd.set('orthoscopic',1);cmd.set('antialias',2);cmd.set('ray_opaque_background',1)
    cmd.set('cartoon_fancy_helices',1);cmd.set('cartoon_smooth_loops',0);cmd.set('cartoon_side_chain_helper',1);cmd.set('cartoon_flat_sheets',1)
    cmd.set('cartoon_transparency',0);cmd.set('stick_radius',.15);cmd.set('label_color','black');cmd.set('label_outline_color','white');cmd.set('label_size',13);cmd.set('label_font_id',7);cmd.set('dash_width',2);cmd.set('dash_gap',.18)
    cmd.set('max_threads',4)
    for key,color in MANIFEST['palette'].items():cmd.set_color('vhh_'+key,[int(color[i:i+2],16)/255 for i in[1,3,5]])
    for rec in STRUCTURES:
        sid=rec['id'];obj=object_name(sid);ann=json.loads((BASE/rec['files']['annotation_json']).read_text());cmd.load(str(BASE/rec['files']['pymol_imgt_pdb']),obj);cmd.hide('everything',obj);cmd.show('cartoon',obj)
        for region in ['FR1','CDR1','FR2','CDR2','FR3','CDR3','FR4']:
            residues=[r['imgt']for r in ann['residues']if r['region']==region and r['observed']]
            if residues:
                region_selection=obj+' and resi '+'+'.join(residues)
                cmd.color('vhh_'+region,region_selection)
                cmd.set('cartoon_color','vhh_'+region,region_selection)
        tetrad=[r['imgt']for r in ann['residues']if r['tetrad_position']and r['observed']];sel=obj+' and resi '+'+'.join(tetrad)
        cmd.show('sticks',sel);cmd.color('vhh_tetrad',sel+' and elem C')
        focus=['55','57','66'];partners=[]
        for b in ann['disulfides']:
            if not b['canonical']:
                partners.extend([b['a_imgt'],b['b_imgt']])
            if b['sg_distance']is not None:
                name=f"ss_{sid}_{b['a_imgt']}_{b['b_imgt']}";cmd.distance(name,obj+f" and resi {b['a_imgt']} and name SG",obj+f" and resi {b['b_imgt']} and name SG")
                cmd.set('dash_color','vhh_disulfide'if b['geometry_consistent']else'gray60',name);cmd.hide('labels',name)
        highlighted=set(focus+partners)
        for r in ann['residues']:
            if r['imgt']in highlighted and r['observed']:
                selection=obj+' and resi '+r['imgt'];cmd.show('sticks',selection)
                if r['imgt']=='55'or r['imgt']in partners or (rec['tetrad']in ['FQRL','YQRV']and r['imgt']=='57'):
                    cmd.label(selection+' and name CA',repr(r['aa']+r['imgt']))
                    cmd.set('label_position',[3 if r['region']=='CDR3' else -3,1,3],selection+' and name CA')
        cmd.color('vhh_disulfide',obj+' and elem S')
        context=BASE/rec['files']['context_pdb']
        if rec['context_atom_count']:
            ctx='context_'+sid;cmd.load(str(context),ctx);cmd.hide('everything',ctx);cmd.show('cartoon',ctx);cmd.color('vhh_antigen',ctx);cmd.set('cartoon_transparency',.55,ctx)
        cmd.group('case_'+sid,obj+' ss_'+sid+'_* context_'+sid)
        activate(sid);cmd.scene(sid,'store')
    activate('5IVN_A');cmd.set('scene_buttons',1);cmd.set('seq_view',1)

def compare(sid1='5IVN_A',sid2='1XFP_A'):
    cmd.disable('all');cmd.set('grid_mode',1);cmd.set('grid_max',2)
    for slot,sid in enumerate([sid1,sid2],1):
        obj=object_name(sid);cmd.enable('case_'+sid);cmd.enable(obj);cmd.set('grid_slot',slot,obj)
        cmd.set('grid_slot',slot,'case_'+sid)
        for b in INDEX[sid].get('disulfides',[]):
            name=f"ss_{sid}_{b['a_imgt']}_{b['b_imgt']}"
            if name in cmd.get_names():cmd.enable(name);cmd.set('grid_slot',slot,name)
    cmd.reset();cmd.zoom('enabled',buffer=5)

cmd.extend('vhh_view',activate);cmd.extend('vhh_compare',compare)
if __name__ in ['__main__','pymol'] or 'cmd'in globals():load_all()
