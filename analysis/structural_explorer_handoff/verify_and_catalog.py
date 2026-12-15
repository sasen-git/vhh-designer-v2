"""Independent molecular-asset checks and human-readable structure inventory."""
import collections,hashlib,json,re,zipfile
from pathlib import Path
import gemmi,numpy as np
from PIL import Image,ImageChops
from scipy.spatial.distance import cdist
H=Path(__file__).resolve().parent

def main():
 manifest=json.loads((H/'data/structure_manifest.json').read_text());checks=[];totals=collections.Counter()
 for entry in manifest['structures']:
  a=json.loads((H/entry['files']['annotation_json']).read_text());res=a['residues'];atoms=a['atoms'];sid=a['id']
  assert len(res)==len(a['sequence'])and ''.join(r['aa']for r in res)==a['sequence']
  assert len({r['uid']for r in res})==len(res)==len({r['imgt']for r in res})
  assert all(r['seq_index']==i and r['viewer_resi']==i+1 for i,r in enumerate(res))
  number={r['imgt']:r for r in res};assert ''.join(number[str(p)]['aa']for p in[42,49,50,52])==a['tetrad']
  for p in[55,57,66]:assert number[str(p)]['aa']==a['site'+str(p)]
  for region,key in [('CDR1','cdr1'),('CDR2','cdr2'),('CDR3','cdr3')]:assert ''.join(r['aa']for r in res if r['region']==region)==a[key]
  assert len(a['cdr3'])==a['cdr3_length'];assert hashlib.sha256(a['sequence'].encode()).hexdigest()==a['sequence_sha256']
  original=H/a['files']['original_cif'];assert hashlib.sha256(original.read_bytes()).hexdigest()==a['original_sha256']
  block=gemmi.cif.read_file(str(original)).sole_block();source=collections.defaultdict(list)
  tags=['label_asym_id','label_seq_id','label_atom_id','Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_model_num','occupancy']
  for row in block.find('_atom_site.',tags):
   z=list(row)
   if z[0]==a['label_chain']and z[1]not in['.','?']and z[6]=='1'and float(z[7])>0:source[(int(z[1]),z[2])].append(np.array([float(v)for v in z[3:6]]))
  R=np.array(a['alignment']['rotation_row_vector']);t=np.array(a['alignment']['translation']);assert np.max(abs(R.T@R-np.eye(3)))<1e-10 and np.linalg.det(R)>0.999999
  byres=collections.defaultdict(list)
  for atom in atoms:
   r=res[atom['residue_index']];back=(np.array(atom['xyz'])-t)@R.T
   assert any(np.linalg.norm(back-xyz)<1e-8 for xyz in source[(r['label_seq_id'],atom['name'])]),(sid,r['imgt'],atom['name'])
   byres[r['seq_index']].append(atom)
  for mode,key in[('viewer','viewer_pdb'),('imgt','pymol_imgt_pdb')]:
   pdb=gemmi.read_structure(str(H/a['files'][key]));parsed={}
   for chain in pdb[0]:
    for rr in chain:
     label=str(rr.seqid.num)+rr.seqid.icode.strip()
     for atom in rr:parsed[(label,atom.name)]=np.array([atom.pos.x,atom.pos.y,atom.pos.z])
   assert len(parsed)==len(atoms),(sid,mode)
   for atom in atoms:
    r=res[atom['residue_index']];label=str(r['viewer_resi'])if mode=='viewer'else r['imgt']
    assert np.max(abs(parsed[(label,atom['name'])]-atom['xyz']))<=0.000501,(sid,mode,label)
  edges={(e['a_index'],e['b_index']):e for e in a['contacts']};expected={}
  for r in res:
   i=r['seq_index']
   if r['region']!='CDR3'or not byres[i]:continue
   for s in res:
    j=s['seq_index']
    if s['region']=='CDR3'or abs(i-j)<4 or not byres[j]:continue
    d=cdist([x['xyz']for x in byres[i]],[x['xyz']for x in byres[j]]).min()
    if d<=5:expected[(i,j)]=float(d)
  assert set(edges)==set(expected),(sid,'contact edge completeness')
  for ij,d in expected.items():
   e=edges[ij];assert abs(e['distance']-d)<1e-9
   assert abs(np.linalg.norm(np.array(e['a_xyz'])-e['b_xyz'])-d)<1e-9
  for bond in a['disulfides']:
   aa=next((x for x in byres[bond['a_index']]if x['name']=='SG'),None);bb=next((x for x in byres[bond['b_index']]if x['name']=='SG'),None)
   if aa and bb:
    d=np.linalg.norm(np.array(aa['xyz'])-bb['xyz']);assert abs(d-bond['sg_distance'])<1e-9
    assert bool(1.8<=d<=2.3)==bond['geometry_consistent']
  image=Image.open(H/'previews'/f'{sid}.png').convert('RGB');diff=ImageChops.difference(image,Image.new('RGB',image.size,'white'));nonwhite=int((np.array(diff).max(axis=2)>20).sum());assert nonwhite>10000,(sid,'blank render')
  checks.append({'id':sid,'atoms':len(atoms),'residues':len(res),'contact_edges':len(edges),'nonwhite_preview_pixels':nonwhite,'original_coordinates_recovered':True,'pdb_rounding_tolerance_A':0.000501})
  totals.update(atoms=len(atoms),residues=len(res),contact_edges=len(edges))
 # Explicit troublesome selections, independently asserted.
 records={r['id']:json.loads((H/r['files']['annotation_json']).read_text())for r in manifest['structures']}
 assert next(r for r in records['5IVN_A']['residues']if r['imgt']=='55')['viewer_resi']==50
 assert any(b['a_imgt']=='55'and b['b_imgt']=='111C'for b in records['4QGY_A']['disulfides'])
 assert any(b['a_imgt']=='55'and b['b_imgt']=='112B'for b in records['9YC3_A']['disulfides'])
 assert {'30','31'}<=set(records['3DWT_A']['missing_imgt'])
 assert records['9R09_J000']['auth_chain']=='J000'and records['9R09_J000']['label_chain']=='C'
 for sid in['1ZMY_A','7R20_B']:assert any(b['status']=='declared_outside_geometry_window'for b in records[sid]['disulfides'])
 registry=json.loads((H/'data/dataset_registry.json').read_text());archives={}
 for d in registry['datasets']:
  if d.get('archive'):
   path=H/d['archive']
   if path not in archives:
    z=zipfile.ZipFile(path);assert z.testzip()is None;archives[path]=z
   payload=archives[path].read(d['path_in_archive'])
  else:payload=(H/d['direct_file']).read_bytes()
  assert hashlib.sha256(payload).hexdigest()==d['sha256'],d['id']
 for z in archives.values():z.close()
 for p in(H/'data').glob('*.json'):json.loads(p.read_text(),parse_constant=lambda v:(_ for _ in()).throw(ValueError(v)))
 result={'passed':True,'date':'2026-11-25','structures':len(checks),'totals':dict(totals),'checks':checks,'dataset_hashes_verified':len(registry['datasets']),'archive_crc_checks':len(archives),'explicit_mapping_edge_cases_passed':True,'scope':'Coordinate identity, mapping, rigid transforms, complete precomputed contact edges, disulfide distances, actual nonblank PyMOL renders, dataset integrity. No claim of testing a future Claude browser artifact or validating biological causality.'}
 (H/'source_metadata/asset_verification.json').write_text(json.dumps(result,indent=2)+'\n')
 catalog=['# Verified experimental structure catalog','', 'All positions below use IMGT. L = the number of residues in the supplied CDR3 definition. These are specific observed molecules, not family consensus structures or matched causal mutants. Original mmCIF coordinates were downloaded from RCSB on 25 November 2026. Only rigid alignment was applied to the derived coordinates.','', '| Structure · author chain | Tetrad | 55 / 57 / 66 | CDR3 L | Method · resolution Å | Extra disulfide / key note |','|---|---|---|---:|---|---|']
 for a in manifest['structures']:
  extra=[f"C{b['a_imgt']}–C{b['b_imgt']} {b['sg_distance']:.3f} Å ({b['status']})"for b in a['disulfides']if not b['canonical']and b['sg_distance']is not None]
  note='; '.join(extra)if extra else'No extra bond assigned by the supplied rules'
  if a['warnings']:note+='; '+' '.join(a['warnings'])
  method='cryo-EM'if a['method']=='ELECTRON MICROSCOPY'else a['method']
  catalog.append(f"| [{a['pdb']} · {a['auth_chain']}]({a['pdb_url']}) | {a['tetrad']} | {a['site55']} / {a['site57']} / {a['site66']} | {a['cdr3_length']} | {method} · {a['resolution']} | {note} |")
 catalog+=['','## Structure-specific provenance and real sequences','', 'Sequences below are complete numbered domain sequences, including amino acids that may lack coordinates. The residue maps distinguish observed, partially observed and missing residues. The viewer PDBs use chain V and sequence-index-plus-one residue IDs; the PyMOL PDBs use true IMGT labels.','']
 for a in manifest['structures']:
  full=records[a['id']];citation=full.get('primary_citation',{});doi=citation.get('pdbx_database_id_PubMed')
  catalog += [f"### {a['id']} — {a['tetrad']}",'',a['title'],'',f"- Original author chain: **{a['auth_chain']}**; label chain: **{a['label_chain']}**; entity: **{a['entity_id']}**.",f"- Species label: {a['species']}; antigen description from source: {a.get('antigen_name') or 'not supplied'}.",f"- Polymer antigen context exported: {a['context_atom_count']:,} atoms; this is not a reconstructed complete biological assembly.",f"- CDR1: `{a['cdr1']}`; CDR2: `{a['cdr2']}`; CDR3: `{a['cdr3']}`.",f"- Unobserved residues: {', '.join(a['missing_imgt']) or 'none'}; all loop CA atoms observed: {a['all_loops_ca_complete']}; all cysteine SG atoms observed: {a['all_cysteine_SG_observed']}.",f"- Framework alignment: {a['alignment']['n_framework_CA']} common CA atoms, RMSD {a['alignment']['framework_CA_rmsd']:.3f} Å to 5IVN_A; no CDR3 alignment.",f"- [Original coordinates]({a['files']['original_cif']}) · [browser coordinates]({a['files']['viewer_pdb']}) · [IMGT coordinates]({a['files']['pymol_imgt_pdb']}) · [full residue/contact annotations]({a['files']['annotation_json']}) · [PyMOL preview](previews/{a['id']}.png).",'', '```text',a['sequence'],'```','']
  if citation.get('title'):catalog += [f"Deposited citation: {citation['title']}."+(f" DOI: https://doi.org/{citation['pdbx_database_id_DOI']}"if citation.get('pdbx_database_id_DOI')else''),'']
 catalog+=['## Explicit gaps','', 'No exact LERG experimental example was found in the searched SAbDab2 snapshot. FQRG has a supplied F55 example, but no selected experimental A55/C55/T55 examples for the states in the residue-switch analysis. Five real observed sequences for these gaps are in `data/sequence_only_gaps.json`; they have no modeled coordinates. Absence in this snapshot is not a claim about every current public or private structure.','', '## Known inspection caveats','', '1XFP is an engineered CDR2 germline-reversion mutant. 2P45 is selenomethionine-engineered. Lower-resolution cryo-EM examples supplement the old ≤3 Å cohort and must not be silently added to old statistical denominators. Missing atoms are not rebuilt. A modeled interatomic distance is not a bond-energy measurement, and a deposited disulfide annotation can disagree with coordinate geometry.']
 (H/'STRUCTURE_CATALOG.md').write_text('\n'.join(catalog)+'\n')
 print(json.dumps({k:v for k,v in result.items()if k!='checks'},indent=2))

if __name__=='__main__':main()
