"""Verified PDB -> numbered residue map, aligned molecular assets and contact graph."""
import collections,hashlib,itertools,json,re
from pathlib import Path
import antpack,gemmi,numpy as np,pandas as pd
from scipy.spatial.distance import cdist
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
SELECTION=[
 ('5IVN','A','FERG','C55 bridge; high-resolution default'),('1XFP','A','FERG','A55 with alternative CDR1–CDR3 bridge'),
 ('2P45','B','FERG','A55 canonical-bond comparison'),('4QGY','A','FERG','Longer CDR3; insertion-coded C55 partner'),('8HR2','B','FERG','A55 alternative bridge; 21-residue CDR3'),
 ('6JB2','A','FARG','A55 experimental example'),('8TNG','H','FARG','C55 example outside the earlier 3 Å filter'),
 ('7F5G','B','FQRL','T57 experimental example'),('8V62','D','FQRL','S57 example outside the earlier 3 Å filter'),
 ('9YC3','A','FGRG','C55 experimental example'),('8EW6','V','FGRG','C55 alternate; original-file mapping audit'),('5U65','A','FGRG','S55 with alternative CDR1 bridge'),('5FOJ','A','FGRG','A55 experimental example'),
 ('5TP3','A','FERA','C55 experimental example'),('1ZMY','A','FERA','A55 experimental example'),('3DWT','A','FERA','Same-length A55 comparator; incomplete loop warning'),
 ('9ATO','D','FQRG','F55 family context only; not the A/C/T outcome states'),
 ('7R20','B','YQRV','S57 example'),('9R09','C','YQRV','T57 example; same CDR3 length as S57 comparator'),
 ('4B50','A','YQRL','Additional framework-family context'),('6U55','A','FERL','Published short-loop geometry example'),('5U4L','B','FERG','Published longer-loop geometry example')]
PALETTE={'FR1':'#8793A4','FR2':'#8793A4','FR3':'#8793A4','FR4':'#8793A4','CDR1':'#009E8E','CDR2':'#3264D9','CDR3':'#D43B8B','tetrad':'#E87519','disulfide':'#E6BD26','selected':'#111827','antigen':'#C7CDD5'}
AA='ACDEFGHIKLMNPQRSTVWY';AA3=dict(zip(AA,['ALA','CYS','ASP','GLU','PHE','GLY','HIS','ILE','LYS','LEU','MET','ASN','PRO','GLN','ARG','SER','THR','VAL','TRP','TYR']))
def region(label):
 p=int(re.match(r'\d+',label)[0])
 return 'FR1'if p<=26 else'CDR1'if p<=38 else'FR2'if p<=55 else'CDR2'if p<=65 else'FR3'if p<=104 else'CDR3'if p<=117 else'FR4'
def atom_rows(block):
 tags=['label_asym_id','auth_asym_id','label_entity_id','label_seq_id','auth_seq_id','pdbx_PDB_ins_code','label_comp_id','label_atom_id','type_symbol','label_alt_id','occupancy','Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_model_num','B_iso_or_equiv']
 return [dict(zip(tags,list(row)))for row in block.find('_atom_site.',tags)]
def read_case(pdb,chain,expected,purpose,source,ann):
 path=HERE/'structures/original'/f'{pdb}.cif';block=gemmi.cif.read_file(str(path)).sole_block();meta=json.loads((HERE/'source_metadata/rcsb'/f'{pdb}.json').read_text())
 rows=atom_rows(block);poly={r[0]:re.sub(r'\s+','',gemmi.cif.as_string(r[1]))for r in block.find('_entity_poly.',['entity_id','pdbx_seq_one_letter_code_can'])}
 source_chain=chain;chain_interpretation='author_id'
 selected=[r for r in rows if r['auth_asym_id']==chain and r['pdbx_PDB_model_num']=='1'and r['label_seq_id']not in['.','?']and r['type_symbol']not in['H','D']and float(r['occupancy'])>0]
 if not selected:
  selected=[r for r in rows if r['label_asym_id']==source_chain and r['pdbx_PDB_model_num']=='1'and r['label_seq_id']not in['.','?']and r['type_symbol']not in['H','D']and float(r['occupancy'])>0]
  authors=set(r['auth_asym_id']for r in selected);assert len(authors)==1,(pdb,'chain namespace unresolved');chain=next(iter(authors));chain_interpretation='label_id_resolved_by_entity_sequence'
 entities=set(r['label_entity_id']for r in selected);assert len(entities)==1,(pdb,chain,entities)
 full=poly[next(iter(entities))];source_seq=source['VH'];dom,nums,_,_=ann.trim_alignment(source_seq,ann.analyze_seq(source_seq))
 source_match=full.count(dom)==1
 if not source_match:
  result=ann.analyze_seq(full);assert result[1]>=.8,(pdb,'low numbering confidence');dom,nums,_,_=ann.trim_alignment(full,result)
 assert full.count(dom)==1,(pdb,'ambiguous sequence-to-entity mapping');offset=full.index(dom);assert len(dom)==len(nums)
 imgt=dict(zip(nums,dom));tetrad=''.join(imgt.get(str(p),'-')for p in[42,49,50,52]);assert tetrad==expected,(pdb,tetrad,expected)
 residues=[];atoms=[];raw_by_index=collections.defaultdict(list)
 for r in selected:
  idx=int(r['label_seq_id'])-1-offset
  if 0<=idx<len(dom):raw_by_index[idx].append(r)
 for i,(aa,label)in enumerate(zip(dom,nums)):
  rr=raw_by_index[i];alts=collections.Counter()
  for a in rr:
   if a['label_alt_id']not in['.','?','']:alts[a['label_alt_id']]+=float(a['occupancy'])
  alt=sorted(alts,key=lambda a:(-alts[a],a!='A',a))[0]if alts else None
  chosen={}
  for a in rr:
   if a['label_alt_id']not in['.','?','',alt]:continue
   name=a['label_atom_id']
   if name not in chosen or float(a['occupancy'])>float(chosen[name]['occupancy']):chosen[name]=a
  observed_names=set(a['label_comp_id']for a in chosen.values());observed_aas={gemmi.find_tabulated_residue(n).one_letter_code.upper()for n in observed_names}
  assert not observed_aas or observed_aas=={aa},(pdb,chain,label,aa,observed_names,observed_aas)
  first=next(iter(chosen.values()),None);names=list(chosen);item={'uid':f'{pdb}_{chain}:{i+1}','seq_index':i,'viewer_resi':i+1,'imgt':label,'aa':aa,'region':region(label),'tetrad_position':label in['42','49','50','52'],'focus_position':label in['38','42','49','50','52','55','57','66'],
   'label_seq_id':i+1+offset,'label_asym_id':first['label_asym_id']if first else selected[0]['label_asym_id'],'auth_chain':chain,'auth_seq_id':first['auth_seq_id']if first else None,'auth_insertion':first['pdbx_PDB_ins_code']if first and first['pdbx_PDB_ins_code']not in['.','?']else'',
   'observed':bool(chosen),'ca_observed':'CA'in names,'sg_observed':'SG'in names,'backbone_complete':all(n in names for n in['N','CA','C','O']),'selected_altloc':alt,'atom_names':names,'coordinate_resnames':sorted(observed_names),'charge_proxy':1 if aa in'KR'else-1 if aa in'DE'else 0,'histidine_uncertain':aa=='H'}
  for name,a in chosen.items():
   atoms.append({'residue_index':i,'viewer_resi':i+1,'name':name,'element':a['type_symbol'],'resn':a['label_comp_id'],'xyz':[float(a[k])for k in['Cartn_x','Cartn_y','Cartn_z']],'occupancy':float(a['occupancy']),'b_iso':float(a['B_iso_or_equiv'])})
  residues.append(item)
 # Explicit deposited disulfide annotations use label coordinates, never naked author numbers.
 declared=set()
 for row in block.find('_struct_conn.',['conn_type_id','ptnr1_label_asym_id','ptnr1_label_seq_id','ptnr1_label_atom_id','ptnr2_label_asym_id','ptnr2_label_seq_id','ptnr2_label_atom_id']):
  z=list(row)
  if z[0]!='disulf'or z[1]!=selected[0]['label_asym_id']or z[4]!=selected[0]['label_asym_id']or z[2]in['.','?']or z[5]in['.','?']:continue
  pair=tuple(sorted([int(z[2])-1-offset,int(z[5])-1-offset]))
  if all(0<=i<len(dom)for i in pair):declared.add(pair)
 by_res=collections.defaultdict(list)
 for atom in atoms:by_res[atom['residue_index']].append(atom)
 sg={i:next((np.array(a['xyz'])for a in by_res[i]if a['name']=='SG'),None)for i,aa in enumerate(dom)if aa=='C'}
 bonds=[]
 for i,j in itertools.combinations(sg,2):
  dist=float(np.linalg.norm(sg[i]-sg[j]))if sg[i]is not None and sg[j]is not None else None;isdecl=(i,j)in declared;geometry=dist is not None and 1.8<=dist<=2.3
  if not(isdecl or geometry or dist is not None and dist<=2.8):continue
  status='declared_and_geometry_consistent'if isdecl and geometry else'geometry_consistent_only'if geometry else'declared_but_SG_missing'if isdecl and dist is None else'declared_outside_geometry_window'if isdecl else'nearby_sulfurs_not_assigned'
  bonds.append({'a_index':i,'b_index':j,'a_imgt':nums[i],'b_imgt':nums[j],'a_region':region(nums[i]),'b_region':region(nums[j]),'sg_distance':dist,'deposited_annotation':isdecl,'geometry_consistent':geometry,'status':status,'canonical':set([nums[i],nums[j]])=={'23','104'}})
 bond_pairs={tuple(sorted([b['a_index'],b['b_index']]))for b in bonds if b['geometry_consistent']}
 c3=[i for i,l in enumerate(nums)if region(l)=='CDR3'];edges=[];backbone={'N','CA','C','O','OXT'}
 ion={'K':{'NZ'},'R':{'NE','NH1','NH2'},'D':{'OD1','OD2'},'E':{'OE1','OE2'}}
 for ci,i in enumerate(c3):
  own=by_res[i]
  if not own:continue
  for j in range(len(dom)):
   if region(nums[j])=='CDR3'or abs(i-j)<4 or not by_res[j]:continue
   other=by_res[j];dm=cdist([a['xyz']for a in own],[a['xyz']for a in other]);ii,jj=np.unravel_index(dm.argmin(),dm.shape);distance=float(dm[ii,jj])
   if distance>5:continue
   a,b=own[ii],other[jj];qa=residues[i]['charge_proxy'];qb=residues[j]['charge_proxy'];chem='opposite_charge'if qa*qb==-1 else'like_charge'if qa*qb==1 else'histidine_involved'if 'H'in[dom[i],dom[j]]else'one_charged'if qa or qb else'neither_charged'
   ia=[k for k,a in enumerate(own)if a['name']in ion.get(dom[i],set())];ib=[k for k,a in enumerate(other)if a['name']in ion.get(dom[j],set())];ionic=float(dm[np.ix_(ia,ib)].min())if ia and ib else None
   ba=a['name']in backbone;bb=b['name']in backbone
   edges.append({'a_index':i,'b_index':j,'cdr3_index':ci,'cdr3_imgt':nums[i],'other_imgt':nums[j],'cdr3_aa':dom[i],'other_aa':dom[j],'other_region':region(nums[j]),'distance':distance,'a_atom':a['name'],'b_atom':b['name'],'a_xyz':a['xyz'],'b_xyz':b['xyz'],'chemistry':chem,'charged_atom_distance':ionic,'atom_contact_type':'backbone_backbone'if ba and bb else'sidechain_sidechain'if not ba and not bb else'mixed','disulfide_geometry':tuple(sorted([i,j]))in bond_pairs})
 internal={e['cdr3_index']for e in edges if e['distance']<=4.5 and e['other_region']=='FR2'and 3<=e['cdr3_index']<len(c3)-3}
 # Only source-annotated polymer antigen chains are exported; salts are not antigen.
 # The source's antigen types are a set, NOT a list parallel to its chains.
 # Select listed chains, then require polymer label_seq_id in the original file.
 requested=set(str(source.get('antigen_chain','')).split('|'))-{''};antigen=set()
 for candidate in requested:
  direct={r['auth_asym_id']for r in rows if r['auth_asym_id']==candidate and r['label_seq_id']not in['.','?']}
  antigen.update(direct or {r['auth_asym_id']for r in rows if r['label_asym_id']==candidate and r['label_seq_id']not in['.','?']})
 antigen.discard(chain)
 context=[r for r in rows if r['auth_asym_id']in antigen and r['pdbx_PDB_model_num']=='1'and r['label_seq_id']not in['.','?']and r['type_symbol']not in['H','D']and float(r['occupancy'])>0 and r['label_alt_id']in['.','?','A']]
 resolution=meta.get('rcsb_entry_info',{}).get('resolution_combined',[None])[0];id=f'{pdb}_{chain}'
 result={'id':id,'pdb':pdb,'auth_chain':chain,'label_chain':selected[0]['label_asym_id'],'entity_id':selected[0]['label_entity_id'],'title':meta.get('struct',{}).get('title'),'method':meta.get('exptl',[{}])[0].get('method'),'resolution':resolution,'species':source.get('heavy_species'),'antigen_name':source.get('antigen_name'),'antigen_author_chains':sorted(antigen),'primary_citation':meta.get('rcsb_primary_citation',{}),'pdb_url':f'https://www.rcsb.org/structure/{pdb}','original_url':f'https://files.rcsb.org/download/{pdb}.cif','original_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
  'tetrad':tetrad,'purpose':purpose,'site55':imgt.get('55'),'site57':imgt.get('57'),'site66':imgt.get('66'),'sequence':dom,'sequence_sha256':hashlib.sha256(dom.encode()).hexdigest(),'numbering':'IMGT / AntPack '+antpack.__version__,'source_sequence_exact_match':source_match,'source_summary_chain':source_chain,'source_chain_interpretation':chain_interpretation,'sequence_offset_in_entity':offset,'residues':residues,'atoms':atoms,'contacts':edges,'disulfides':bonds,'cdr1':''.join(aa for aa,l in zip(dom,nums)if region(l)=='CDR1'),'cdr2':''.join(aa for aa,l in zip(dom,nums)if region(l)=='CDR2'),'cdr3':''.join(dom[i]for i in c3),'cdr3_length':len(c3),'cdr3_first3_indices':c3[:3],'cdr3_last3_indices':c3[-3:],'cdr3_middle_indices':c3[3:-3],
  'all_loops_ca_complete':all(r['ca_observed']for r in residues if r['region'].startswith('CDR')),'missing_imgt':[r['imgt']for r in residues if not r['observed']],'all_cysteine_SG_observed':all(r['sg_observed']for r in residues if r['aa']=='C'),
  'internal_FR2_contact_residues':len(internal),'internal_FR2_contact_class':'contacting'if len(internal)>=2 else'mixed'if len(internal)==1 else'detached','geometry_label_caveat':'Operational contact proxy, not a proven folded-back/extended state or folding propensity.','context_raw':context,'source_model':'1','experimental':True,'predicted':False,
  'files':{'original_cif':f'structures/original/{pdb}.cif','viewer_pdb':f'structures/aligned/{id}.viewer.pdb','pymol_imgt_pdb':f'structures/aligned/{id}.imgt.pdb','context_pdb':f'structures/aligned/{id}.context.pdb','annotation_json':f'structures/annotations/{id}.json'}}
 result['warnings']=[]
 if resolution is not None and resolution>3:result['warnings'].append('Outside prior ≤3 Å experimental-analysis filter; sidechain detail needs caution.')
 if not result['all_loops_ca_complete']:result['warnings'].append('One or more CDR backbone residues are unresolved; do not draw an invented loop.')
 if not result['all_cysteine_SG_observed']:result['warnings'].append('One or more cysteine SG atoms are absent; disulfide absence cannot be inferred.')
 if not source_match:result['warnings'].append('Fresh deposited sequence differs from SAbDab VH; current deposited domain was independently numbered.')
 if chain_interpretation!='author_id':result['warnings'].append(f'SAbDab chain {source_chain} is the label chain; original author chain is {chain}. Use the provided residue map.')
 if any(b['status']=='declared_outside_geometry_window'for b in bonds):result['warnings'].append('A deposited disulfide has SG geometry outside 1.8–2.3 Å; show its measured distance and uncertainty.')
 if purpose.startswith('F55 family'):result['warnings'].append('F55 is outside the A/C/T states modeled for FQRG55; context only.')
 return result

def align(records):
 ref=records[0];core=lambda r:{x['imgt']:next(np.array(a['xyz'])for a in r['atoms']if a['residue_index']==x['seq_index']and a['name']=='CA')for x in r['residues']if x['region'].startswith('FR')and x['ca_observed']and x['imgt']not in['42','49','50','52','55','66']}
 refcore=core(ref);refca={r['seq_index']:np.array(a['xyz'])for a in ref['atoms']if a['name']=='CA'for r in [ref['residues'][a['residue_index']]]};center=np.mean(list(refcore.values()),axis=0)
 centers={k:np.mean([refca[r['seq_index']]for r in ref['residues']if r['region']==k and r['ca_observed']],axis=0)for k in ['CDR1','CDR2','CDR3']}
 up=np.mean(list(centers.values()),axis=0)-center;up/=np.linalg.norm(up);right=centers['CDR2']-centers['CDR1'];right-=up*(right@up);right/=np.linalg.norm(right);front=np.cross(right,up)
 if (centers['CDR3']-center)@front<0:right=-right;front=-front
 semantic=np.column_stack([right,up,front])
 for r in records:
  cc=core(r);common=sorted(set(cc)&set(refcore));assert len(common)>=40
  P=np.array([cc[k]for k in common]);Q=np.array([refcore[k]for k in common]);pc=P.mean(0);qc=Q.mean(0);u,s,vt=np.linalg.svd((P-pc).T@(Q-qc));rotation=u@vt
  if np.linalg.det(rotation)<0:u[:,-1]*=-1;rotation=u@vt
  rmsd=float(np.sqrt(np.mean(np.sum(((P-pc)@rotation+qc-Q)**2,axis=1))));R=rotation@semantic;t=(qc-pc@rotation-center)@semantic
  assert np.linalg.det(R)>.999
  r['alignment']={'reference':ref['id'],'n_framework_CA':len(common),'framework_CA_rmsd':rmsd,'imgt_positions':common,'rotation_row_vector':R.tolist(),'translation':t.tolist(),'formula':'aligned_xyz = source_xyz @ rotation_row_vector + translation','fit_excludes':'All CDRs plus IMGT42/49/50/52/55/66; no CDR3 alignment'}
  for atom in r['atoms']:atom['xyz']=(np.array(atom['xyz'])@R+t).tolist()
  for edge in r['contacts']:
   for k in ['a_xyz','b_xyz']:edge[k]=(np.array(edge[k])@R+t).tolist()
  for atom in r['context_raw']:
   atom['aligned_xyz']=(np.array([float(atom[k])for k in['Cartn_x','Cartn_y','Cartn_z']])@R+t).tolist()

def pdb_line(serial,name,resn,chain,resi,icode,xyz,occ,b,element):
 atomname=f' {name:<3}'if len(name)<4 and len(element)==1 else f'{name:<4}'
 return f'ATOM  {serial:5d} {atomname} {resn:>3} {chain}{resi:4d}{icode:1}   {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{occ:6.2f}{b:6.2f}          {element:>2}  '
def write_assets(records):
 for p in ['structures/aligned','structures/annotations','data','pymol','previews']: (HERE/p).mkdir(parents=True,exist_ok=True)
 for r in records:
  for mode in ['viewer','imgt']:
   lines=[f"REMARK Derived from {r['pdb']} model 1 author chain {r['auth_chain']}; rigid framework alignment only.",f"REMARK Numbering: {'sequence index + 1; see JSON IMGT map'if mode=='viewer'else'IMGT; insertion codes retained'}. No atoms rebuilt."]
   for i,a in enumerate(r['atoms'],1):
    label=r['residues'][a['residue_index']]['imgt'];match=re.fullmatch(r'(\d+)([A-Z]*)',label);assert match and len(match[2])<=1
    resi=a['viewer_resi']if mode=='viewer'else int(match[1]);icode=''if mode=='viewer'else match[2]
    lines.append(pdb_line(i,a['name'],a['resn'],'V',resi,icode,a['xyz'],a['occupancy'],a['b_iso'],a['element']))
   lines+=['TER','END'];(HERE/f'structures/aligned/{r["id"]}.{mode}.pdb').write_text('\n'.join(lines)+'\n')
  context=r.pop('context_raw');chains=sorted(set(a['auth_asym_id']for a in context));cm={c:'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'[i]for i,c in enumerate(chains)};r['context_chain_map']=cm;lines=[];resmap={}
  for i,a in enumerate(context,1):
   key=(a['auth_asym_id'],a['label_seq_id']);resmap.setdefault(key,len([k for k in resmap if k[0]==key[0]])+1);lines.append(pdb_line(i,a['label_atom_id'],a['label_comp_id'],cm[a['auth_asym_id']],resmap[key],'',a['aligned_xyz'],float(a['occupancy']),float(a['B_iso_or_equiv']),a['type_symbol']))
  (HERE/r['files']['context_pdb']).write_text('\n'.join(lines+['TER','END'])+'\n');r['context_atom_count']=len(context)
  (HERE/r['files']['annotation_json']).write_text(json.dumps(r,separators=(',',':'))+'\n')
  pd.DataFrame([{k:v for k,v in rr.items()if k not in['atom_names','coordinate_resnames']}for rr in r['residues']]).to_csv(HERE/f'structures/annotations/{r["id"]}.residue_map.csv',index=False)
 compact=[{k:v for k,v in r.items()if k not in['atoms','contacts','residues','primary_citation']}for r in records]
 (HERE/'data/structure_manifest.json').write_text(json.dumps({'schema_version':'1.0','date':'2026-11-25','palette':PALETTE,'structures':compact},indent=2)+'\n')
 pd.DataFrame([{k:r[k]for k in['id','pdb','auth_chain','label_chain','tetrad','site55','site57','site66','cdr3_length','method','resolution','all_loops_ca_complete','all_cysteine_SG_observed','purpose']}for r in records]).to_csv(HERE/'data/structure_manifest.csv',index=False)
 # One importable JSON with coordinate strings avoids runtime filesystem/network assumptions.
 embed=[]
 for r in records:embed.append({**r,'viewer_pdb':(HERE/r['files']['viewer_pdb']).read_text(),'context_pdb':(HERE/r['files']['context_pdb']).read_text()})
 (HERE/'data/structure_bootstrap.json').write_text(json.dumps({'schema_version':'1.0','palette':PALETTE,'structures':embed},separators=(',',':'))+'\n')

def main():
 source=pd.read_csv(HERE/'source_metadata/full_sabdab_numbered_inventory.csv').fillna('');ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');records=[];failures=[]
 for pdb,chain,tetrad,purpose in SELECTION:
  row=source[(source.PDB=='pdb_0000'+pdb.lower())&(source.Hchain==chain)].iloc[0].to_dict()
  try:r=read_case(pdb,chain,tetrad,purpose,row,ann);records.append(r);print(r['id'],tetrad,r['site55'],r['site57'],'L'+str(r['cdr3_length']),'missing',r['missing_imgt'],'bonds',[(b['a_imgt'],b['b_imgt'],round(b['sg_distance'],2)if b['sg_distance']else None,b['status'])for b in r['disulfides']],flush=True)
  except Exception as e:failures.append({'pdb':pdb,'chain':chain,'error':repr(e)});print('FAILED',failures[-1],flush=True)
 align(records);write_assets(records);(HERE/'source_metadata/preparation_audit.json').write_text(json.dumps({'accepted':len(records),'failures':failures,'mapping':'Entity polymer sequence + label_seq_id; all observed residue identities checked','altloc':'Per-residue highest summed occupancy; A wins ties; shared atoms retained','model':'1','contact':'Minimum heavy-atom distance ≤5 Å, |sequence index difference|≥4; CDR3-to-non-CDR3 only','disulfide_geometry_A':[1.8,2.3],'original_coordinates_unmodified':True,'geometry_transformation':'Rigid common-framework alignment; no mutations, rebuilding or relaxation'},indent=2)+'\n')

if __name__=='__main__':main()
