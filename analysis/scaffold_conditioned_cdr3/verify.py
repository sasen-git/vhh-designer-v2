"""Independent input, coordinate, metric and output audit. Does not run predictors."""
from common import *
from Bio import Align
from Bio.PDB import PDBParser, Superimposer
from Bio.SeqUtils import seq1
from html.parser import HTMLParser
from urllib.parse import unquote, urlparse

cases=json.loads((I/'cases.json').read_text())['cases'];byid={c['id']:c for c in cases}
templates=pd.read_csv(R/'template_selection.csv');native=pd.read_csv(R/'native_comparison.csv')
checks=[];detail=[]
def check(name,ok,details=None):
 checks.append({'check':name,'passed':bool(ok),'details':details})
 if not ok:raise AssertionError((name,details))
check('frozen target set',len(cases)==43 and sum(c['primary']for c in cases)==9 and len({c['framework_id']for c in cases if c['primary']})==5)
old_cases=json.loads((PREV/'inputs/cases.json').read_text())['cases'];check('same experimental targets and exact IMGT CDR3 sequence boundaries',set(byid)=={c['id']for c in old_cases if c['source']=='experimental_calibration'}and all(''.join(aa for aa,p in zip(c['sequence'],c['imgt_labels'])if region(p)=='CDR3')==c['cdr3']for c in cases))
check('synthetic 9G13 excluded',all('9g13'not in c['instance'].lower()for c in cases))
check('template pairs complete',len(templates)==86 and templates[['id','condition']].drop_duplicates().shape[0]==86)
aligner=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
def donor_key(c,x):
 e=-aligner.score(c['cdr1'],x['cdr1'])-aligner.score(c['cdr2'],x['cdr2']);length=abs(len(c['cdr1'])-len(x['cdr1']))+abs(len(c['cdr2'])-len(x['cdr2']));known=c['study'].startswith(('pmid:','doi:'))and x['study'].startswith(('pmid:','doi:'))
 return(e,length,not(known and c['study']!=x['study']),x['resolution'],x['instance'])
for row in templates.to_dict('records'):
 c=byid[row['id']];donor=byid[row['donor_id']]
 if row['condition']=='cross':
  candidates=[x for x in cases if x['framework_id']==c['framework_id']and x['sequence']!=c['sequence']]
  assert donor['id']==min(candidates,key=lambda x:donor_key(c,x))['id']
 else:assert c['id']==donor['id']
 p=ROOT/row['template_file'];z=np.load(p);inp=p.with_name(p.stem+'_input.npz');t=np.load(inp)
 assert sha(p)==row['template_sha256']and sha(inp)==row['model_input_sha256']
 loop=np.array([region(p)=='CDR3'for p in c['imgt_labels']])
 assert not t['mask'][loop].any()and not t['coords'][loop].any()
 assert all(not loop[int(i)]for i in z['indices'])and np.isfinite(z['xyz']).all()
 assert np.isfinite(t['coords']).all()and not t['coords'][~t['mask']].any()
 # Recheck all provided backbone coordinates against the chosen donor by IMGT.
 ref=load_atoms(D/'references'/f"{donor['id']}.npz");didx={p:i for i,p in enumerate(donor['imgt_labels'])}
 for i,n,x in zip(z['indices'],z['names'],z['xyz']):
  assert np.array_equal(x,ref[didx[c['imgt_labels'][int(i)]],str(n)])
check('all masks, template hashes, donor identities and outside coordinate mappings',True,{'templates':86,'CDR3_input_coordinates':0})
inference=json.loads((R/'inference.json').read_text())['cases'];check('inference completion',len(inference)==87 and all(r['status']=='ok'for r in inference))
parser=PDBParser(QUIET=True);control_diff=0
for rec in inference:
 c=byid[rec['id']];folder=D/'igfold'/c['id']/rec['condition'];assert rec['ranking']==np.argsort(rec['scores']).tolist()
 for m in range(4):
  residues=list(parser.get_structure('p',folder/f'model_{m}.pdb')[0]['H']);assert ''.join(seq1(r.resname)for r in residues)==c['sequence']
  if rec['condition']=='control':
   old=list(parser.get_structure('q',PD/'igfold'/c['id']/f'model_{m}.pdb')[0]['H']);x=np.array([a.coord for r in residues for a in r]);y=np.array([a.coord for r in old for a in r]);control_diff=max(control_diff,float(np.max(np.abs(x-y))))
  elif m==0:assert rec['input_sha256']==sha(D/'sanitized_templates'/f"{c['id']}_{rec['condition']}_input.npz")
check('all inference sequences and native ranks',True,{'new_template_models':344,'control_models':4})
check('sequence-only numerical reproduction',control_diff<.002,{'max_coordinate_component_difference_A':control_diff})
check('masked-coordinate invariance runtime assertion',any(r.get('masked_coordinate_invariance')=='passed'for r in inference))
old=pd.read_csv(PREV/'results/calibration_audited.csv');old['method']=old.model.replace({'NanoBodyBuilder2':'NBB2'})
baseline=native[native.condition.eq('sequence')].merge(old[['id','method','cdr3_rmsd']],on=['id','method'],suffixes=('','_previous'))
diff=float(abs(baseline.cdr3_rmsd-baseline.cdr3_rmsd_previous).max());check('earlier audit RMSD reproduced',len(baseline)==86 and diff<1e-5,{'rows':len(baseline),'max_delta_A':diff})
# A separate Biopython fit verifies the selected-template RMSD calculation.
metric_delta=0
for row in native[native.condition.ne('sequence')].to_dict('records'):
 c=byid[row['id']];ref=load_atoms(D/'references'/f"{c['id']}.npz");p=D/'igfold'/c['id']/row['condition']/f"model_{int(row['member'])}.pdb";res=list(parser.get_structure('m',p)[0]['H'])
 fw=[i for i,pos in enumerate(c['imgt_labels'])if region(pos)=='framework'and(i,'CA')in ref];loop=[i for i,pos in enumerate(c['imgt_labels'])if region(pos)=='CDR3']
 from Bio.PDB.Atom import Atom
 fixed=[Atom('CA',ref[i,'CA'],1,1,' ',' CA ',j,'C')for j,i in enumerate(fw)];sup=Superimposer();sup.set_atoms(fixed,[res[i]['CA']for i in fw]);rot,tr=sup.rotran;error=np.sqrt(np.mean([np.sum((res[i]['CA'].coord@rot+tr-ref[i,'CA'])**2)for i in loop]));metric_delta=max(metric_delta,abs(float(error)-row['cdr3_rmsd']))
check('independent framework-fit RMSD calculation',metric_delta<1e-5,{'selected_template_models':86,'max_delta_A':metric_delta})
if '--inputs-only'in sys.argv:
 (R/'input_verification.json').write_text(json.dumps({'status':'passed','checks':checks},indent=2,allow_nan=False));log({'input_audit':'passed','checks':len(checks)});sys.exit(0)
refined=pd.read_csv(R/'refined_comparison.csv');run=json.loads((R/'refinement_run.json').read_text());records=run['cases']
slots={(r['id'],r['condition'],r['method'],r['mode'],r['extra_bond'])for r in records}
expected={(c['id'],cond,model,mode,extra)for c in cases if c['primary']for cond in ['own','cross']for model in ['IgFold','NBB2']for mode in ['fixed','local']for extra in ([False,True]if c['sequence'].count('C')==4 else [False])}
check('all planned refinement attempts retained',slots==expected and len(records)==88 and len(refined)==88)
max_fixed=0;max_provided=0;completed=0
for rec in records:
 assert rec['setup_version']==3 and byid[rec['id']]['primary']
 if rec['status']!='ok':continue
 completed+=1;c=byid[rec['id']];p=ROOT/rec['folder'];a=load_atoms(p/'coordinates.npz');g=list(parser.get_structure('g',p/'graft.pdb')[0]['H']);loop={i for i,pos in enumerate(c['imgt_labels'])if region(pos)=='CDR3'};outside=set(range(len(c['sequence'])))-loop;bb=['N','CA','C','O'];loopxyz=np.array([g[i][n].coord for i in loop for n in bb]);near={i for i in outside if any(np.min(np.linalg.norm(loopxyz-g[i][n].coord,axis=1))<=6.002 for n in bb)}|{min(loop)-1,max(loop)+1}
 fixed=outside if rec['mode']=='fixed'else outside-near
 drift=max(np.linalg.norm(a[i,n]-g[i][n].coord)for i in fixed for n in bb);max_fixed=max(max_fixed,float(drift));assert drift<.002
 if rec['mode']=='fixed':
  t=load_atoms(D/'sanitized_templates'/f"{c['id']}_{rec['condition']}.npz");td=max(np.linalg.norm(a[k]-x)for k,x in t.items());max_provided=max(max_provided,float(td));assert td<1e-8
 cn=[float(np.linalg.norm(a[i,'C']-a[i+1,'N']))for i in range(len(c['sequence'])-1)];lcn=cn[min(loop)-1:max(loop)+1]
 assert abs(min(cn)-rec['all_peptide_bond_min_A'])<1e-8 and abs(max(cn)-rec['all_peptide_bond_max_A'])<1e-8
 assert rec['closure_ok']==all(1.15<=x<=1.55 for x in lcn)
 inverted=[]
 for i,aa in enumerate(c['sequence']):
  if aa!='G'and np.linalg.det(np.array([a[i,n]-a[i,'CA']for n in ['N','C','CB']]))<=0:inverted.append(i)
 assert inverted==rec['inverted_chiral_centers']
 ss=[np.linalg.norm(a[c['imgt_labels'].index(x),'SG']-a[c['imgt_labels'].index(y),'SG'])for x,y in rec['disulfide_hypothesis']];assert np.allclose(ss,rec['disulfide_distances'],atol=1e-8,rtol=0)
 assert all(np.isfinite(x).all()for x in a.values())
 valid=bool(rec['closure_ok']and rec['topology_bonds_ok']and not inverted and not rec['initial_inverted_centers']and rec['severe_heavy_clashes']==0 and all(1.15<=v<=1.55 for v in cn))
 row=refined[(refined.id==rec['id'])&(refined.condition==rec['condition'])&(refined.method==rec['method'])&(refined['mode']==rec['mode'])&(refined.extra_bond==rec['extra_bond'])].iloc[0];assert bool(row.valid_geometry)==valid
 assert bool(row.refinement_accepted)==(valid and rec['movable_rms_force_kJmol_nm']<=10)
 detail.append({'id':rec['id'],'instance':rec['instance'],'condition':rec['condition'],'method':rec['method'],'mode':rec['mode'],'extra_bond':rec['extra_bond'],'max_fixed_displacement_vs_rounded_graft_A':float(drift),'passed_basic_geometry':valid})
check('independent freezing, full-chain closure, stereochemistry and bond checks',True,{'completed':completed,'max_fixed_displacement_vs_rounded_graft_A':max_fixed,'max_fixed_displacement_vs_exact_template_A':max_provided})
report=json.loads((R/'report_data.json').read_text(),parse_constant=lambda x:(_ for _ in ()).throw(ValueError(x)))
mapping=pd.read_csv(R/'residue_mapping.csv',keep_default_na=False);max_export_delta=0;exports=0
for c in report['cases']:
 ref=load_atoms(D/'references'/f"{c['id']}.npz");center=np.mean([x for(i,name),x in ref.items()if name=='CA'],axis=0)
 for label,file in c['structure_files'].items():
  exports+=1;path=R/file;assert path.exists();st=parser.get_structure('export',path)[0]['H'];mapped=mapping[mapping.file==file];trace={x['position']:np.array(x['xyz'])for x in c['traces'][label]}
  for row in mapped.to_dict('records'):
   residue=st[(' ',int(row['pdb_number']),row['pdb_insertion_code']or' ')];assert seq1(residue.resname,custom_map={'MSE':'M'})==row['amino_acid']
   if 'CA'in residue and row['IMGT']in trace:max_export_delta=max(max_export_delta,float(np.linalg.norm(residue['CA'].coord-center-trace[row['IMGT']])))
check('exported PDB files and IMGT mappings agree with displayed traces',len(report['cases'])==43 and max_export_delta<.002,{'exports':exports,'max_CA_difference_A':max_export_delta})
class Links(HTMLParser):
 def __init__(self):super().__init__();self.links=[];self.ids=[]
 def handle_starttag(self,tag,attrs):
  d=dict(attrs)
  if 'id'in d:self.ids.append(d['id'])
  for a in ['src','href']:
   if a in d:self.links.append(d[a])
html=(R/'report.html').read_text();p=Links();p.feed(html);missing=[]
for link in p.links:
 u=urlparse(link)
 if not u.scheme and u.path and not(R/unquote(u.path)).exists()and u.path!='verification.json':missing.append(link)
check('report links, unique IDs and embedded data',not missing and len(set(p.ids))==len(p.ids)and '__DATA__'not in html,{'missing_links':missing})
result={'status':'passed','checks':checks,'refinement_coordinate_checks':detail,'limitations':['Checks do not establish biochemical folding, energetic stability, global loop sampling, or complete stereochemical quality.','Browser rendering was not performed. JavaScript interactions are checked separately in a simulated DOM.','The protocol was amended during setup and QC. The earlier recorded document hash lacks a byte-identical retained snapshot; see document provenance. Case/input hashes and model records are retained.']}
(R/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False));log({'status':'passed','checks':len(checks),'refinement_records':len(records),'completed_refinements':completed})
