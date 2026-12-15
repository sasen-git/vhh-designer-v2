"""Build a complete offline report; template sources are not browser entry points."""
from metrics import *
import html,shutil
from Bio.PDB import PDBIO
from Bio.SeqUtils import seq3
(R/'structures').mkdir(exist_ok=True);residue_mapping=[]
cases=json.loads((I/'cases.json').read_text())['cases'];native=pd.read_csv(R/'native_comparison.csv').astype(object).fillna('');templates=pd.read_csv(R/'template_selection.csv').astype(object).fillna('');refined=pd.read_csv(R/'refined_comparison.csv').astype(object).fillna('')if(R/'refined_comparison.csv').exists()else pd.DataFrame();summary=json.loads((R/'summary.json').read_text());payload=[]
for c in cases:
 ref=load_atoms(D/'references'/f"{c['id']}.npz");traces={};metrics={};files={};fw=[(i,'CA')for i,p in enumerate(c['imgt_labels'])if region(p)=='framework'and(i,'CA')in ref];center=np.mean([x for(i,name),x in ref.items()if name=='CA'],axis=0)
 def copy_structure(label,source,tag):
  name=c['instance'].replace('pdb_0000','')+'_'+tag+'.pdb';files[label]='structures/'+name
  structure=parser.get_structure('export',source);rr=list(structure[0]['H']);assert len(rr)==len(c['sequence'])
  aa={(i,atom.name):atom.coord.astype(float)for i,residue in enumerate(rr)for atom in residue};keys=[k for k in fw if k in aa];aligned=transform(aa,ref,keys)
  for i,residue in enumerate(rr):
   for atom in residue:atom.coord=aligned[i,atom.name]
  writer=PDBIO();writer.set_structure(structure);writer.save(str(R/'structures'/name))
  for i,residue in enumerate(rr):residue_mapping.append({'file':files[label],'target':c['instance'],'condition':label,'chain':'H','pdb_number':residue.id[1],'pdb_insertion_code':residue.id[2].strip(),'sequence_index_1based':i+1,'IMGT':c['imgt_labels'][i],'amino_acid':c['sequence'][i]})
 def add(label,a,stat):
  keys=[k for k in fw if k in a];aligned=transform(a,ref,keys);traces[label]=[{'position':c['imgt_labels'][i],'aa':c['sequence'][i],'region':region(c['imgt_labels'][i]),'xyz':np.round(aligned[i,'CA']-center,4).tolist()}for i in range(len(c['sequence']))if(i,'CA')in aligned];metrics[label]=stat
 add('Experimental reference',ref,{'note':'Observed structure; may be bound or engineered. The target CDR3 was withheld from every inference/refinement input.'})
 name=c['instance'].replace('pdb_0000','')+'_observed_VHH.pdb';files['Experimental reference']='structures/'+name;lines=['REMARK 950 OBSERVED VHH HEAVY ATOMS ONLY; PARTNERS/WATERS OMITTED.','REMARK 950 RESIDUE NUMBERS ARE TARGET SEQUENCE INDICES; USE IMGT MAPPING.'];serial=0
 for i in sorted({i for i,n in ref}):
  residue_mapping.append({'file':files['Experimental reference'],'target':c['instance'],'condition':'Experimental reference','chain':'H','pdb_number':i+1,'pdb_insertion_code':'','sequence_index_1based':i+1,'IMGT':c['imgt_labels'][i],'amino_acid':c['sequence'][i]})
  for j,atom in sorted(ref):
   if j!=i:continue
   serial+=1;x,y,z=ref[i,atom];element='SE'if atom=='SE'else atom[0];resname='MSE'if(i,'SE')in ref else seq3(c['sequence'][i]).upper();lines.append(f'ATOM  {serial:5d} {atom:>4s} {resname:3s} H{i+1:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}          {element:>2s}  ')
 (R/'structures'/name).write_text('\n'.join(lines+['TER','END'])+'\n')
 for row in native[native.id==c['id']].to_dict('records'):
  label=row['method']+' · '+{'sequence':'sequence only','own':'actual surroundings','cross':'matched VHH'}[row['condition']];folder=PD/'igfold'/c['id']if row['method']=='IgFold'and row['condition']=='sequence'else OD/'nbb2'/c['id']if row['method']=='NBB2'else D/'igfold'/c['id']/row['condition'];p=folder/f"model_{int(row['member'])}.pdb";a=read_model(p,c);add(label,a,row);copy_structure(label,p,row['method']+'_'+row['condition'])
 if len(refined):
  for row in refined[(refined.id==c['id'])&refined.status.eq('ok')&refined.setup_version.eq(3)].to_dict('records'):
   label=row['method']+' · '+('actual'if row['condition']=='own'else'matched')+' · '+row['mode']+' · '+('extra bond'if row['extra_bond']else'canonical bond');a=load_atoms(ROOT/row['folder']/'coordinates.npz');add(label,a,row);copy_structure(label,ROOT/row['folder']/'refined.pdb',row['method']+'_'+row['condition']+'_'+row['mode']+('_extra'if row['extra_bond']else'_canonical'))
 payload.append({**c,'traces':traces,'metrics':metrics,'structure_files':files,'templates':templates[templates.id==c['id']].to_dict('records')})
data={'cases':payload,'summary':summary};encoded=json.dumps(data,separators=(',',':'),allow_nan=False).replace('</','<\\/');(R/'report_data.json').write_text(json.dumps(data,separators=(',',':'),allow_nan=False));template=(HERE/'report_template.html.in').read_text()
rows=''
for group in summary.get('refinement',[]):
 if group['extra_bond']:continue
 med='—'if group['valid_median_rmsd']is None else f"{group['valid_median_rmsd']:.2f} Å";rows+=f"<tr><td>{group['method']}</td><td>{'Actual'if group['condition']=='own'else'Matched VHH'}</td><td>{group['mode']}</td><td>{group['accepted_n']}/{group['attempted']}</td><td>{med}</td><td>{group['under2_and_valid_n']}/{group['attempted']}</td></tr>"
extra=summary.get('extra_bond_pairs',{});extra_note=f"Only {extra.get('both_accepted_pairs',0)} of {extra.get('pairs',0)} matched bond comparisons pass the quality screens in both settings, spanning {extra.get('targets_with_both_accepted',0)} unique target. This is insufficient replication for a general estimate of the extra bond's effect."
outcome=summary.get('refinement_outcomes',{});refinement_note=f"{outcome.get('primary_accepted',0)} of {outcome.get('primary_attempts',0)} primary refinements pass all quality screens. The accepted outputs recover {len(outcome.get('accepted_under2_unique_targets',[]))} unique targets within 2 Å, including {len(outcome.get('new_under2_targets_vs_either_native_baseline',[]))} additional targets beyond either sequence-only baseline. Failed runs limit this reconstruction workflow; they are not evidence that biological scaffold context is irrelevant."
for key,value in {'__DATA__':encoded,'__REFINEMENT_ROWS__':rows,'__REFINEMENT_COUNT__':str(summary.get('refinement_rows',0)),'__EXTRA_NOTE__':extra_note,'__REFINEMENT_NOTE__':refinement_note}.items():template=template.replace(key,value)
if summary.get('refinement_rows',0)<88:
 template=template.replace('<main>','<main><div class="callout warning"><strong>Work in progress.</strong> Template predictions are complete. This preview evaluates '+str(summary.get('refinement_rows',0))+' of 88 planned physical refinements; final quality checks and interpretation are pending.</div>',1)
(R/'report.html').write_text(template);pd.DataFrame(residue_mapping).to_csv(R/'residue_mapping.csv',index=False);log('Built complete offline report')
