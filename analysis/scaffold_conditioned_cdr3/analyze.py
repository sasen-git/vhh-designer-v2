"""Reference scoring is isolated from inference and template selection."""
from metrics import *
cases=json.loads((I/'cases.json').read_text())['cases'];rows=[];members=[]
for c in cases:
 ref=load_atoms(D/'references'/f"{c['id']}.npz");base={k:c[k]for k in ['id','instance','primary','overlap_tier','framework_id','study']};base['cdr3_length']=len(c['cdr3'])
 for method in ['IgFold','NBB2']:
  conditions=['sequence','own','cross']if method=='IgFold'else['sequence']
  for condition in conditions:
   folder=PD/'igfold'/c['id']if condition=='sequence'and method=='IgFold'else OD/'nbb2'/c['id']if method=='NBB2'else D/'igfold'/c['id']/condition
   if not(folder/'record.json').exists():continue
   record=json.loads((folder/'record.json').read_text())
   if record['status']!='ok':continue
   win=int(record['ranking'][0]);member_scores=[]
   for m in range(4):
    a=read_model(folder/f'model_{m}.pdb',c);s=score(a,ref,c);row={**base,'method':method,'condition':condition,'member':m,'selected':m==win,**s}
    if condition!='sequence':row.update(template_drift(a,load_atoms(D/'sanitized_templates'/f"{c['id']}_{condition}.npz"),c))
    members.append(row);member_scores.append(s['cdr3_rmsd'])
    if m==win:selected=row.copy()
   selected['oracle_best_of_four_rmsd']=min(member_scores);selected['best_member_by_reference']=int(np.argmin(member_scores));rows.append(selected)
pd.DataFrame(rows).to_csv(R/'native_comparison.csv',index=False);pd.DataFrame(members).to_csv(R/'native_members.csv',index=False)
refined=[]
for p in sorted((D/'refined').glob('*/*/record.json')):
 record=json.loads(p.read_text());c=next(c for c in cases if c['id']==record['id']);row={**record,'primary':c['primary'],'cdr3_length':len(c['cdr3'])}
 if record['status']=='ok':
  a=load_atoms(p.parent/'coordinates.npz');ref=load_atoms(D/'references'/f"{c['id']}.npz");row.update(score(a,ref,c))
  row['loop_geometry_checks_pass']=bool(record.get('setup_version')==3 and record['closure_ok']and record['topology_bonds_ok']and not record.get('inverted_chiral_centers',[0]) and not record.get('initial_inverted_centers',[0]) and record.get('severe_heavy_clashes',1)==0)
  row['all_chain_peptides_ok']=bool(record['all_peptide_bond_min_A']>=1.15 and record['all_peptide_bond_max_A']<=1.55)
  row['valid_geometry']=row['loop_geometry_checks_pass']and row['all_chain_peptides_ok']
  row['residual_force_screen_pass']=record['movable_rms_force_kJmol_nm']<=10
  row['refinement_accepted']=row['valid_geometry']and row['residual_force_screen_pass']
  row['peptide_closure_issue']=not record['closure_ok']
  reasons=[]
  if not row['all_chain_peptides_ok']:reasons.append('whole-chain peptide C-N distance outside 1.15-1.55 A')
  if not record['closure_ok']:reasons.append('CDR3/anchor peptide closure')
  if not record['topology_bonds_ok']:reasons.append('disulfide distance')
  if record.get('inverted_chiral_centers')or record.get('initial_inverted_centers'):reasons.append('C-alpha stereochemistry')
  if record.get('severe_heavy_clashes',0):reasons.append('severe nonbonded heavy-atom clash')
  if not row['residual_force_screen_pass']:reasons.append('residual movable-atom RMS force exceeds 10 kJ/mol/nm')
  row['geometry_failure_reasons']='; '.join(reasons)
  graft=read_model(p.parent/'graft.pdb',c);row.update({'graft_'+k:v for k,v in score(graft,ref,c).items()})
 refined.append(row)
if refined:pd.DataFrame(refined).to_csv(R/'refined_comparison.csv',index=False)
df=pd.DataFrame(rows);log(df[df.primary].groupby(['method','condition']).agg(n=('id','size'),median=('cdr3_rmsd','median'),mean=('cdr3_rmsd','mean'),local_shape=('loop_only_fitted_rmsd','median'),accuracy=('correct_class','mean'),under2=('cdr3_rmsd',lambda x:(x<=2).mean())).round(3).to_dict('index'))
