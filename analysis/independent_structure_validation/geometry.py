"""Compare native model geometries on matched atoms and sequence indexing."""
from common import *
import collections,gzip,tarfile,itertools
import gemmi
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

CASES=json.loads((I/'cases.json').read_text())['cases']
ATOMSET={'N','CA','C','O','CB'}
parser=PDBParser(QUIET=True)

def model_atoms(path,c):
 chain=parser.get_structure('m',path)[0]['H'];res=[r for r in chain if r.id[0]==' ']
 assert ''.join(seq1(r.resname)for r in res)==c['sequence'],(path,'sequence mismatch')
 return {(i,a.name):a.coord.astype(float)for i,r in enumerate(res)for a in r if a.name in ATOMSET and not(a.name=='CB'and c['sequence'][i]=='G')}

def experimental_atoms(c,block,chain):
 tags=['auth_asym_id','label_entity_id','label_seq_id','auth_seq_id','pdbx_PDB_ins_code','label_comp_id','label_atom_id','occupancy','Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_model_num']
 rows=[list(x)for x in block.find('_atom_site.',tags)if x[0]==chain and x[11]=='1'and x[6]in ATOMSET and float(x[7])>0]
 poly={x[0]:re.sub(r'\s+','',gemmi.cif.as_string(x[1]))for x in block.find('_entity_poly.',['entity_id','pdbx_seq_one_letter_code_can'])}
 full=poly.get(rows[0][1],'');offset=full.find(c['sequence']);numbered={p:i for i,p in enumerate(c['imgt_labels'])}
 atoms={};occupancy={}
 for x in rows:
  if offset>=0 and x[2]not in ['.','?']:i=int(x[2])-1-offset
  else:i=numbered.get(x[3]+(''if x[4]in ['.','?']else x[4]),-1)
  if not 0<=i<len(c['sequence']):continue
  aa=seq1(x[5],custom_map={'MSE':'M'});assert aa==c['sequence'][i],(c['instance'],i,aa)
  if x[6]=='CB'and aa=='G':continue
  key=(i,x[6]);occ=float(x[7])
  if key not in atoms or occ>occupancy[key]:atoms[key]=np.array([float(x[j])for j in [8,9,10]]);occupancy[key]=occ
 for i,p in enumerate(c['imgt_labels']):
  if region(p)=='CDR3':assert(i,'CA')in atoms,(c['instance'],'missing CDR3 CA')
 dates=list(block.find_values('_pdbx_audit_revision_history.revision_date'))
 return atoms,{'release_date':min(dates)if dates else '', 'deposition_date':block.find_value('_pdbx_database_status.recvd_initial_deposition_date')or'', 'mapping':'exact entity sequence'if offset>=0 else'author IMGT labels with every observed amino acid verified'}

def fit_rms(a,b,c,d=None):
 # Coordinates indexed by each sequence; align via shared IMGT framework labels.
 d=c if d is None else d
 ix={p:i for i,p in enumerate(c['imgt_labels'])};iy={p:i for i,p in enumerate(d['imgt_labels'])}
 shared=[p for p in ix if p in iy and(ix[p],'CA')in a and(iy[p],'CA')in b]
 fw=[p for p in shared if region(p)=='framework'];loop=[p for p in shared if region(p)=='CDR3']
 assert len(fw)>=60 and len(loop)==len(c['cdr3'])==len(d['cdr3'])
 x=np.array([a[ix[p],'CA']for p in fw]);y=np.array([b[iy[p],'CA']for p in fw]);mx=x.mean(0);my=y.mean(0)
 u,s,vt=np.linalg.svd((x-mx).T@(y-my));z=np.eye(3);z[-1,-1]=np.linalg.det(u@vt);rot=u@z@vt
 rms=lambda ps:float(np.sqrt(np.mean(np.sum(((np.array([a[ix[p],'CA']for p in ps])-mx)@rot+my-np.array([b[iy[p],'CA']for p in ps]))**2,axis=1))))
 return {'cdr3_rmsd':rms(loop),'framework_rmsd':rms(fw),'framework_ca_count':len(fw)}

def geometry(a,c):
 n=len(c['sequence']);labels=c['imgt_labels'];reg=[region(p)for p in labels];ci=[i for i in range(n)if reg[i]=='CDR3'];L=len(ci);mid=[i for j,i in enumerate(ci)if abs(j-(L-1)/2)<=2]
 keys=list(a);xyz=np.array([a[k]for k in keys]);idx=np.array([k[0]for k in keys]);dm=cdist(xyz,xyz);mins=np.full((n,n),np.inf)
 np.minimum.at(mins,(np.repeat(idx,len(idx)),np.tile(idx,len(idx))),dm.ravel())
 fw=[i for i in range(n)if reg[i]=='framework'];near=np.array([min((mins[i,j]for j in fw if abs(i-j)>=4),default=np.inf)for i in mid]);out={}
 for cutoff in [4.,4.5,5.]:
  f=float(np.mean(near<=cutoff));suffix=str(cutoff).replace('.','p');out['mid_fraction_'+suffix]=f;out['class_'+suffix]='contacting'if f>=.5 else'detached'if f==0 else'mixed'
 edges=[]
 for k,i in enumerate(ci):
  zone='first3'if k<3 else'last3'if k>=L-3 else'middle'
  for j in range(n):
   if reg[j]=='CDR3'or abs(i-j)<4 or mins[i,j]>5:continue
   edges.append({'cdr3_index':k,'cdr3_position':labels[i],'cdr3_aa':c['sequence'][i],'other_position':labels[j],'other_aa':c['sequence'][j],'other_region':reg[j],'zone':zone,'distance':float(mins[i,j])})
 ca=np.array([a[i,'CA']for i in ci]);base=(ca[0]+ca[-1])/2
 out.update(reach=float(np.linalg.norm(ca-base,axis=1).max()),contact_threshold_robust=len({out['class_4p0'],out['class_4p5'],out['class_5p0']})==1,edges=edges)
 return out

def fingerprint(g,kind='edge'):
 return {(e['cdr3_position'],e['other_position'])if kind=='edge'else(e['zone'],e['other_position'])if kind=='zone'else e['other_position']for e in g['edges']if e['distance']<=4.5}
def jacc(a,b):return len(a&b)/len(a|b)if a|b else 1.

def main():
 expmeta=pd.read_parquet(OD/'experimental_domains.parquet').set_index('instance');refs={};refmeta={}
 wanted={c['instance'].split('-')[0]:[]for c in CASES if c['source']=='experimental_calibration'}
 for c in CASES:
  if c['source']=='experimental_calibration':wanted[c['instance'].split('-')[0]].append(c)
 with tarfile.open(ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_structures.tar')as tar:
  for member in tar:
   pdb=Path(member.name).name.replace('_sabdab.cif.gz','')
   if pdb not in wanted:continue
   block=gemmi.cif.read_string(gzip.decompress(tar.extractfile(member).read())).sole_block()
   for c in wanted[pdb]:refs[c['id']],refmeta[c['id']]=experimental_atoms(c,block,str(expmeta.loc[c['instance'],'chain']))
 assert len(refs)==43
 selected={};atoms={};rows=[];memberrows=[];cal=[];coordinates={}
 for c in CASES:
  if c['id']in refs:coordinates[c['id']+'_Experimental']=[{'position':p,'aa':aa,'region':region(p),'xyz':refs[c['id']][i,'CA'].tolist()}for i,(p,aa)in enumerate(zip(c['imgt_labels'],c['sequence']))if(i,'CA')in refs[c['id']]]
 for k,c in enumerate(CASES):
  for model,base in [('NanoBodyBuilder2',OD/'nbb2'),('IgFold',D/'igfold')]:
   folder=base/c['id'];record=json.loads((folder/'record.json').read_text());winner=int(record['ranking'][0]);members=[]
   for m in range(4):
    a=model_atoms(folder/f'model_{m}.pdb',c);g=geometry(a,c);members.append(g)
    memberrows.append({'id':c['id'],'model':model,'member':m,'selected':m==winner,**{x:y for x,y in g.items()if x!='edges'}})
    if m==winner:atoms[c['id'],model]=a;selected[c['id'],model]=g
   g=members[winner];votes=collections.Counter(t['class_4p5']for t in members)
   row={key:c.get(key,'')for key in ['id','source','instance','framework_id','study','programme','cdr1','cdr2','cdr3']}
   row.update(model=model,cdr3_length=len(c['cdr3']),chosen_member=winner,ensemble_unanimous=len(votes)==1,ensemble_threshold_robust=all(t['contact_threshold_robust']for t in members),ensemble_reach_range=max(t['reach']for t in members)-min(t['reach']for t in members),**{x:y for x,y in g.items()if x!='edges'});rows.append(row)
   coordinates[c['id']+'_'+model]=[{'position':p,'aa':aa,'region':region(p),'xyz':atoms[c['id'],model][i,'CA'].tolist()}for i,(p,aa)in enumerate(zip(c['imgt_labels'],c['sequence']))]
   if c['id']in refs:
    ref=refs[c['id']];a=atoms[c['id'],model];shared=set(ref)&set(a);a={p:a[p]for p in shared};b={p:ref[p]for p in shared};pred=geometry(a,c);truth=geometry(b,c);ep=fingerprint(pred);et=fingerprint(truth)
    r={'id':c['id'],'instance':c['instance'],'model':model,'framework_id':c['framework_id'],'citation':c['study'],'cdr3_length':len(c['cdr3']),'topology':expmeta.loc[c['instance'],'topology'],'resolution':float(expmeta.loc[c['instance'],'resolution']),**refmeta[c['id']],**fit_rms(a,b,c),'observed_class':truth['class_4p5'],'predicted_class':pred['class_4p5'],'correct_class':truth['class_4p5']==pred['class_4p5'],'ensemble_unanimous':len(votes)==1,'edge_jaccard':jacc(ep,et),'site_jaccard':jacc(fingerprint(pred,'site'),fingerprint(truth,'site')),'edge_recall':len(ep&et)/len(et)if et else np.nan,'edge_precision':len(ep&et)/len(ep)if ep else np.nan,'shared_atom_count':len(shared),'observed_threshold_robust':truth['contact_threshold_robust'],'predicted_threshold_robust':pred['contact_threshold_robust']}
    for cutoff in ['4p0','4p5','5p0']:r['correct_'+cutoff]=truth['class_'+cutoff]==pred['class_'+cutoff]
    cal.append(r)
  if(k+1)%25==0:log(f'Geometry {k+1}/{len(CASES)}')
 comparison=[]
 for c in CASES:
  a=selected[c['id'],'NanoBodyBuilder2'];b=selected[c['id'],'IgFold'];comparison.append({key:c.get(key,'')for key in ['id','source','instance','framework_id','study','cdr1','cdr2','cdr3']}|{'cdr3_length':len(c['cdr3']),**fit_rms(atoms[c['id'],'NanoBodyBuilder2'],atoms[c['id'],'IgFold'],c),'same_class':a['class_4p5']==b['class_4p5'],'nbb2_class':a['class_4p5'],'igfold_class':b['class_4p5'],'edge_jaccard':jacc(fingerprint(a),fingerprint(b)),'site_jaccard':jacc(fingerprint(a,'site'),fingerprint(b,'site'))})
 pairs=[]
 for (fw,L),group in pd.DataFrame(CASES).assign(L=lambda x:x.cdr3.str.len()).groupby(['framework_id','L']):
  for a,b in itertools.combinations(group.to_dict('records'),2):
   if a['source']!=b['source']:continue
   row={'id_a':a['id'],'id_b':b['id'],'framework_id':fw,'length':int(L),'source':a['source'],'cdr1_identical':a['cdr1']==b['cdr1'],'cdr2_identical':a['cdr2']==b['cdr2']}
   for model,name in [('NanoBodyBuilder2','nbb2'),('IgFold','igfold')]:
    x=selected[a['id'],model];y=selected[b['id'],model];row[name+'_rmsd']=fit_rms(atoms[a['id'],model],atoms[b['id'],model],a,b)['cdr3_rmsd'];row[name+'_zone_jaccard']=jacc(fingerprint(x,'zone'),fingerprint(y,'zone'))
   pairs.append(row)
 pd.DataFrame(rows).to_csv(R/'model_geometry.csv',index=False);pd.DataFrame(memberrows).to_csv(R/'ensemble_geometry.csv',index=False);pd.DataFrame(cal).to_csv(R/'calibration.csv',index=False);pd.DataFrame(comparison).to_csv(R/'model_comparison.csv',index=False);pd.DataFrame(pairs).to_csv(R/'matched_pairs.csv',index=False)
 (D/'selected_coordinates.json').write_text(json.dumps(coordinates));(D/'selected_contacts.json').write_text(json.dumps({cid+'_'+model:g['edges']for(cid,model),g in selected.items()}));(R/'geometry_audit.json').write_text(json.dumps({'cases':len(CASES),'experimental_references':len(refs),'model_sequence_verified':len(CASES)*8,'atom_set':sorted(ATOMSET),'glycine_CB':'excluded','calibration_contacts':'exact same observed atom keys for both structures','contact_definition':'minimum atom distance <=4.5 A, sequence separation >=4, CDR3 versus outside','midpoint':'within +/-2 residues; >=half contact framework=contacting; none=detached; otherwise mixed','shape':'CDR3 CA RMSD following Kabsch fit on all shared framework CA; no CDR fit'},indent=2));log('Geometry complete')

if __name__=='__main__':main()
