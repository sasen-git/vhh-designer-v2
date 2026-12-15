"""Freeze template selection and write CDR3-free coordinates for inference."""
from common import *
import gzip,tarfile,gemmi
from Bio import Align
from Bio.SeqUtils import seq1
old=json.loads((PREV/'inputs/cases.json').read_text())['cases'];cases=[c for c in old if c['source']=='experimental_calibration'];meta=pd.read_parquet(OD/'experimental_domains.parquet').set_index('instance');audit=pd.read_csv(PREV/'results/overlap_combined.csv').set_index('id');al=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
for c in cases:c['overlap_tier']=audit.loc[c['id'],'combined_tier'];c['primary']=c['overlap_tier']=='no close hit detected';c['resolution']=float(meta.loc[c['instance'],'resolution'])
def extract(block,c):
 tags=['auth_asym_id','auth_seq_id','pdbx_PDB_ins_code','label_comp_id','label_atom_id','type_symbol','occupancy','Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_model_num'];idx={p:i for i,p in enumerate(c['imgt_labels'])};chain=str(meta.loc[c['instance'],'chain']);out={};occ={}
 for r in block.find('_atom_site.',tags):
  if r[0]!=chain or r[10]!='1'or r[5]in ['H','D']or float(r[6])<=0:continue
  p=r[1]+(''if r[2]in ['.','?']else r[2]);i=idx.get(p)
  if i is None:continue
  aa=seq1(r[3],custom_map={'MSE':'M'});assert aa==c['sequence'][i],(c['instance'],p,aa)
  k=(i,r[4]);v=float(r[6])
  if k not in out or v>occ[k]:out[k]=np.array([float(r[j])for j in [7,8,9]]);occ[k]=v
 assert all((i,'CA')in out for i,p in enumerate(c['imgt_labels'])if region(p)=='CDR3')
 return out
refs={};pdbs={c['instance'].split('-')[0]for c in cases}
with tarfile.open(ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_structures.tar')as tar:
 for m in tar:
  pdb=Path(m.name).name.replace('_sabdab.cif.gz','')
  if pdb not in pdbs:continue
  block=gemmi.cif.read_string(gzip.decompress(tar.extractfile(m).read())).sole_block()
  for c in cases:
   if c['instance'].split('-')[0]==pdb:refs[c['id']]=extract(block,c)
assert len(refs)==43
refdir=D/'references';refdir.mkdir(exist_ok=True)
for cid,a in refs.items():save_atoms(refdir/f'{cid}.npz',a)
rows=[];template_dir=D/'sanitized_templates';template_dir.mkdir(exist_ok=True)
for c in cases:
 candidates=[x for x in cases if x['framework_id']==c['framework_id']and x['sequence']!=c['sequence']]
 def key(x):
  e=-al.score(c['cdr1'],x['cdr1'])-al.score(c['cdr2'],x['cdr2']);length=abs(len(c['cdr1'])-len(x['cdr1']))+abs(len(c['cdr2'])-len(x['cdr2']));known=c['study'].startswith(('pmid:','doi:'))and x['study'].startswith(('pmid:','doi:'));different=known and c['study']!=x['study'];return(e,length,not different,x['resolution'],x['instance'])
 assert candidates,c['instance'];donor=min(candidates,key=key)
 for condition,source in [('own',c),('cross',donor)]:
  sourceidx={p:i for i,p in enumerate(source['imgt_labels'])};a=refs[source['id']];out={};L=len(c['sequence']);tensor=np.zeros((L,4,3),dtype=np.float32);mask=np.zeros((L,4),dtype=bool);mapped=[];mismatches=[]
  for i,p in enumerate(c['imgt_labels']):
   if region(p)=='CDR3'or p not in sourceidx:continue
   j=sourceidx[p]
   if not all((j,n)in a for n in ['N','CA','C']):continue
   mapped.append(i)
   if c['sequence'][i]!=source['sequence'][j]:mismatches.append(p)
   # Only backbone atoms supplied for subsequent grafting; side chains use target identity.
   for name in ['N','CA','C','O']:
    if(j,name)in a:out[i,name]=a[j,name]
   for k,name in enumerate(['N','CA','C','CB']):
    if(j,name)in a and not(name=='CB'and(c['sequence'][i]=='G'or c['sequence'][i]!=source['sequence'][j])):tensor[i,k]=a[j,name];mask[i,k]=True
  assert not any(region(c['imgt_labels'][i])=='CDR3'for i,n in out)
  path=template_dir/f"{c['id']}_{condition}.npz";save_atoms(path,out);np.savez_compressed(template_dir/f"{c['id']}_{condition}_input.npz",coords=tensor,mask=mask)
  outside=[i for i,p in enumerate(c['imgt_labels'])if region(p)!='CDR3'];rows.append({'id':c['id'],'instance':c['instance'],'primary':c['primary'],'overlap_tier':c['overlap_tier'],'framework_id':c['framework_id'],'condition':condition,'donor_id':source['id'],'donor_instance':source['instance'],'donor_study':source['study'],'target_study':c['study'],'same_study_label':source['study']==c['study'],'both_publications_known':source['study'].startswith(('pmid:','doi:'))and c['study'].startswith(('pmid:','doi:')),'cdr1_edits':int(-al.score(c['cdr1'],source['cdr1'])),'cdr2_edits':int(-al.score(c['cdr2'],source['cdr2'])),'target_cdr3_length':len(c['cdr3']),'donor_cdr3_length':len(source['cdr3']),'mapped_outside_residues':len(mapped),'outside_residues':len(outside),'outside_fraction':len(mapped)/len(outside),'outside_identity_mismatches':';'.join(mismatches),'template_file':str(path.relative_to(ROOT)),'template_sha256':sha(path),'model_input_sha256':sha(template_dir/f"{c['id']}_{condition}_input.npz")})
pd.DataFrame(rows).to_csv(R/'template_selection.csv',index=False);(I/'cases.json').write_text(json.dumps({'cases':cases,'selection':'same 43 experimental reference sequences; primary nine screened targets','protocol_sha256':sha(HERE/'PROTOCOL.md')},indent=2));log({'targets':len(cases),'primary':sum(c['primary']for c in cases),'conditions':len(rows),'min_coverage':min(r['outside_fraction']for r in rows)})
