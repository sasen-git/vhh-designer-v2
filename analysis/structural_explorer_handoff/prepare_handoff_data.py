"""Package traceable aggregate results without copying the raw sequence lake."""
import ast,csv,gzip,hashlib,json,re,shutil,zipfile
from pathlib import Path
import antpack,duckdb,numpy as np,pandas as pd

H=Path(__file__).resolve().parent;ROOT=H.parents[1]
AA='ACDEFGHIKLMNPQRSTVWY'
GROUPS={
 'library_diversity':('Coverage','Descriptive database snapshot; candidate domains, not all validated binders'),
 'hallmark_diversity':('Families and variability','128-panel definitions differ from all observed exact tetrad strings'),
 'cdr3_prediction':('Length prediction','Exploratory held-out-study prediction; ancestry is inferred'),
 'cdr3_support':('Contacts, amino-acid frequencies, residue switches','Use each subanalysis README and its own cohort/correction family'),
 'association_atlas':('Earlier associations and literature','Historical exploratory evidence; consult later controls before promoting a rule'),
 'ancestry_controls':('Earlier ancestry controls','Proxy ancestry controls; not verified donor germlines'),
 'rule_regeneration':('Rule history','Historical comparison, includes legacy/superseded bundles; never activate in the designer'),
 'pattern_discovery':('Earlier pattern discovery','Historical exploratory discovery; later audits take precedence')}

def dump(path,value):
 path.parent.mkdir(parents=True,exist_ok=True)
 path.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')

def schema(path):
 result={}
 try:
  if path.suffix=='.json':
   raw=path.read_text();v=json.loads(raw);result['json_type']=type(v).__name__
   if isinstance(v,dict):result['top_level_keys']=list(v)[:80]
   elif isinstance(v,list):result['records']=len(v);result['record_keys']=list(v[0]) if v and isinstance(v[0],dict)else[]
   try:json.loads(raw,parse_constant=lambda x:(_ for _ in ()).throw(ValueError(x)));result['strict_json']=True
   except ValueError:result['strict_json']=False;result['ingestion_note']='Convert nonfinite numeric tokens to null; never to zero.'
  elif path.name.endswith(('.csv','.csv.gz')):
   op=gzip.open if path.suffix=='.gz'else open
   with op(path,'rt',newline='')as f:
    rd=csv.reader(f);result['columns']=next(rd);result['data_rows']=sum(1 for _ in rd)
 except Exception as e:result['schema_warning']=str(e)
 return result

def sequence_gaps():
 q=pd.read_parquet(ROOT/'data_library/derived/cdr3-support-v1/residue_switches/cohort.parquet')
 raw=np.load(ROOT/'data_library/derived/cdr3-support-v1/residue_switches/raw.npz')['raw']
 target=np.array([AA[int(x)-1]if x else'-'for x in raw[:,54]])
 chosen=[]
 for tetrad,states in [('LERG','AC'),('FQRG','ACT')]:
  for state in states:
   candidates=q[(q.tetrad==tetrad)&(target==state)&q.model_sample].sort_values('sequence_id')
   assert len(candidates),(tetrad,state)
   r=candidates.iloc[0];chosen.append({'id':'sequence_'+tetrad+'55'+state,'sequence_id':r.sequence_id,'tetrad':tetrad,'site55':state,'programme':r.programme,'study':r.study,'cdr1':r.cdr1,'cdr2':r.cdr2,'cdr3':r.cdr3,'cdr3_length':int(r.L),'experimental_structure_available':False,'predicted_structure_available':False,'selection':'Smallest sequence ID among existing selected-state model representatives; illustrative, not a consensus or a population representative.'})
 con=duckdb.connect();con.execute('SET threads=4');con.execute("SET memory_limit='2GB'")
 placeholders=','.join('?'for _ in chosen)
 sql=f"SELECT sequence_aa,hex(sequence_id),source_mask,observation_count,annotation_conflict FROM read_parquet(?) WHERE sequence_id IN ({placeholders})"
 rows=con.execute(sql,[str(ROOT/'data_library/derived/crossdb-v1/sequences.parquet'),*[bytes.fromhex(r['sequence_id'])for r in chosen]]).fetchall()
 lookup={sid.lower():(seq,mask,n,conflict)for seq,sid,mask,n,conflict in rows};annot=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
 from prepare_structure_assets import region
 for r in chosen:
  seq,mask,n,conflict=lookup[r['sequence_id']];dom,labels,_,_=annot.trim_alignment(seq,annot.analyze_seq(seq));assert dom==seq
  m=dict(zip(labels,seq));assert ''.join(m[str(p)]for p in[42,49,50,52])==r['tetrad']and m['55']==r['site55']
  assert ''.join(a for a,l in zip(seq,labels)if region(l)=='CDR3')==r['cdr3']
  r.update(sequence=seq,source_mask=int(mask),source_observation_count=int(n),annotation_conflict=bool(conflict),residues=[{'uid':r['id']+':'+str(i+1),'seq_index':i,'imgt':l,'aa':a,'region':region(l),'observed':False,'tetrad_position':l in['42','49','50','52']}for i,(a,l)in enumerate(zip(seq,labels))])
 dump(H/'data/sequence_only_gaps.json',{'note':'Real observed sequences. No structure coordinates, bond assignment, or folded-state prediction is supplied. No experimental example found in the searched 2026-11-22 SAbDab2 snapshot for these exact family/state combinations.','sequences':chosen})

def bundle_tables():
 registry=[];bundlemap={};out=H/'analysis_bundles';out.mkdir(exist_ok=True)
 for group,(tab,note)in GROUPS.items():
  base=ROOT/'analysis'/group;paths=[]
  for p in base.rglob('*'):
   if not p.is_file()or any(x in p.parts for x in['source_snapshot','__pycache__','visual_qa']):continue
   if p.suffix not in['.json','.csv','.gz','.md','.html','.svg','.py','.cjs','.js']:continue
   if p.suffix=='.gz'and not p.name.endswith('.csv.gz'):continue
   if p.name=='vernier_all_supported_groups.csv.gz':continue
   paths.append(p)
  archive=out/(group+'.zip')
  with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6)as z:
   for p in sorted(paths):
    rel=p.relative_to(ROOT).as_posix();z.write(p,rel)
    if p.suffix in['.json','.csv','.gz','.md']:
     registry.append({'id':rel,'analysis':group,'tab':tab,'source_path':rel,'archive':'analysis_bundles/'+archive.name,'path_in_archive':rel,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'interpretation':note,**schema(p)})
  bundlemap[group]={'file':'analysis_bundles/'+archive.name,'files':len(paths),'bytes':archive.stat().st_size,'sha256':hashlib.sha256(archive.read_bytes()).hexdigest()}
 # The large compressed vernier table is an optional lazy-import pack by itself.
 extra=next((ROOT/'analysis/hallmark_diversity').rglob('vernier_all_supported_groups.csv.gz'),None)
 if extra:
  dest=out/extra.name;shutil.copy2(extra,dest);registry.append({'id':extra.relative_to(ROOT).as_posix(),'analysis':'hallmark_diversity','tab':'Families and variability','source_path':extra.relative_to(ROOT).as_posix(),'archive':None,'direct_file':'analysis_bundles/'+dest.name,'bytes':dest.stat().st_size,'sha256':hashlib.sha256(dest.read_bytes()).hexdigest(),'interpretation':'Optional large compressed table; stream or load on demand.',**schema(extra)})
 # Benchmark outputs are already aggregated; no local weights/predicted coordinates duplicated.
 bench=[]
 for group in['structure_comparison','nanobodybuilder2','graft_compatibility']:
  base=ROOT/'benchmarks'/group
  for name in['README.md','results_summary.json','per_case_results.json']:
   p=base/name
   if p.exists():bench.append(p)
 bpath=out/'structure_benchmarks.zip'
 with zipfile.ZipFile(bpath,'w',zipfile.ZIP_DEFLATED)as z:
  for p in bench:
   rel=p.relative_to(ROOT).as_posix();z.write(p,rel);registry.append({'id':rel,'analysis':'structure_benchmarks','tab':'Prediction benchmarks','source_path':rel,'archive':'analysis_bundles/'+bpath.name,'path_in_archive':rel,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'interpretation':'Small retrospective benchmark; not a calibrated folding or stability score.',**schema(p)})
 bundlemap['structure_benchmarks']={'file':'analysis_bundles/'+bpath.name,'files':len(bench),'bytes':bpath.stat().st_size,'sha256':hashlib.sha256(bpath.read_bytes()).hexdigest()}
 dump(H/'data/dataset_registry.json',{'date':'2026-11-25','scope':'All selected aggregate results, methods, scripts and existing reports in the listed research areas. Raw sequence/assay rows, model weights, full per-fold predictions, downloads and superseded submitted-note source_snapshot files are not duplicated. Registry describes datasets, not independent experiments.','precedence':['residue_switches/README.md for conditional AA switches','controlled/disulfide_followup/README.md for the disulfide/contact audit','controlled/README.md for structural controls','earlier association and rule archives are historical context'],'datasets':registry,'bundles':bundlemap})
 # Immediate artifact data: no network and no archive extraction needed to start.
 core={}
 for key,path in{
  'residue_switches':'analysis/cdr3_support/results/residue_switches/report_data.json',
  'tetrad_site_identity':'analysis/cdr3_support/results/tetrad_site_identity/report_data.json',
  'switch_cohorts':'analysis/cdr3_support/results/residue_switches/cohorts.json',
  'disulfide_cohorts':'analysis/cdr3_support/results/controlled/disulfide_followup/cohort_counts.json',
  'coverage':'analysis/library_diversity/results/inventory.json',
  'benchmark_comparison':'benchmarks/structure_comparison/results_summary.json'}.items():
  p=ROOT/path;core[key]={'source_path':path,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'data':json.loads(p.read_text())}
 dump(H/'data/analysis_core.json',{'schema_version':'1.0','date':'2026-11-25','datasets':core})
 for p in[
  'analysis/cdr3_support/results/residue_switches/README.md','analysis/cdr3_support/results/controlled/README.md',
  'analysis/cdr3_support/results/controlled/disulfide_followup/README.md','analysis/cdr3_support/results/tetrad_site_identity/README.md',
  'analysis/library_diversity/results/README.md','analysis/hallmark_diversity/results/README.md']:
  dst=H/'analysis_readmes'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/p,dst)
 raw=[]
 for rel,role in[
  ('data_library/derived/crossdb-v1/sequences.parquet','Deduplicated domain sequences, source bitmask and stable sequence IDs'),
  ('data_library/derived/crossdb-v1/observation_links.parquet','Source observation links: preserve provenance as one-to-many, not an arbitrary single study'),
  ('data_library/derived/crossdb-v1/input_domain_map.parquet','Mapping from normalized input IDs to complete domain sequence IDs; required for observation-to-domain joins'),
  ('data_library/derived/crossdb-v1/sequence_studies.parquet','Sequence-to-study provenance; shared source copies are not independent studies'),
  ('data_library/derived/crossdb-v1/sequence_assays.parquet','Sequence-to-assay links; distinguish measured from merely annotated assays'),
  ('data_library/derived/crossdb-v1/measured_assay_observations.parquet','Measured assay observations with source metadata'),
  ('data_library/derived/cdr3-support-v1/residue_switches/cohort.parquet','Frozen selected-state analysis cohort and programme assignments'),
  ('data_library/derived/cdr3-support-v1/residue_switches/raw.npz','Numbered residue features; do not treat missing features as amino-acid zeros')]:
  p=ROOT/rel
  row={'path':rel,'exists':p.exists(),'bytes':p.stat().st_size if p.exists()else None,'role':role,'embedded':False}
  if p.exists()and p.suffix=='.parquet':
   row['schema']=[{'name':x[0],'type':x[1]}for x in duckdb.connect().execute('DESCRIBE SELECT * FROM read_parquet(?)',[str(p)]).fetchall()]
  raw.append(row)
 tree=ast.parse((ROOT/'analysis/library_diversity/inventory.py').read_text());order=next(ast.literal_eval(n.value)for n in tree.body if isinstance(n,ast.Assign)and any(isinstance(t,ast.Name)and t.id=='ORDER'for t in n.targets))
 dump(H/'data/local_data_catalog.json',{'root_example':str(ROOT),'note':'Local paths do not grant a hosted artifact filesystem access. Only metadata is included here. Use local read-only adapters with explicit source/study/assay joins if later requested. Never stream the entire sequence lake into a browser.','datasets':raw,'source_mask_bits':[{'bit_index':i,'bit_value':1<<i,'source':s}for i,s in enumerate(order)],'source_mask_provenance':'analysis/library_diversity/inventory.py ORDER','source_catalog_directory':'data_library/catalog','remaining_raw_downloads':'data_library','study_semantics':'programme labels are not necessarily independent donors; exact clone identities are often unavailable.'})
 print('Registered',len(registry),'datasets; bundles',json.dumps(bundlemap,indent=2),flush=True)

if __name__=='__main__':
 sequence_gaps();bundle_tables()
