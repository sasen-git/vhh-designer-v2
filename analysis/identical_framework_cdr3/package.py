"""Static report checks, provenance manifest, and portable report bundle."""
from common import *
import ast,re,subprocess,tempfile,zipfile
from html.parser import HTMLParser
import pyarrow.parquet as pq
from urllib.parse import urlparse,unquote
class Inspect(HTMLParser):
 def __init__(self):super().__init__();self.ids=[];self.links=[]
 def handle_starttag(self,tag,attrs):
  a=dict(attrs)
  if 'id'in a:self.ids.append(a['id'])
  for key in ['href','src']:
   if key in a:self.links.append(a[key])

def digest(p):
 h=hashlib.sha256()
 with p.open('rb')as f:
  for block in iter(lambda:f.read(2**20),b''):h.update(block)
 return h.hexdigest()
manifest={'analysis':'Identical-framework CDR1/CDR2 hierarchy and CDR3 consistency','date':'2026-11-28','root':str(ROOT),'derived_folder':str(D),'code':{},'results':{},'large_derived_files':[],'upstream_inputs':['data_library/derived/crossdb-v1/sequences.parquet','data_library/derived/crossdb-v1/frameworks.parquet','data_library/derived/crossdb-v1/sequence_studies.parquet','data_library/derived/hallmark-v1/annotations/*.parquet','data_library/derived/cdr3-neighbourhoods-v1/domains.parquet','data_library/derived/cdr3-neighbourhoods-v1/raw.npz','data_library/derived/cdr3-neighbourhoods-v1/panel_components_r1.npy','data_library/derived/cdr3-support-v1/controlled/domains.parquet','data_library/derived/cdr3-support-v1/experimental_structures.jsonl'],'large_file_integrity':'Parquet row counts and sizes recorded; large input/derived files not rehashed. Model input/weight hashes are in prediction_run.json.','browser_verification':'Static checks and figure inspection only; local browser navigation denied by policy and alternate routes prohibited.'}
(R/'manifest.json').write_text(json.dumps(manifest,indent=2))
text=(R/'report.html').read_text();parser=Inspect();parser.feed(text)
assert len(parser.ids)==len(set(parser.ids)),'Duplicate HTML IDs'
data_text=re.search(r'<script id="embedded-data" type="application/json">(.*?)</script>',text,re.S).group(1)
data=json.loads(data_text,parse_constant=lambda x:(_ for _ in()).throw(ValueError(x)))
assert len(data['hierarchies'])==4 and len(data['structures'])==5
scripts=re.findall(r'<script>(.*?)</script>',text,re.S);assert len(scripts)==1
used=set(re.findall(r"\$\('([^']+)'\)",scripts[0]));assert used<=set(parser.ids),used-set(parser.ids)
missing=[]
for href in parser.links:
 if urlparse(href).scheme or href.startswith('#'):continue
 if not(R/unquote(href.split('#')[0])).is_file():missing.append(href)
assert not missing,missing
with tempfile.NamedTemporaryFile('w',suffix='.js',delete=False,dir='/private/tmp')as f:f.write(scripts[0]);js=Path(f.name)
try:subprocess.run(['node','--check',str(js)],check=True,capture_output=True,text=True)
finally:js.unlink()
for p in HERE.glob('*.py'):ast.parse(p.read_text())
for f in data['hierarchies']:
 for direction,rows in f['directions'].items():
  assert [(r['edit_distance'],r['blosum_penalty2'])for r in rows]==sorted((r['edit_distance'],r['blosum_penalty2'])for r in rows)
  assert all(r[direction]==rows[0][direction]for r in rows)
  for r in rows:assert sum(x['n']for x in r['histogram'])==r['n_domains']
for s in data['structures']:
 assert np.isfinite(s['cdr3_shape_rmsd'])
 assert len([x for x in s['trace_a']if x['region']=='CDR3'])==s['length_a']
 if 'sequence_a'in s:
  assert len(s['sequence_a'])>=len(s['trace_a'])
  for reg in ['CDR1','CDR2','CDR3']:assert ''.join(x['aa']for x in s['sequence_a']if x['region']==reg)==s[reg.lower()+'_a']
ui={'javascript_syntax':'passed','embedded_json':'passed','unique_element_ids':'passed','static_element_references':'passed','local_asset_links':'passed','hierarchy_order_and_counts':'passed','annotated_structure_sequences':'passed','python_syntax':'passed','browser_interaction_tested':False,'browser_limitation':manifest['browser_verification']}
(R/'report_checks.json').write_text(json.dumps(ui,indent=2))
for p in sorted(HERE.iterdir()):
 if p.is_file()and p.suffix in ['.py','.cpp','.md']:manifest['code'][p.name]={'bytes':p.stat().st_size,'sha256':digest(p)}
for p in sorted(R.rglob('*')):
 if p.is_file()and p.name!='manifest.json':manifest['results'][str(p.relative_to(R))]={'bytes':p.stat().st_size,'sha256':digest(p)}
for p in sorted(D.glob('*.parquet')):
 manifest['large_derived_files'].append({'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'rows':pq.ParquetFile(p).metadata.num_rows})
manifest['model_members_retained']=len(list((D/'nbb2').glob('*/model_*.pdb')))
(R/'manifest.json').write_text(json.dumps(manifest,indent=2))
bundle=HERE/'identical_framework_cdr3_report.zip'
with zipfile.ZipFile(bundle,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as z:
 for p in sorted(R.rglob('*')):
  if p.is_file():z.write(p,arcname=str(p.relative_to(R)))
log({'static_checks':ui,'bundle':str(bundle),'bundle_bytes':bundle.stat().st_size,'model_members':manifest['model_members_retained']})
