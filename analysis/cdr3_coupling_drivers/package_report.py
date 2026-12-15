"""Check the offline deliverable and record hashes; no browser automation."""
from common import *
import json,hashlib,re,subprocess,zipfile
from html.parser import HTMLParser
from urllib.parse import unquote,urlparse
class Parser(HTMLParser):
    def __init__(self):super().__init__();self.ids=[];self.links=[];self.scripts=[];self.active=None;self.parts=[]
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if 'id'in a:self.ids.append(a['id'])
        if tag in ['img','a']:
            link=a.get('src',a.get('href'))
            if link:self.links.append(link)
        if tag=='script':self.active=a;self.parts=[]
    def handle_data(self,data):
        if self.active is not None:self.parts.append(data)
    def handle_endtag(self,tag):
        if tag=='script'and self.active is not None:self.scripts.append((self.active,''.join(self.parts)));self.active=None
p=Parser();text=(R/'report.html').read_text();p.feed(text)
assert len(p.ids)==len(set(p.ids)),'Duplicate HTML ids'
checks=[]
for link in p.links:
    url=urlparse(link)
    if url.scheme:continue
    if not url.path:
        assert url.fragment in p.ids,link
    elif url.path!='manifest.json':assert (R/unquote(url.path)).exists(),link
checks.append('All local report links/images and section anchors resolve')
for attrs,s in p.scripts:
    if attrs.get('type')=='application/json':
        data=json.loads(s);assert len(data['examples'])==3 and len(data['sites'])==540
        checks.append('Embedded JSON parses, with expected site/coordinate data')
    else:
        js=Path('/private/tmp/vhh-coupling-report-check.js');js.write_text(s);subprocess.run(['node','--check',str(js)],check=True,capture_output=True);checks.append('Browser script passes Node syntax check')
        # These are HTML/JS source-contract checks, not an executed browser test.
        for selector in re.findall(r"\$\('([^']+)'\)",s):
            if selector.startswith('#'):assert re.split(r'[ .>]',selector[1:])[0]in p.ids,selector
        checks.append('Every direct DOM-id selector has a matching HTML element')
assert len(list((R/'figures').glob('*.png')))==6 and len(list((R/'figures').glob('*.svg')))==6
checks.append('Six standalone PNG/SVG figure pairs present')
science=json.loads((R/'verification.json').read_text());assert science['passed']
def digest(path):
    h=hashlib.sha256()
    with path.open('rb')as f:
        while b:=f.read(2**20):h.update(b)
    return {'path':str(path.relative_to(ROOT)),'bytes':path.stat().st_size,'sha256':h.hexdigest()}
inputs=[N/'domains.parquet',N/'raw.npz',N/'pair_features.parquet',N/'substitution_features.parquet',N/'panel_components_r1.npy',S/'domains.parquet',S/'partner_edges.parquet',S/'site_observations.parquet',S.parent/'experimental_structures.jsonl']
outputs=[p for p in HERE.rglob('*')if p.is_file()and p.suffix in ['.py','.md','.csv','.json','.html','.svg','.png']and p.name not in ['manifest.json']and '__pycache__'not in str(p)]
derived=list(D.glob('*.parquet'))
manifest={'analysis_date':'2026-11-28','scope':'Exploratory fixed-length CDR3–CDR1/2 associations; no designer changes','inputs':[digest(p)for p in inputs],'outputs':[digest(p)for p in outputs],'derived':[digest(p)for p in derived],'science_checks_passed':science['checks'],'report_checks':checks,'browser_interaction_tested':False,'browser_note':'Live browser verification unavailable; no alternative browser surface used','environment':{'numpy':np.__version__,'pandas':pd.__version__}}
(R/'manifest.json').write_text(json.dumps(manifest,indent=2))
dest=HERE/'cdr3_coupling_report.zip'
with zipfile.ZipFile(dest,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as z:
    for p in sorted(HERE.rglob('*')):
        if p.is_file()and p.suffix in ['.md','.csv','.json','.html','.svg','.png']and '__pycache__'not in str(p):z.write(p,arcname=str(p.relative_to(HERE)))
log(f'Report checks passed: {len(checks)}; package {dest.stat().st_size:,} bytes')
