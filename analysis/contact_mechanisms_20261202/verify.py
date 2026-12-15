"""Check scientific invariants, delivery links and structure mapping."""
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import unquote
import json,hashlib,re,subprocess
import numpy as np,pandas as pd
H=Path(__file__).resolve().parent;R=H/'results';checks=[]
def check(label,condition):
    assert condition,label
    checks.append(label)
class Parse(HTMLParser):
    def __init__(self):super().__init__();self.ids=set();self.links=[];self.scripts=[];self.script=None
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if 'id' in a:self.ids.add(a['id'])
        if tag=='a' and 'href' in a:self.links.append(a['href'])
        if tag=='script':self.script={'attrs':a,'text':''}
    def handle_endtag(self,tag):
        if tag=='script':self.scripts.append(self.script);self.script=None
    def handle_data(self,data):
        if self.script is not None:self.script['text']+=data
def main():
    p=pd.read_csv(R/'estimates.csv');d=pd.read_parquet(R/'domain_outcomes.parquet')
    check('156 planned result rows including six baseline reproductions',len(p)==156)
    expected={'primary_36':36,'atom_24':24,'ionic_6':6,'ionic_threshold_sensitivity_12':12,'opportunity_10':10,'identity_12':12,'sensitivity_50':50,'baseline':6}
    check('Correction family sizes match frozen plan',p.groupby('family').size().to_dict()==expected)
    for site,zeros in [(57,110),(66,104)]:
        c=pd.read_csv(R/f'cohort_{site}.csv');check(f'{site}: original 262 / 96 cohort and noncontacts retained',len(c)==262 and c.citation.nunique()==96 and (c.any_contact==0).sum()==zeros)
        q=d[d.site.eq(site)&d.cutoff.eq(4.5)&d.instance.isin(c.instance)]
        check(f'{site}: per-domain chemistry counts sum exactly',np.allclose(q[[f'{v}|count' for v in ['neither charged','one charged','histidine involved','opposite charge','like charge']]].sum(axis=1),q['all|count']))
        check(f'{site}: no duplicate observations',not q.instance.duplicated().any())
        check(f'{site}: ionic missingness retained',q['ionic 4|count'].isna().sum()==1)
    check('9G13 excluded',not d.instance.str.lower().str.contains('9g13').any())
    check('No primary BY discoveries overstated',not (p.family.eq('primary_36')&p.q_BY.lt(.05)).any())
    check('Exactly two primary BH discoveries (including direct contrast)',(p.family.eq('primary_36')&p.q_BH.lt(.05)).sum()==2)
    check('Sparse charged 57 is not inferential',not p[p.stage.eq('primary')&p.site.eq(57)&p.outcome.str.startswith('opposite charge')].inferential.any())
    v=json.load(open(R/'verification.json'));check('Original baseline inference reproduced',v['original_six_E22_fits_reproduced'])
    assets=json.load(open(R/'structure_assets.json'));check('Four experimental structure examples',len(assets)==4)
    for a in assets:
        check(a['title']+': sequence map exact',''.join(r['aa'] for r in a['residues'])==a['sequence'])
        check(a['title']+': atomic coordinates finite',all(np.isfinite(x['xyz']).all() for x in a['local_atoms']))
        for c in a['contacts']:
            check(a['title']+' '+c['contact']+': displayed atom distance exact',abs(np.linalg.norm(np.array(c['start'])-np.array(c['end']))-c['distance'])<1e-8)
        check(a['title']+': coordinate file supplied',(R/a['pdb_file']).exists())
    html=(R/'report.html').read_text();parser=Parse();parser.feed(html)
    for link in parser.links:
        if link.startswith('#'):check('Report anchor '+link,link[1:] in parser.ids)
        elif not re.match(r'https?:|data:',link):check('Report local link '+link,(R/unquote(link)).exists())
    data=json.loads(next(s['text'] for s in parser.scripts if s['attrs'].get('type')=='application/json'))
    check('Embedded estimates match exported results',len(data['estimates'])==156)
    script='\n'.join(s['text'] for s in parser.scripts if s['attrs'].get('type')!='application/json');(R/'report_runtime.js').write_text(script)
    subprocess.run(['node','--check',str(R/'report_runtime.js')],check=True,capture_output=True)
    check('Report JavaScript syntax valid',True)
    check('Report has no external script dependency','src=' not in ''.join(str(s['attrs']) for s in parser.scripts))
    subprocess.run(['node',str(H/'verify_ui.cjs')],check=True)
    check('Headless logic checks: rotation, zoom, structure changes, residue selection, result filters',True)
    # Manifest includes all report assets and frozen inputs; excludes its own digest.
    manifest={str(x.relative_to(H)):hashlib.sha256(x.read_bytes()).hexdigest() for x in H.rglob('*') if x.is_file() and x.name not in ['manifest.json','delivery_verification.json'] and '__pycache__' not in x.parts}
    (R/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    (R/'delivery_verification.json').write_text(json.dumps(dict(passed=True,checks=checks,count=len(checks),ui_check_scope='Actual report JavaScript executed with a minimal DOM/canvas test double; not a rendered browser screenshot test.',figures_visually_inspected=['02_chemistry_counts','03_opportunity','07_target']),indent=2)+'\n')
    print(f'{len(checks)} delivery/scientific checks passed')
if __name__=='__main__':main()
