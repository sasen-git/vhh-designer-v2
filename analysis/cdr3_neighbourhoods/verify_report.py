"""Check report links, embedded data and independently recomputed alignments."""
import json,collections,subprocess,tempfile
from html.parser import HTMLParser
from urllib.parse import urlparse,unquote
from pathlib import Path
from Bio.Align import substitution_matrices
R=Path(__file__).resolve().parent/'results';m=substitution_matrices.load('BLOSUM62')
class Parser(HTMLParser):
    def __init__(self):super().__init__();self.ids=[];self.hrefs=[];self.scripts=[];self.in_script=False;self.code='';self.kind=''
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if 'id'in a:self.ids.append(a['id'])
        if tag=='a'and'href'in a:self.hrefs.append(a['href'])
        if tag=='script':self.in_script=True;self.code='';self.kind=a.get('type','js')
    def handle_endtag(self,tag):
        if tag=='script':self.scripts.append((self.kind,self.code));self.in_script=False
    def handle_data(self,data):
        if self.in_script:self.code+=data
p=Parser();p.feed((R/'report.html').read_text());duplicates={v:n for v,n in collections.Counter(p.ids).items()if n>1};assert not duplicates,duplicates
for href in p.hrefs:
    u=urlparse(href)
    if u.scheme in ['http','https']:continue
    if href.startswith('#'):assert href[1:]in p.ids;continue
    f=Path(unquote(u.path))if u.scheme=='file'else R/unquote(u.path);assert f.exists(),href
for kind,code in p.scripts:
    if kind=='application/json':data=json.loads(code)
    else:
        with tempfile.NamedTemporaryFile('w',suffix='.js')as f:
            f.write(code);f.flush();subprocess.run(['node','--check',f.name],check=True,capture_output=True)
ex=data['examples'];pairs=ex['curated']+[v for group in ex['explorer']for v in group['comparisons']]
for x in pairs:
    a=x['a']['cdr3'];b=x['b']['cdr3'];assert len(a)==len(b)==x['length'];assert sum(s!=t for s,t in zip(a,b))==x['distance']
    penalty=sum((m[s,s]+m[t,t])/2-m[s,t]for s,t in zip(a,b)if s!=t);assert penalty==x['penalty']
    for side in ['a','b']:
        d=x[side];assert len(d['sequence_aa'])==len(d['positions']);assert len(set(d['positions']))==len(d['positions'])
        numbered=dict(zip(d['positions'],d['sequence_aa']));assert ''.join(numbered[k]for k in ['42','49','50','52'])==d['tetrad']
    for loop in ['cdr1','cdr2']:
        a,b=x[loop+'_alignment'];assert len(a)==len(b);assert a.replace('-','')==x['a'][loop];assert b.replace('-','')==x['b'][loop]
for group in ex['explorer']:
    assert len({v['a']['id']for v in group['comparisons']})==1
    assert all(v['length']==group['length']for v in group['comparisons'])
result={'unique_html_ids':len(p.ids),'local_links_exist':True,'javascript_syntax_valid':True,'examples_checked':len(pairs),'fixed_anchor_sets':len(ex['explorer']),'example_lengths_hamming_penalties_numbering_and_gap_alignments_verified':True}
(R/'report_verification.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
