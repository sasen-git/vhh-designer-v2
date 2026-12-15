"""Render the research memo and reproduce its release-date-only screen."""
from pathlib import Path
import csv
import hashlib
import html
import json
import re
from html.parser import HTMLParser

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
md_path = HERE / 'REPORT.md'
text = md_path.read_text()

def inline(s):
    s = html.escape(s)
    s = re.sub(r'\[([^\]]+)\]\((https?://[^\s)]+)\)', r'<a href="\2">\1</a>', s)
    s = re.sub(r'`([^`]+)`', r'<code>\1</code>', s)
    return re.sub(r'\*\*([^*]+)\*\*', r'<strong>\1</strong>', s)

def slug(s):
    return re.sub(r'[^a-z0-9]+', '-', s.lower()).strip('-')

lines = text.splitlines()
parts, nav = [], []
i = 0
while i < len(lines):
    line = lines[i]
    if not line.strip():
        i += 1
        continue
    if line.startswith('#'):
        n = len(line) - len(line.lstrip('#'))
        label = line[n:].strip()
        ident = slug(label)
        if n == 2:
            nav.append((ident, label))
        parts.append(f'<h{n} id="{ident}">{inline(label)}</h{n}>')
        i += 1
    elif line.startswith('|'):
        rows = []
        while i < len(lines) and lines[i].startswith('|'):
            cells = [x.strip() for x in lines[i].strip('|').split('|')]
            if not all(re.fullmatch(r':?-+:?', c) for c in cells):
                rows.append(cells)
            i += 1
        head = ''.join('<th scope="col">' + inline(c) + '</th>' for c in rows[0])
        body = ''.join('<tr>' + ''.join('<td>' + inline(c) + '</td>' for c in row) + '</tr>' for row in rows[1:])
        parts.append('<div class="table-scroll" tabindex="0"><table><thead><tr>' + head + '</tr></thead><tbody>' + body + '</tbody></table></div>')
    elif re.match(r'^\d+\. ', line):
        items = []
        while i < len(lines) and re.match(r'^\d+\. ', lines[i]):
            items.append('<li>' + inline(re.sub(r'^\d+\. ', '', lines[i])) + '</li>')
            i += 1
        parts.append('<ol>' + ''.join(items) + '</ol>')
    else:
        paragraph = [line]
        i += 1
        while i < len(lines) and lines[i].strip() and not lines[i].startswith(('#', '|')) and not re.match(r'^\d+\. ', lines[i]):
            paragraph.append(lines[i])
            i += 1
        parts.append('<p>' + inline(' '.join(paragraph)) + '</p>')

css = '''
:root{color-scheme:light;--ink:#152d3c;--muted:#526878;--rule:#d5dfe5;--paper:#fff;--blue:#005eb8;--teal:#007663;--purple:#793e99;--amber:#835000}
*{box-sizing:border-box}html{scroll-behavior:smooth;scroll-padding-top:24px}body{margin:0;background:#eef2f5;color:var(--ink);font:17px/1.65 system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif}
header{background:#102b3d;color:#fff;padding:32px max(24px,calc((100vw - 1160px)/2))}header span{display:block;font:600 12px/1.5 system-ui;letter-spacing:.13em;text-transform:uppercase;color:#b7d9e8}header p{max-width:800px;margin:8px 0 0;font-size:23px;line-height:1.4}
main{max-width:1200px;margin:28px auto;padding:42px;background:var(--paper);border:1px solid var(--rule);border-radius:16px;box-shadow:0 10px 32px #152d3c08}h1{font-size:39px;line-height:1.15;letter-spacing:-.035em;margin:0 0 24px}h2{font-size:25px;line-height:1.3;margin:54px 0 16px;padding-top:20px;border-top:1px solid var(--rule);letter-spacing:-.015em}p{max-width:1000px;margin:14px 0}a{color:var(--blue);text-decoration-thickness:1px;text-underline-offset:3px}a:focus-visible,summary:focus-visible,.table-scroll:focus-visible{outline:3px solid #e27a00;outline-offset:4px}code{font-size:.88em;background:#eef2f6;padding:2px 5px;border-radius:4px;overflow-wrap:anywhere}
.route{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin:0 0 30px}.route a{border:1px solid var(--rule);border-top:5px solid var(--blue);border-radius:8px;padding:16px;text-decoration:none;color:var(--ink);background:#f8fbfd}.route a:nth-child(2){border-top-color:var(--teal)}.route a:nth-child(3){border-top-color:var(--purple)}.route a:nth-child(4){border-top-color:var(--amber)}.route small{display:block;color:var(--muted);font-size:13px;line-height:1.5;margin:5px 0}.route strong{display:block;font-size:21px}.route em{font-style:normal;font-size:12px}
details{background:#f5f8fa;border:1px solid var(--rule);border-radius:8px;padding:14px 18px;margin:22px 0}summary{font-weight:650;cursor:pointer}nav{columns:2;margin-top:12px}nav a{display:block;font-size:14px;padding:4px 0;break-inside:avoid}.table-scroll{overflow-x:auto;margin:22px 0;border:1px solid var(--rule);border-radius:8px}table{border-collapse:collapse;width:100%;font-size:14px;line-height:1.5;min-width:680px}th{background:#152f41;color:white;text-align:left;font-weight:600}th,td{padding:14px 16px;vertical-align:top;border-bottom:1px solid var(--rule)}tbody tr:nth-child(even){background:#f5f8fb}tbody tr:last-child td{border-bottom:0}td:first-child{min-width:140px}li{padding:4px 0}.downloads{font-size:14px;display:flex;flex-wrap:wrap;gap:20px;margin:18px 0 0}footer{font-size:13px;color:var(--muted);margin-top:40px;padding-top:20px;border-top:1px solid var(--rule)}
@media(max-width:760px){body{font-size:16px}main{padding:24px 18px;margin:12px}h1{font-size:30px}.route{grid-template-columns:1fr 1fr}.route strong{font-size:18px}nav{columns:1}header{padding:24px}}@media(prefers-reduced-motion:reduce){html{scroll-behavior:auto}}@media print{body,main{background:#fff}header,.route,details,.downloads{display:none}main{border:0;box-shadow:none;max-width:none;padding:0}table{min-width:0;font-size:10px}.table-scroll{overflow:visible}h2{break-after:avoid}}
'''
route = '''<div class="route" aria-label="Method roles">
<a href="#nbforge-the-most-relevant-new-specialist-candidate"><small>Whole VHH prediction</small><strong>NbForge</strong><em>Specialist candidate to benchmark</em></a>
<a href="#supplied-scaffold-reconstruction-boltz-2-versus-genkic"><small>Supplied scaffold</small><strong>Boltz-2 / GenKIC</strong><em>Restrained sampling / fixed geometry</em></a>
<a href="#itsflexible-useful-for-a-different-question"><small>Flexibility assessment</small><strong>ITsFlexible</strong><em>A score, not a new 3D structure</em></a>
<a href="#training-overlap-what-changes-for-our-current-panel"><small>Independent evidence</small><strong>Audit + experiment</strong><em>No model agreement proves a mechanism</em></a></div>'''
navigation = '<details><summary>Explore the evidence and benchmark plan</summary><nav>' + ''.join(f'<a href="#{ident}">{html.escape(label)}</a>' for ident,label in nav) + '</nav></details>'
page = '<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>VHH CDR3: choosing the right modeling tool</title><style>' + css + '</style></head><body><header><span>VHH research / method selection / 28 November 2026</span><p>Predicting a shape, sampling alternatives and measuring flexibility are different questions.</p></header><main>' + route + navigation + '<div class="downloads"><a href="REPORT.md">Research memo</a><a href="training_date_screen.csv">Release-date screen</a><a href="availability.json">Checked tool interfaces</a></div>' + ''.join(parts) + '<footer>Research synthesis and proposed workflow. No new structure predictions were run for this review. Colored cards identify roles, not accuracy or confidence rankings.</footer></main></body></html>'
(HERE/'report.html').write_text(page)

source = ROOT/'analysis/independent_structure_validation/results/calibration_audited.csv'
with source.open() as f:
    all_rows = list(csv.DictReader(f))
selected = {r['id']:r for r in all_rows if r['combined_tier']=='no close hit detected'}
assert len(selected)==9
cutoffs = {'protenix_default_v1_or_listed_v2':'2021-09-30','boltz2':'2023-06-01','protenix_applied_v1':'2025-06-30'}
rows = []
for r in sorted(selected.values(),key=lambda r:(r['release_date'],r['instance'])):
    for model, cutoff in cutoffs.items():
        rows.append({'case_id':r['id'],'instance':r['instance'],'pdb':r['pdb'].upper(),'release_date':r['release_date'],'cdr3_length':r['cdr3_length'],'framework_id':r['framework_id'],'model':model,'stated_pdb_cutoff':cutoff,'released_after_cutoff':r['release_date']>cutoff,'training_overlap_status':'NOT AUDITED: date screen only','prior_audit_scope':'IgFold/NBB2 only'})
with (HERE/'training_date_screen.csv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
counts={model:sum(r['released_after_cutoff'] for r in rows if r['model']==model) for model in cutoffs}
assert list(counts.values())==[9,8,6], counts

class LinkAudit(HTMLParser):
    def __init__(self):
        super().__init__();self.ids=[];self.hrefs=[];self.scripts=0
    def handle_starttag(self,tag,attrs):
        attrs=dict(attrs)
        if 'id' in attrs:self.ids.append(attrs['id'])
        if tag=='a':self.hrefs.append(attrs.get('href',''))
        if tag=='script':self.scripts+=1
audit=LinkAudit();audit.feed(page)
assert len(audit.ids)==len(set(audit.ids))
assert audit.scripts==0
for href in audit.hrefs:
    if href.startswith('#'):assert href[1:] in audit.ids, href
    elif not href.startswith(('https://','http://')):assert (HERE/href).is_file(),href
assert len({r['framework_id'] for r in selected.values()})==5
verification={'status':'passed','date':'2026-11-28','checks':['9 unique pilot cases','5 exact framework groups','27 model/case date-screen rows','counts 9/8/6 reproduced','all internal anchors resolve','all local file links exist','unique HTML IDs','no scripts or external assets required'],'date_screen_after_cutoff_counts':counts,'rendering_note':'Static HTML checks only; browser rendering not tested.','source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'report_sha256':hashlib.sha256(md_path.read_bytes()).hexdigest()}
(HERE/'verification.json').write_text(json.dumps(verification,indent=2)+'\n')
print(json.dumps(verification,indent=2))
