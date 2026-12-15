import json,shutil
from pathlib import Path
P=Path(__file__).resolve().parent
raw=json.loads((P/'evidence_registry.json').read_text())
raw['ancestry']=json.loads((P.parent/'ancestry_controls/results.json').read_text())
raw['databases']=json.loads((P.parent/'ancestry_controls/databases.json').read_text())
template=(P/'atlas.template.html').read_text()
template=template.replace('</style>',(P/'ancestry.css').read_text()+'\n</style>',1)
template=template.replace('<main>','<main>\n'+(P/'ancestry.fragment.html').read_text(),1)
template=template.replace('<section class="panel active" id="atlas"','<section class="panel" id="atlas"',1)
template=template.replace('<button role="tab" aria-selected="true" data-tab="atlas">Pattern atlas</button>','<button role="tab" aria-selected="true" data-tab="ancestry">After controls</button><button role="tab" aria-selected="false" data-tab="inherited">Inherited background</button><button role="tab" aria-selected="false" data-tab="databases">Data library</button><button role="tab" aria-selected="false" data-tab="atlas">Pattern atlas</button>',1)
template=template.replace('21 November 2026','22 November 2026',1)
template=template.replace('View all 7 data-led hypotheses','View all 8 data-led hypotheses')
template=template.replace('es.filter(e=>e.id===\'initial_8\'||','es.filter(e=>e.id===\'initial_8\'||e.id===\'initial_44\'||')
template=template.replace('<strong>174</strong><span>corrected rules pass the study screen</span>','<strong>10</strong><span>associations survive proxy controls</span>',1)
template=template.replace('<strong>0</strong><span>higher-order rules ready for promotion</span>','<strong>28</strong><span>data resources with access routes</span>',1)
template=template.replace('They remain association hypotheses with unresolved ancestry effects.','A24–A25 now survives the expanded proxy controls; the charge interactions remain exploratory. True germline and lineage effects remain unresolved.')
template=template.replace('These relationships have a direct published counterpart and a consistent direction here.','These relationships have a direct published counterpart and a consistent direction in the original comparison.')
template=template.replace('No germline/lineage adjustment for this full rule set.','Original descriptive screen. See After controls for 56 framework-rule follow-ups; 118 junction/FR4 rules are separated as inherited context.')
template=template.replace('All germline and clone controls','Earlier P15 neighborhood controls')
template=template.replace('</script>',(P/'ancestry.js').read_text()+"\nconst baseActivate=activate;activate=function(id){baseActivate(id);if(id==='ancestry')sequence(D.entries.find(e=>e.id===focused.id).positions);if(id==='inherited')sequence([115,116,117,118,119,120]);};const initialPanel=location.hash.slice(1);activate([...document.querySelectorAll('.panel')].some(p=>p.id===initialPanel)?initialPanel:'ancestry');\n</script>",1)
(P/'atlas.html').write_text(template.replace('__DATA__',json.dumps(raw,ensure_ascii=False,separators=(',',':')).replace('</','<\\/')))
for src,dest in [('results.json','ancestry_results.json'),('results.csv','ancestry_results.csv'),('databases.json','database_catalog.json'),('databases.csv','database_catalog.csv'),('oas_nano_download_manifest.csv','oas_nano_download_manifest.csv'),('indi2_folder_inventory.json','indi2_folder_inventory.json'),('README.md','ancestry_methods.md'),('DATABASES.md','database_review.md')]:
 source=P.parent/'ancestry_controls'/src
 if source.exists():shutil.copyfile(source,P/dest)
print('built',len(raw['entries']),'entries')

(P/'references/mathematical_methods.md').write_text((P.parent/'rule_regeneration/MATH_RESEARCH.md').read_text())
