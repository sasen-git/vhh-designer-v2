"""Cross-artifact integrity checks, independent of presentation rendering."""
import csv,hashlib,json,math,subprocess,statistics,collections,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent;R=P.parents[1];D=json.loads((P/'evidence_registry.json').read_text());g=D['germline'];checks=[]
def check(label,condition):
 assert condition,label
 checks.append(label)
check('Seven final study sources',len(g['studies'])==7)
check('477 unique evidence statements',len(D['entries'])==len({x['id'] for x in D['entries']})==477)
check('CSV and JSON registry agreement',len(list(csv.DictReader((P/'evidence_registry.csv').open())))==477)
check('174 rule-screen passes retained',sum(e['kind']=='rule' for e in D['entries'])==174)
check('160 later higher-order and 15 earlier tests retained',sum(e['id'].startswith('higher_') for e in D['entries'])==160 and sum(e['id'].startswith('initial_higher_') for e in D['entries'])==15)
check('73 functional V references',len(D['reference']['functional_references'])==73)
check('Reference download checksum',D['reference']['sha256']==hashlib.sha256((P/'references/IGHV.fasta').read_bytes()).hexdigest())
check('881880 final FERG representatives',sum(v['n'] for v in g['studies'].values())==881880)
check('879995 complete-loop recoveries',sum(v['recovered_n'] for v in g['studies'].values())==879995)
for s,d in g['studies'].items():
 ct=np.array(d['raw']['counts']);assert ct.sum()==d['n'];p=ct+.5;odds=[p[0,0,z]*p[1,1,z]/(p[0,1,z]*p[1,0,z]) for z in [0,1]];assert np.isclose(d['raw']['ratio'],odds[1]/odds[0])
 for label,v in d['controls'].items():
  assert v['covered_n']<=v['available_n']<=d['n']
  if v['eligible_strata']:
   assert sum(x['n'] for x in v['strata'])==v['covered_n']
   assert all(x['min_cell']>=10 for x in v['strata'])
 for label,v in d['clone_sensitivity'].items():
  assert sum(np.array(v['raw']['counts']).ravel())==v['clustering']['components']
  assert v['strict_adjusted']['covered_n']<=v['clustering']['components']<=d['run_known_n']
checks.extend(['All raw tables sum to correct denominators','Odds-modulation orientation independently verified','All eligible strata meet eight-cell support and coverage checks','All clone/component denominators reconcile'])
check('No unsupported mathematical novelty claims',not any(e['novel_method'] for e in D['entries']))
check('Active rule/archetype files unchanged',subprocess.run(['git','diff','--quiet','--','analysis/analysis_rules_v7.json','analysis/analysis_vernier_archetypes_v7.json'],cwd=R).returncode==0)
qa=json.loads(Path('/tmp/vhh-atlas-browser-qa.json').read_text());check('Browser QA passed every entry and layout',qa['counts']['entries']==477 and qa['counts']['dots']==180 and not qa['errors'] and not any(qa['overflow']))
check('Only matching publications enter the overlap group',all(e['literature']=='published relationship' for e in D['entries'] if e['evidence_group']=='both'))
check('Every statement has a shared evidence style',all(e['evidence_group'] in D['evidence_styles'] for e in D['entries']))
old=json.loads((P/'artifact_audit.json').read_text()) if (P/'artifact_audit.json').exists() else {}
check('Numerical follow-up results unchanged by presentation revision',all(hashlib.sha256((P/f).read_bytes()).hexdigest()==old['outputs'][f] for f in ['germline_results.json','literature_checks.json']))
A=R/'analysis/ancestry_controls';a=json.loads((A/'results.json').read_text());rows=a['results'];studies=a['study_audits'];recovery=json.loads((A/'recovery_audit.json').read_text())
check('69 unique controlled tests across seven studies',len(rows)==len({r['id'] for r in rows})==69 and len(studies)==7 and all(set(r['by_study'])==set(studies) for r in rows))
check('56 framework rules plus 13 earlier binary hypotheses',sum(r['kind']=='framework rule' for r in rows)==56)
check('23 exact and 95 inheritance-plausible junction patterns',len(a['junction_inventory'])==118 and sum(r['classification']=='exact J-reference motif' for r in a['junction_inventory'])==23)
check('3565942 representatives with over 99.6% recovery per study',sum(r['n'] for r in studies.values())==3565942 and all(r['recovered_n']==recovery[s]['usable_run'] and r['recovered_n']/r['n']>.996 for s,r in studies.items()))
for s,r in studies.items():
 assert r['clone']['input_n']==r['recovered_n']
 assert r['clone']['components']<=r['recovered_n']
for r in rows:
 for s,z in r['by_study'].items():
  used=set(z['v_assignment']['positions_used'])
  assert not used&set(r['mask']) and not used&set(range(27,39)) and not used&set(range(56,66))
  for mode in ['raw','run_v_j','strict','near_clone']:
   v=z[mode];assert 0<=v['covered_n']<=v['available_n']<=studies[s]['recovered_n']
   assert math.isclose(v['coverage'],v['covered_n']/v['available_n'] if v['available_n'] else 0)
   if v['odds_ratio'] is not None:
    assert sum(v['cells_sum'])==v['covered_n'] and min(v['cells_sum'])>=10*v['eligible_strata']
    assert v['interval_proxy'][0]<=v['odds_ratio']<=v['interval_proxy'][1]
   if mode in ['strict','near_clone'] and 'matched_raw' in v:assert v['matched_raw']['available_n']==v['matched_raw']['covered_n']==v['covered_n']
  assert z['near_clone']['available_n']<=studies[s]['clone']['components']
 for mode in ['raw','run_v_j','strict','near_clone']:
  eligible=[(s,z[mode]) for s,z in r['by_study'].items() if z[mode]['odds_ratio'] is not None and z[mode]['covered_n']>=1000 and z[mode]['coverage']>=.05]
  effects=[r['direction']*math.log(z['odds_ratio']) for s,z in eligible];summary=r['summary'][mode]
  assert summary['eligible_studies']==len(eligible) and summary['studies']==[s for s,z in eligible]
  same=sum(v>0 for v in effects);assert same==summary['same_direction']
  median=statistics.median(effects) if effects else None
  assert summary['median_directional_or'] is None if median is None else math.isclose(summary['median_directional_or'],math.exp(median))
  assert summary['passes']==bool(len(effects)>=3 and same/len(effects)>=.8 and median>=math.log(1.5))
 assert (r['status']=='survives proxy controls')==(r['summary']['strict']['passes'] and r['summary']['near_clone']['passes'])
 assert r['potentially_new']==(r['status']=='survives proxy controls' and r['evidence_group']!='both')
 assert r['reference_compatible'] is None or r['reference_compatible']==bool(r['reference_matches'])
checks.extend(['All assignment masks exclude tested residues and both V-encoded CDRs','All controlled denominators, count-model intervals and matched populations reconcile','All 69 recurrence/effect criteria independently recomputed','Reference compatibility and novelty labels reconcile'])
check('10 survivors, 54 insufficient, 3 weaker, 2 variable',dict(collections.Counter(r['status'] for r in rows))==a['counts']=={'survives proxy controls':10,'insufficient comparable data':54,'weaker after controls':3,'direction varies after controls':2})
check('Eight potentially new candidates and two published counterparts',sum(r['potentially_new'] for r in rows)==8 and sum(r['status']=='survives proxy controls' and r['evidence_group']=='both' for r in rows)==2)
csvrows=list(csv.DictReader((A/'results.csv').open()));lookup={r['id']:r for r in rows}
check('Controlled CSV agrees with JSON',len(csvrows)==69 and all(c['status']==lookup[c['id']]['status'] and c['potentially_new']==str(lookup[c['id']]['potentially_new']) and math.isclose(float(c['rank_effect']),lookup[c['id']]['rank_effect']) for c in csvrows))
db=json.loads((A/'databases.json').read_text());catalog=json.loads((A/'oas_nano_catalog.json').read_text());overlap=json.loads((A/'oas_study_overlap.json').read_text());indi=json.loads((A/'indi2_folder_inventory.json').read_text())
check('28 resources with access terms, sources and download routes',len(db['resources'])==len(list(csv.DictReader((A/'databases.csv').open())))==28 and all(all(r.get(k) for k in ['name','access','license','sources','url','download','status']) for r in db['resources']))
check('347 unique OAS download links and 73063384 provider records',len(catalog)==len({r['download_url'] for r in catalog})==len(list(csv.DictReader((A/'oas_nano_download_manifest.csv').open())))==347 and sum(int(r['sequences']) for r in catalog)==73063384)
check('17 OAS studies, 12 additional and 282 additional units',len(overlap)==len({r['study'] for r in catalog})==17 and sum(not r['overlap_current'] for r in overlap)==12 and sum(not r['previously_used_study'] for r in catalog)==282)
projects={r['name'].split('=',1)[1] for r in indi['annotated_reads'] if r['type']=='folder' and r['name'].startswith('bioproject=')};new=projects-set(studies);oas_projects={r['ena'][0]['study_accession'] for r in overlap if r.get('ena')}
check('Ten INDI2 read projects, six additional, all six also in OAS',len(projects)==10 and len(new)==6 and new<=oas_projects)
check('Served downloads match research outputs',all((P/dest).read_bytes()==(A/src).read_bytes() for src,dest in [('results.json','ancestry_results.json'),('results.csv','ancestry_results.csv'),('databases.json','database_catalog.json'),('databases.csv','database_catalog.csv'),('README.md','ancestry_methods.md'),('DATABASES.md','database_review.md')]))
newqa=json.loads(Path('/tmp/vhh-ancestry-qa.json').read_text())
check('All new views, filters, local downloads and mobile layouts pass',not newqa['errors'] and not newqa['broken'] and not any(x['value'] for x in newqa['overflow']) and newqa['counts']['controlled']==69 and newqa['counts']['new']==8 and newqa['initial']=='ancestry' and newqa['hashPanel']=='databases')
test_suites=ET.parse('/tmp/vhh-tests.xml').getroot().findall('testsuite');test_n=sum(int(s.attrib['tests']) for s in test_suites)
check('Project test report has no failures or errors',test_n>=60 and all(int(s.attrib.get('failures',0))+int(s.attrib.get('errors',0))==0 for s in test_suites))
manifest={'checks':checks,'checks_passed':len(checks),'project_tests_passed':test_n,'browser_qa':qa,'ancestry_browser_qa':newqa,'outputs':{str(p.relative_to(P)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(P.rglob('*')) if p.is_file() and p.name!='artifact_audit.json' and '__pycache__'not in p.parts}}
(P/'artifact_audit.json').write_text(json.dumps(manifest,indent=2));print(len(checks),'integrity checks passed')
