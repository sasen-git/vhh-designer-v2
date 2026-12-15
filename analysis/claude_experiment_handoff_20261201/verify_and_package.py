"""Check the handoff against saved results, then produce portable archives."""
from pathlib import Path
import csv,json,hashlib,re,zipfile,math,statistics
from collections import Counter

H=Path(__file__).resolve().parent;ROOT=H.parents[1]
def read(p):return json.loads((H/p).read_text())
def csvs(p):return list(csv.DictReader((H/p).open()))
checks=[]
def check(name,condition,detail=None):
    checks.append(dict(check=name,passed=bool(condition),detail=detail))
    assert condition,(name,detail)
def close(a,b,tol=1e-8):return abs(float(a)-float(b))<=tol

E=read('data/experiments.json');G=read('data/evidence_graph.json');M=read('data/molecular_assets.json');L=read('data/literature.json')
ids={e['id']for e in E};assets={a['id']:a for a in M['assets']};lits={l['id']for l in L}
check('Unique experiment, graph, molecular and literature IDs',len(ids)==len(E)==len(G['nodes']) and len(assets)==len(M['assets']) and len(lits)==len(L))
check('Every node opens an experiment',all(n['experiment_id']in ids for n in G['nodes']))
check('Every graph edge resolves',all(e['source']in ids and e['target']in ids for e in G['edges']))
check('Every experiment has valid molecular asset IDs',all(a in assets for e in E for a in e['asset_ids']))
check('Every experiment source file exists',all((H/p).is_file()for e in E for p in e['sources']))
check('Every literature reference resolves',all(k in lits for e in E for k in e['literature_ids']))
check('Future decisions remain pending',all(d['pending'] and d['experiment_id']in ids for d in G['conditional_decisions']))
check('Superseded results link to current cards',all(s['old']in ids and s['new']in ids for s in G['supersessions']))
adj={k:[]for k in ids};indeg={k:0 for k in ids}
for edge in G['edges']:adj[edge['source']].append(edge['target']);indeg[edge['target']]+=1
q=[k for k,v in indeg.items()if v==0];seen=[]
while q:
    k=q.pop();seen.append(k)
    for t in adj[k]:
        indeg[t]-=1
        if indeg[t]==0:q.append(t)
check('Evidence graph is acyclic, with no isolated nodes',len(seen)==len(ids) and all(adj[k]or any(e['target']==k for e in G['edges'])for k in ids))
aa3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
atom_count=0
for a in assets.values():
    maps=a['residues'];seq=a['sequence'];assert len(maps)==len(seq)
    assert len({x['imgt']for x in maps})==len(maps)
    assert all(r['viewer_resi']==i+1 and r['aa']==seq[i]for i,r in enumerate(maps))
    assert (H/a['pdb_path']).read_text()==a['pdb_text']
    for line in a['pdb_text'].splitlines():
        if not line.startswith('ATOM'):continue
        idx=int(line[22:26])-1;assert 0<=idx<len(seq)
        assert aa3[line[17:20]]==seq[idx],(a['id'],idx)
        assert all(math.isfinite(float(line[k:k+8]))for k in [30,38,46]);atom_count+=1
check('All 46 PDBs match sequence maps and have finite observed coordinates',len(assets)==46,{'atoms_checked':atom_count})
parent=assets['5IMM_B'];pm={r['imgt']:r for r in parent['residues']}
check('5IMM displayed numbering maps to the correct raw indices',pm['57']['viewer_resi']==52 and pm['110']['viewer_resi']==102 and pm['57']['aa']=='R' and pm['110']['aa']=='D')
def distance(key,p1,n1,p2,n2):
    a=assets[key];atom={(x['imgt'],x['name']):x['xyz']for x in a['atoms']}
    return math.dist(atom[p1,n1],atom[p2,n2])
check('57–110 sidechain contact reproduced from supplied coordinates',close(distance('5IMM_B','57','NE','110','OD1'),2.81023201889097,1e-6))
check('C55–C110 sulfur contact reproduced from supplied coordinates',close(distance('5IVN_A','55','SG','110','SG'),2.054494585047,1e-6))
check('9EZU alternative backbone contact reproduced',close(distance('9EZU_B','57','CA','110','O'),4.16238321156,1e-5))
check('Pair overlay matches reported CDR3 geometry',close(M['overlays'][0]['rmsd_A']['CDR3'],.8659835498757158,1e-6))
check('Antigen coordinates provided for all four audited forms',all(assets[f'5IM{x}_B']['antigen_pdb_text']for x in 'KLMO'))
source='sources/analysis/compatibility_followup_20261130/results/'
primary=csvs(source+'primary_results.csv');surf=[r for r in primary if r['lead']=='surface']
check('13 designated tests, six BH and four BY contact hits',len(primary)==13 and len(surf)==6 and sum(float(r['q_joint13'])<.05 for r in surf)==6 and sum(float(r['q_BY13'])<.05 for r in surf)==4)
g=[r for r in primary if r['lead']=='G52'];assert len(g)==1
check('Latest G52 estimate is positive but not inferential',close(g[0]['effect'],1.743058,1e-5) and g[0]['inferential']=='False' and float(g[0]['low'])<0<float(g[0]['high']))
species=csvs(source+'FERG_species_cysteines.csv')
check('Cysteine frequencies reconstruct from counts',all(close(float(r['C55'])/float(r['n'])*100,r['C55_percent'],1e-7)for r in species))
b='sources/analysis/vhh_model_benchmark_20261128/results/'
top=csvs(b+'top_ranked_metrics.csv');summary=read(b+'summary.json')
check('Benchmark keeps 5 cases, 255 predictions and 40 flexibility scores separate',summary['cases']==5 and summary['structures']==255 and summary['flexibility_evaluations']==40 and len(top)==15)
for m in summary['models']:
    rs=[r for r in top if r['model']==m['model']]
    assert len(rs)==5
    assert close(statistics.median(float(r['cdr3_backbone_rmsd'])for r in rs),m['median_rmsd'])
    assert close(statistics.median(float(r['contact_f1'])for r in rs),m['median_contact_f1'])
check('All three benchmark summaries independently reproduce from top-ranked rows',True)
props=read('data/proposed_variants.json');check('20 candidates and four-variant first panel kept distinct',len(props['rows'])==20 and len(props['pilot'])==4)
for r in props['pilot']:
    seq=r['sequence'];assert len(seq)==125 and seq.count('C')==2
    changes=[a+p['imgt']+b for a,b,p in zip(parent['sequence'],seq,parent['residues'])if a!=b]
    assert (';'.join(changes)or'none')==r['mutations_IMGT']
check('First-panel variants have exactly the stated substitutions',True)
pilot=csvs('sources/analysis/contact_cycle_57_110_20261130/results/pilot_result_template.csv')
check('No fabricated wet-lab results in the pilot',len(pilot)==24 and all(r['Tm_C']=='' and r['QC_status']=='pending'for r in pilot))
check('No synthetic9G13 molecular asset included',not any('9G13'in k for k in assets))
check('9EZU is explicitly labeled engineered', 'engineered'in assets['9EZU_B']['provenance_note'])
sourceindex=read('data/source_index.json')
for r in sourceindex:
    if 'original'in r:assert (H/r['path']).read_bytes()==(ROOT/r['original']).read_bytes()
check('Copied source files are byte-identical to originals',True,{'indexed_source_files':len(sourceindex)})
check('All required implementation documents exist',all((H/p).is_file()for p in ['START_HERE.md','CLAUDE_HANDOFF.md','FINDINGS_AND_STORYBOARDS.md','CHANGELOG_AND_SCOPE.md','STRUCTURE_CATALOG.md']))

report={'passed':True,'date':'2026-12-01','checks':checks,'n_checks':len(checks),'counts':{'experiments':len(E),'graph_nodes':len(G['nodes']),'graph_edges':len(G['edges']),'molecular_assets':len(assets),'literature_records':len(L)},'scope':'Static package integrity, residue/coordinate checks and independent recomputation of selected stored summaries. Not browser rendering, new biological analysis, new prediction or wet-lab validation.'}
(H/'VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
files=[p for p in H.rglob('*')if p.is_file()and '__pycache__'not in str(p) and p.suffix not in ['.py','.zip','.pyc'] and p.name!='MANIFEST.json']
manifest={'created':'2026-12-01','scope':'Portable delta handoff since27November2026','files':[{'path':str(p.relative_to(H)),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}for p in sorted(files)]}
(H/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n');files.append(H/'MANIFEST.json')
dest=H.parent/'VHH_Claude_New_Findings_20261201.zip'
with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED,compresslevel=6)as z:
    for p in sorted(files):z.write(p,arcname=str(Path(H.name)/p.relative_to(H)))
with zipfile.ZipFile(dest)as z:assert z.testzip()is None
print(json.dumps({'passed_checks':len(checks),'zip':str(dest),'zip_MB':round(dest.stat().st_size/1e6,2),'files':len(files),**report['counts']},indent=2))
