"""Package reviewed figures, tables, aligned PDBs and analysis sources for local use."""
from common import *
import zipfile
summary=json.loads((R/'summary.json').read_text());audit=json.loads((R/'verification.json').read_text());ui=json.loads((R/'interaction_verification.json').read_text())
assert summary['refinement_rows']==88 and audit['status']==ui['status']=='passed'
assert 'Work in progress'not in(R/'report.html').read_text()
def inventory(folder):return[{'path':str(p.relative_to(folder)),'bytes':p.stat().st_size,'sha256':sha(p)}for p in sorted(folder.rglob('*'))if p.is_file()and p.name!='manifest.json']
manifest={'report':'report.html','date':'2026-11-28','status':'computational benchmark complete; no new wet-lab measurements','targets':43,'primary_targets':9,'framework_groups':5,'template_conditions':86,'refinement_attempts':88,'protocol_sha256':sha(HERE/'PROTOCOL.md'),'cases_sha256':sha(I/'cases.json'),'software':json.loads((R/'inference.json').read_text())['versions'],'source_files':[{'path':p.name,'sha256':sha(p)}for p in sorted(HERE.iterdir())if p.is_file()],'files':inventory(R)}
(R/'manifest.json').write_text(json.dumps(manifest,indent=2))
previous_manifest=PREV/'results/manifest.json';old=json.loads(previous_manifest.read_text());old['files']=inventory(PREV/'results');previous_manifest.write_text(json.dumps(old,indent=2))
out=ROOT/'analysis/scaffold_conditioned_cdr3_review.zip';temp=out.with_suffix('.zip.tmp')
with zipfile.ZipFile(temp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as z:
 for folder in [HERE,PREV/'results']:
  for p in sorted(folder.rglob('*')):
   if p.is_file()and '__pycache__'not in p.parts:z.write(p,str(p.relative_to(ROOT)))
 z.writestr('START_HERE.html','<!doctype html><html lang="en"><meta charset="utf-8"><title>VHH scaffold-conditioned benchmark</title><body style="font:20px system-ui;padding:50px;line-height:1.6"><h1>CDR3 prediction with known surroundings</h1><p><a href="analysis/scaffold_conditioned_cdr3/results/report.html">Open the visual report and rotatable models</a></p><p>Extract the archive before opening the report. All coordinates, plots and interactive data used by the viewer are local.</p></body></html>')
 z.writestr('README.txt','VHH scaffold-conditioned CDR3 review bundle, 28 November 2026.\n\nExtract this archive, then open START_HERE.html.\n\nContains the current visual report, aligned selected PDB files, PDB-to-IMGT mapping, all metric tables, input selections, protocol, verification and analysis source. The original independent-model audit is included to keep cross-links usable.\n\nThis is a visual review bundle, not the full raw computational archive: model weights, original structure databases and all unselected raw model members remain in the local workspace data_library. Raw trajectories were local bounded minimizations, not molecular dynamics. Passing quality screens does not establish folding or stability. No new wet-lab validation was performed.\n')
temp.replace(out)
with zipfile.ZipFile(out)as z:assert z.testzip()is None;entries=len(z.infolist())
log({'bundle':str(out),'bytes':out.stat().st_size,'entries':entries,'sha256':sha(out)})
