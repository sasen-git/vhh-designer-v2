from pathlib import Path
import json,hashlib,re,sys
import numpy as np,pandas as pd
from metrics import *
H=Path(__file__).resolve().parent;R=H/'results';cs=json.loads((H/'inputs/run_cases.json').read_text())
scores=json.loads((R/'scores.json').read_text());groups=json.loads((R/'groups.json').read_text());flex=json.loads((R/'flexibility.json').read_text())
assert len(cs)==5 and len(scores)==255 and len(groups)==15
assert not json.loads((R/'failures.json').read_text())
assert all(s['mapping']['exact_sequence'] and s['atom_coverage']==1 and s['quality']['complete_h3_backbone'] for s in scores)
assert all(g['scored']==g['requested'] for g in groups)
assert len(flex)==40 and len({(r['id'],r['model'],r['definition']) for r in flex})==40
frozen=json.loads((H/'inputs/frozen_protocol.json').read_text())
for filename,sha in frozen['sha256'].items():assert hashlib.sha256((H/filename).read_bytes()).hexdigest()==sha,filename
for c in cs:
 for r in [r for r in flex if r['id']==c['id']]:
  lo,hi=(107,116) if r['definition']=='loop' else (105,118)
  assert c['imgt_labels'][r['resi_start']-1]==str(lo) and c['imgt_labels'][r['resi_end']-1]==str(hi)
  assert c['sequence'][r['resi_start']-1:r['resi_end']]==r['window_sequence']
 for m in ['nbforge','boltz','protenix']:
  subset=[s for s in scores if s['id']==c['id'] and s['model']==m]
  assert sorted(subset,key=lambda s:s['rank'])[0]['confidence']==max(s['confidence'] for s in subset)
  top=next(s for s in subset if s['rank']==1)
  a,_,_=parse_prediction(R/'normalized'/f'{c["id"]}_{m}.pdb',c)
  r=load_npz(H/'inputs/references'/f'{c["id"]}.npz');s,_=score(a,r,c)
  assert abs(s['cdr3_backbone_rmsd']-top['cdr3_backbone_rmsd'])<.002
  # independent brute-force heavy atom check on the native 55–CDR3 extra bond
  for b in top['disulfides']:
   if b['native']:
    d=float(np.linalg.norm(r[b['i'],'SG']-r[b['j'],'SG']))
    assert abs(d-b['reference']['distance'])<1e-10
audit=pd.read_csv(R/'training_audit.csv');a=audit[audit.id.isin([c['id'] for c in cs])]
assert len(a)==15 and a.post_cutoff.all() and (a.cdr3_similarity<.8).all()
web=re.sub(r'<script\b[^>]*>[\s\S]*?</script>','',(R/'report.html').read_text());links=[]
for link in re.findall(r'(?:href|src)="([^"]+)"',web):
 if link.startswith(('http:','https:','#','data:')):continue
 if link=='verification.json':continue
 assert (R/link).exists(),link
 links.append(link)
result={'passed':True,'cases':5,'scored_structures':255,'expected_structures':255,'identical_query_sequences':255,'full_observed_atom_coverage':255,'complete_h3_backbones':255,'flexibility_evaluations':40,'frozen_input_hashes_match':True,'ranking_reference_blind':True,'normalized_pdb_roundtrip_tolerance_angstrom':.002,'local_links_checked':len(links),'geometry_unit_tests':self_test(),'limitations':['Five cases only; incomplete structural-training/distillation provenance.','Sequence-only monomer predictions compared with four bound references and one unbound reference.','UI tests use simulated DOM; WebGL rendering not verified in a browser.']}
(R/'verification.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
