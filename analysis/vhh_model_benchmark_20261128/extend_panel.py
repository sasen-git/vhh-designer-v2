"""Candidate selection before any model run; metadata and exposure only."""
import json, hashlib
from pathlib import Path
import pandas as pd
H=Path(__file__).resolve().parent;R=H.parents[1]
p=H/'inputs/cases.json'
old=json.loads(p.read_text());(H/'inputs/original_pilot_cases.json').write_text(json.dumps(old,indent=2))
dates={r['rcsb_id']:r['rcsb_accession_info']['initial_release_date'][:10] for r in json.loads((H/'inputs/audit/rcsb_releases.json').read_text()) if r}
d=pd.read_parquet(R/'data_library/derived/identical-framework-cdr3-v1/experimental_domains.parquet')
d['release']=d.instance.map(lambda s:dates.get(s.split('-')[0][-4:].upper(),''))
d=d[(d.release>'2026-02-12')&(d.resolution<=3)&(d.sequence.str.len()<=150)&(~d.instance.str.contains('9g13',case=False))]
ids={c['id'] for c in old}
new=[]
for _,r in d.iterrows():
    cid=hashlib.sha256(r.sequence.encode()).hexdigest()
    if cid in ids:continue
    ids.add(cid)
    c={k:r[k] for k in ['sequence','framework_id','framework_key','cdr1','cdr2','cdr3','instance','resolution','hallmark','species','n_extra_bonds','topology']}
    c.update(id=cid,study=r.citation,programme=r.citation,source='experimental_expansion',imgt_labels=list(r.numbered_labels),primary=True)
    new.append(c)
p.write_text(json.dumps(old+new,indent=2));print('candidate cases',len(old),'+',len(new))
