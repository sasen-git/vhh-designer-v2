"""Read public release metadata and small training-index documentation only."""
from pathlib import Path
import concurrent.futures
import hashlib
import json
import requests
import pandas as pd

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=HERE/'inputs/audit'
OUT.mkdir(parents=True,exist_ok=True)

url='https://raw.githubusercontent.com/bytedance/Protenix/main/scripts/database/download_protenix_data.sh'
r=requests.get(url,timeout=45);r.raise_for_status()
(OUT/'protenix_download_script.sh').write_text(r.text)
url='https://gitlab.doc.ic.ac.uk/api/v4/projects/178567/repository/files/src%2FNbForge%2Fweights%2Fnbforge.ckpt?ref=main'
r=requests.head(url,timeout=45);r.raise_for_status()
(OUT/'nbforge_weight_headers.json').write_text(json.dumps({k:v for k,v in r.headers.items() if k.lower().startswith('x-gitlab')},indent=2))

frame=pd.read_csv(ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_summary.csv')
ids=sorted(set(frame.PDB.str[-4:].str.upper()))
chunks=[ids[i:i+100] for i in range(0,len(ids),100)]
def fetch(index_chunk):
    index,chunk=index_chunk
    path=OUT/f'rcsb_release_batch_{index:03d}.json'
    if path.exists():
        data=json.loads(path.read_text())
        if not data.get('errors') and data.get('data'):return data
    query='query { entries(entry_ids: '+json.dumps(chunk)+') { rcsb_id rcsb_accession_info { initial_release_date deposit_date } rcsb_primary_citation { pdbx_database_id_PubMed pdbx_database_id_DOI } } }'
    response=requests.post('https://data.rcsb.org/graphql',json={'query':query},timeout=90)
    response.raise_for_status();data=response.json()
    if data.get('errors'):raise RuntimeError(str(data['errors']))
    path.write_text(json.dumps(data,indent=2));print('release batch',index,'entries',len(data['data']['entries']),flush=True)
    return data
with concurrent.futures.ThreadPoolExecutor(max_workers=3)as executor:
    data=list(executor.map(fetch,enumerate(chunks)))
entries=[e for result in data for e in result['data']['entries'] if e is not None]
(OUT/'rcsb_releases.json').write_text(json.dumps(entries,indent=2))
print(json.dumps({'requested_entries':len(ids),'received_entries':len(entries),'source':'https://data.rcsb.org/graphql','retrieved_date':'2026-11-28'}))
