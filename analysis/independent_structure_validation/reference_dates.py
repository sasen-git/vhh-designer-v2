"""Public RCSB release/deposition metadata; dates are not an overlap substitute."""
from common import *
import requests,concurrent.futures
cases=json.loads((I/'cases.json').read_text())['cases'];pdbs=sorted({c['instance'].split('-')[0][-4:].lower()for c in cases if c.get('instance')});dest=I/'rcsb';dest.mkdir(exist_ok=True)
def fetch(pdb):
 p=dest/f'{pdb}.json';url=f'https://data.rcsb.org/rest/v1/core/entry/{pdb.upper()}'
 if not p.exists():
  response=requests.get(url,timeout=60);response.raise_for_status();p.write_bytes(response.content)
 q=json.loads(p.read_text())['rcsb_accession_info'];return {'pdb':pdb,'release_date':q['initial_release_date'][:10],'deposition_date':q['deposit_date'][:10],'source':url,'sha256':sha(p)}
with concurrent.futures.ThreadPoolExecutor(max_workers=4)as pool:rows=list(pool.map(fetch,pdbs))
pd.DataFrame(rows).to_csv(R/'reference_dates.csv',index=False);log(f'Dates verified for {len(rows)} PDB entries')
