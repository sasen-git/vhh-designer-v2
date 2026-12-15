"""Fetch PDB entities for author-training IDs absent from the local single-domain summary."""
from common import *
import requests,concurrent.futures
summary=pd.read_csv(ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_summary.csv');present=set(summary.PDB.str[-4:].str.lower());split=pd.read_csv(ROOT/'benchmarks/nanobodybuilder2/references/upstream_nanobody_data.csv');missing=[p for p in split.loc[split['set']=='train/val','PDB']if p.lower()not in present];folder=D/'nbb2_missing_references';folder.mkdir(exist_ok=True)
def fetch(pdb):
 path=folder/(pdb.lower()+'.cif')
 if not path.exists():
  r=requests.get(f'https://files.rcsb.org/download/{pdb.upper()}.cif',timeout=60);r.raise_for_status();path.write_bytes(r.content)
 return {'pdb':pdb,'bytes':path.stat().st_size,'sha256':sha(path),'source':f'https://files.rcsb.org/download/{pdb.upper()}.cif'}
with concurrent.futures.ThreadPoolExecutor(max_workers=4)as pool:records=list(pool.map(fetch,missing))
(I/'nbb2_missing_reference_manifest.json').write_text(json.dumps(records,indent=2));log({'references':len(records),'bytes':sum(x['bytes']for x in records)})
