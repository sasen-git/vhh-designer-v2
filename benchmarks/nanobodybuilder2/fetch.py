"""Download public references and the four official NBB2 weights; record hashes."""
import csv
import hashlib
import json
from pathlib import Path
import requests

ROOT=Path(__file__).resolve().parents[2]
BENCH=Path(__file__).resolve().parent

def main():
    references=BENCH/'references'; references.mkdir(exist_ok=True)
    weights=ROOT/'.cache/nanobodybuilder2/weights'; weights.mkdir(parents=True,exist_ok=True)
    sources={references/f'{p}.cif':f'https://files.rcsb.org/download/{p}.cif' for p in ('7R20','7R63')}
    sources[references/'upstream_nanobody_data.csv']='https://raw.githubusercontent.com/oxpig/ImmuneBuilder/main/data/nanobody_data.csv'
    for i in range(1,5):
        sources[weights/f'nanobody_model_{i}']=f'https://zenodo.org/records/7258553/files/nanobody_model_{i}?download=1'
    records=[]
    for path,url in sources.items():
        if not path.exists():
            print(f'Downloading {path.name}',flush=True)
            temp=path.with_suffix('.partial')
            with requests.get(url,stream=True,timeout=(30,180)) as response:
                response.raise_for_status()
                with temp.open('wb') as output:
                    for chunk in response.iter_content(1024*1024): output.write(chunk)
            temp.replace(path)
        records.append({'path':str(path.relative_to(ROOT)),'url':url,'bytes':path.stat().st_size,
                        'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
    with (references/'upstream_nanobody_data.csv').open() as source:
        splits={row['PDB'].upper():row['set'] for row in csv.DictReader(source)}
    assert all(splits[p]=='test' for p in ('7R20','7R63'))
    manifest=BENCH/'input_manifest.json'
    if manifest.exists() and json.loads(manifest.read_text())!=records:
        raise RuntimeError('Downloaded inputs differ from pinned manifest; review before replacing it')
    manifest.write_text(json.dumps(records,indent=2)+'\n')
    print('Public references, test membership and input hashes recorded.',flush=True)

if __name__=='__main__': main()
