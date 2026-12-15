"""Preserve small public primary sources for the germline/CDR3 evidence review."""
from pathlib import Path
import concurrent.futures, hashlib, json, urllib.request
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
OUT = HERE / 'sources'
OUT.mkdir(parents=True, exist_ok=True)
PAPERS = {'nbframe_2026':'PMC13119344', 'tnp_2026':'PMC12963540',
          'developability_181_2026':'PMC13772841', 'tu_2020':'PMC7450171'}

def fetch(item):
    name, pmc = item
    url = f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML'
    path = OUT / f'{name}.xml'
    if not path.exists():
        data = urllib.request.urlopen(url, timeout=45).read()
        ET.fromstring(data)
        path.write_bytes(data)
    data = path.read_bytes()
    root = ET.fromstring(data)
    body = root.find('body')
    text = '\n\n'.join(' '.join(e.itertext()) for e in body.iter() if e.tag in ('p','table','title'))
    (OUT / f'{name}.txt').write_text(text)
    return {'name':name, 'pmc':pmc, 'url':url, 'bytes':len(data), 'sha256':hashlib.sha256(data).hexdigest()}

results=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
    for item, future in zip(PAPERS.items(), [pool.submit(fetch,item) for item in PAPERS.items()]):
        try: results.append(future.result())
        except Exception as exc: results.append({'name':item[0], 'error':str(exc)})
(OUT/'download_manifest.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
