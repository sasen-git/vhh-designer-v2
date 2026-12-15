"""Download the public IgFold training archives with size/checksum verification."""
from common import *
import requests,shutil,concurrent.futures
manifest=json.loads((I/'igfold_zenodo_record.json').read_text());out=D/'training_archives';out.mkdir(exist_ok=True)
def download(f):
 name=f['key'];assert name in ['sabdab.zip','af_oas_paired.zip','af_oas_unpaired.zip'];url=f['links']['self'];assert url.startswith('https://zenodo.org/api/records/7820263/files/');dest=out/name
 if dest.exists()and dest.stat().st_size==f['size']:return name
 if shutil.disk_usage(out).free-f['size']<170*2**30:raise RuntimeError('Preserve 170 GiB reserve')
 temp=dest.with_suffix('.partial');md5=hashlib.md5();n=0
 with requests.get(url,stream=True,timeout=(30,120))as response:
  response.raise_for_status()
  with temp.open('wb')as handle:
   for block in response.iter_content(2**20):handle.write(block);md5.update(block);n+=len(block)
 assert n==f['size'];assert 'md5:'+md5.hexdigest()==f['checksum'];temp.replace(dest);log({'downloaded':name,'bytes':n,'checksum':'verified'});return name
with concurrent.futures.ThreadPoolExecutor(max_workers=3)as pool:
 for name in pool.map(download,manifest['files']):log('Available '+name)
