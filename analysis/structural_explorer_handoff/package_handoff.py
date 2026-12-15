"""Create portable starter/full handoff archives and verify their integrity."""
import hashlib,json,zipfile
from pathlib import Path
H=Path(__file__).resolve().parent;OUT=H/'delivery';OUT.mkdir(exist_ok=True)

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
 files=[p for p in H.rglob('*')if p.is_file()and not any(part in['delivery','__pycache__']for part in p.relative_to(H).parts)and p.suffix not in['.log','.pyc']]
 manifest={'date':'2026-11-25','files':[{'path':p.relative_to(H).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)}for p in sorted(files)if p.name!='package_manifest.json']}
 pm=H/'package_manifest.json';pm.write_text(json.dumps(manifest,indent=2)+'\n')
 if pm not in files:files.append(pm)
 results=[]
 for label,selected in[('starter',[p for p in files if 'analysis_bundles'not in p.relative_to(H).parts]),('full',files)]:
  dest=OUT/f'VHH_Claude_structure_{label}.zip'
  with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED,compresslevel=6)as z:
   for p in sorted(selected):z.write(p,Path('VHH_structure_explorer')/p.relative_to(H))
  with zipfile.ZipFile(dest)as z:assert z.testzip()is None;assert len(z.namelist())==len(selected)
  results.append({'file':dest.name,'bytes':dest.stat().st_size,'sha256':sha(dest),'files':len(selected),'crc_verified':True})
 (OUT/'archives.json').write_text(json.dumps(results,indent=2)+'\n');print(json.dumps(results,indent=2))

if __name__=='__main__':main()
