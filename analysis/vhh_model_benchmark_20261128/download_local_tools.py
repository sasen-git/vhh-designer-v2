from pathlib import Path
import requests, tarfile, io, json, hashlib
H=Path(__file__).resolve().parent
T=H/'tools';T.mkdir(exist_ok=True)
sources={
 'NbForge':('https://gitlab.doc.ic.ac.uk/api/v4/projects/178567/repository/archive.tar.gz?sha=f5c90aa6a81968759890ae269d4ba137d0a6a61b',350*1024**2),
 'ITsFlexible':('https://api.github.com/repos/oxpig/ITsFlexible/tarball/710600a39846c175eacca928ca18dadf804e2ad8',200*1024**2)
}
manifest={}
for name,(url,limit) in sources.items():
    dst=T/name
    if dst.exists():continue
    r=requests.get(url,timeout=120,stream=True);r.raise_for_status();buf=io.BytesIO()
    for b in r.iter_content(1024*1024):
        buf.write(b)
        if buf.tell()>limit:raise RuntimeError('archive exceeds size cap')
    content=buf.getvalue();manifest[name]={'url':url,'sha256':hashlib.sha256(content).hexdigest(),'bytes':len(content)}
    with tarfile.open(fileobj=io.BytesIO(content)) as tar:
        for m in tar.getmembers():
            parts=Path(m.name).parts[1:]
            if not parts or not m.isfile():continue
            p=dst.joinpath(*parts)
            if not p.resolve().is_relative_to(dst.resolve()):raise RuntimeError('unsafe path')
            p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(tar.extractfile(m).read())
    print(name,len(content),flush=True)
(T/'download_manifest.json').write_text(json.dumps(manifest,indent=2))
