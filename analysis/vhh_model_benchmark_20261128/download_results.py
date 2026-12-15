from pathlib import Path
import json,requests,zipfile,io,sys,hashlib
H=Path(__file__).resolve().parent
manifest=Path(sys.argv[1]);m=json.loads(manifest.read_text());out=H/'predictions/cloud';out.mkdir(parents=True,exist_ok=True)
r=requests.get(m['downloadUrl'],timeout=120,stream=True);r.raise_for_status();buf=io.BytesIO()
for b in r.iter_content(1024*1024):
    buf.write(b)
    if buf.tell()>600*1024**2:raise RuntimeError('download cap exceeded')
with zipfile.ZipFile(io.BytesIO(buf.getvalue())) as z:
    for name in z.namelist():
        p=(out/name).resolve()
        if not p.is_relative_to(out.resolve()):raise RuntimeError('unsafe archive path')
        if name.endswith('/'):continue
        p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(z.read(name))
    print('saved',len(z.namelist()),'files; bytes',buf.tell())
m.pop('downloadUrl',None);m.pop('instructions',None);m['download_sha256']=hashlib.sha256(buf.getvalue()).hexdigest();m['downloaded']=True
manifest.write_text(json.dumps(m,indent=2))
