"""Restore only the eight pinned CSV members; preserve source archives."""
import argparse,hashlib,json,tarfile
from pathlib import Path
import zstandard
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]

def digest(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  while chunk:=f.read(8*1024*1024):h.update(chunk)
 return h.hexdigest()

def main():
 records=json.loads((HERE/'input_provenance.json').read_text());p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,default=Path(records[0]['archive']));p.add_argument('--output',type=Path,default=ROOT/'.cache/pattern_mining/input');args=p.parse_args();args.output.mkdir(parents=True,exist_ok=True)
 expected={r['member']:r for r in records};needed={}
 for name,r in expected.items():
  target=args.output/Path(name).name
  if target.exists():
   if target.stat().st_size!=r['size'] or digest(target)!=r['sha256']:raise ValueError(f'Existing file differs from pinned input: {target}; use a new output directory')
  else:needed[name]=r
 if needed:
  with args.archive.open('rb') as f,zstandard.ZstdDecompressor().stream_reader(f) as reader,tarfile.open(fileobj=reader,mode='r|') as tar:
   for member in tar:
    if member.name not in needed:continue
    if not member.isfile():raise ValueError('Expected ordinary file')
    r=needed[member.name];target=args.output/Path(member.name).name;partial=target.with_suffix(target.suffix+'.partial');h=hashlib.sha256()
    with tar.extractfile(member) as inf,partial.open('wb') as outf:
     while chunk:=inf.read(8*1024*1024):h.update(chunk);outf.write(chunk)
    if h.hexdigest()!=r['sha256'] or partial.stat().st_size!=r['size']:raise ValueError(f'Archive input hash mismatch: {member.name}')
    partial.replace(target);del needed[member.name];print('Verified',target.name,flush=True)
    if not needed:break
 if needed:raise ValueError(f'Missing archive members: {list(needed)}')
 manifest=[dict(r,archive=str(args.archive),path=str(args.output/Path(r['member']).name)) for r in records]
 (args.output/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');print('Eight pinned input shards verified')
if __name__=='__main__':main()
