"""Resumable, verified local acquisition. Network locations are explicit manifest inputs.

Raw bytes are immutable, SHA256-addressed and hard-linked into source directories.
SQLite is the local transaction ledger; exported public metadata never contains
temporary authenticated download URLs. No downloaded code is executed.
"""
import argparse, concurrent.futures, contextlib, datetime, hashlib, json, os, re
import shutil, sqlite3, threading, time, fcntl
from pathlib import Path
import requests

PROJECT=Path(__file__).resolve().parents[2]
ROOT=PROJECT/'data_library'
FLOOR=150*1024**3
LOCK=threading.Lock()

def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def connect():
    (ROOT/'catalog').mkdir(parents=True,exist_ok=True)
    c=sqlite3.connect(ROOT/'catalog/library.sqlite',timeout=60);c.row_factory=sqlite3.Row
    c.execute('PRAGMA journal_mode=WAL')
    c.execute('''CREATE TABLE IF NOT EXISTS files (
      id TEXT PRIMARY KEY, source TEXT NOT NULL, relative_path TEXT NOT NULL,
      source_url TEXT NOT NULL, expected_bytes INTEGER, expected_checksum TEXT,
      license TEXT, study TEXT, validation_role TEXT, media_type TEXT,
      status TEXT NOT NULL DEFAULT 'pending', bytes INTEGER, sha256 TEXT,
      etag TEXT, last_modified TEXT, acquired_at TEXT, verified_at TEXT,
      local_path TEXT, error TEXT, UNIQUE(source,relative_path))''')
    c.commit();return c

def safe_path(path):
    parts=Path(path).parts
    if Path(path).is_absolute() or not parts or any(p in ('..','.') for p in parts):raise ValueError('Unsafe relative path')
    return '/'.join(parts)

def register(rows):
    with connect() as c:
        for r in rows:
            r=dict(r);r['relative_path']=safe_path(r['relative_path'])
            r.setdefault('id',hashlib.sha256((r['source']+'\0'+r['source_url']).encode()).hexdigest())
            columns=['id','source','relative_path','source_url','expected_bytes','expected_checksum','license','study','validation_role','media_type']
            c.execute('INSERT OR IGNORE INTO files ('+','.join(columns)+') VALUES ('+','.join('?'for _ in columns)+')',[r.get(k) for k in columns])
    return len(rows)

def file_hash(path,algorithm='sha256'):
    h=hashlib.new(algorithm)
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
    return h.hexdigest()

def adopt(row,path,headers=None):
    path=Path(path);size=path.stat().st_size
    if row['expected_bytes'] is not None and size!=row['expected_bytes']:raise ValueError('Expected byte count mismatch')
    expected=row['expected_checksum']
    if expected:
        algo,digest=expected.split(':',1)
        if file_hash(path,algo)!=digest.lower():raise ValueError('Provider checksum mismatch')
    digest=file_hash(path);blob=ROOT/'objects/sha256'/digest[:2]/digest
    dest=ROOT/'raw'/row['source']/row['relative_path'];blob.parent.mkdir(parents=True,exist_ok=True);dest.parent.mkdir(parents=True,exist_ok=True)
    with LOCK:
        if blob.exists():
            if blob.stat().st_size!=size:raise ValueError('Object-store collision')
            path.unlink()
        else:os.replace(path,blob);blob.chmod(0o444)
        if dest.exists():
            if not os.path.samefile(blob,dest):raise ValueError('Refusing to overwrite a different raw object')
        else:os.link(blob,dest)
    with connect() as c:
        c.execute("UPDATE files SET status='verified',bytes=?,sha256=?,etag=?,last_modified=?,acquired_at=?,verified_at=?,local_path=?,error=NULL WHERE id=?",(size,digest,(headers or {}).get('ETag'),(headers or {}).get('Last-Modified'),now(),now(),str(dest.relative_to(ROOT)),row['id']))
    return size

def download(row,fetch_url=None):
    staging=ROOT/'staging';staging.mkdir(parents=True,exist_ok=True)
    with (staging/(row['id']+'.lock')).open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return {'id':row['id'],'status':'busy in another worker'}
        with connect() as c:current=c.execute('SELECT * FROM files WHERE id=?',(row['id'],)).fetchone()
        return _download(current,fetch_url)

def _download(row,fetch_url=None):
    row=dict(row)
    if row['status']=='verified' and (ROOT/row['local_path']).is_file():return {'id':row['id'],'status':'already verified'}
    staging=ROOT/'staging';staging.mkdir(parents=True,exist_ok=True)
    part=staging/(row['id']+'.part');meta=staging/(row['id']+'.json')
    url=fetch_url or row['source_url'];last_error='unknown'
    failures=0
    # Large archive servers sometimes cut otherwise healthy transfers short.
    # Retry while the partial grows; stop after four consecutive failures that
    # make no progress, rather than abandoning a multi-GB file after four cuts.
    while failures<4:
        starting_bytes=part.stat().st_size if part.exists() else 0
        try:
            if shutil.disk_usage(ROOT).free<FLOOR+max(0,(row['expected_bytes'] or 0)-(part.stat().st_size if part.exists() else 0)):
                raise OSError('Free-space reserve reached')
            offset=part.stat().st_size if part.exists() else 0
            # A completed .part can be adopted after an interrupted checksum pass.
            if row['expected_bytes'] is not None and offset==row['expected_bytes'] and part.exists():
                size=adopt(row,part);meta.unlink(missing_ok=True);return {'id':row['id'],'status':'verified','bytes':size}
            headers={'User-Agent':'VHH-Research-Archive/1.0 (noncommercial)','Accept-Encoding':'identity'}
            if offset:
                headers['Range']=f'bytes={offset}-'
                if meta.exists():
                    etag=json.loads(meta.read_text()).get('etag')
                    if etag and not etag.startswith('W/'):headers['If-Range']=etag
            with requests.get(url,headers=headers,stream=True,timeout=(30,120)) as r:
                if r.status_code==429:
                    failures+=1;time.sleep(min(45,int(r.headers.get('Retry-After','10'))));continue
                r.raise_for_status()
                if r.status_code==206:
                    match=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+|\*)',r.headers.get('Content-Range',''))
                    if not match or int(match[1])!=offset:raise ValueError('Invalid resume range')
                    if row['expected_bytes'] is not None and match[3]!='*' and int(match[3])!=row['expected_bytes']:raise ValueError('Remote size changed')
                elif r.status_code==200:offset=0
                else:raise ValueError('Unexpected response status')
                media=r.headers.get('Content-Type','')
                if 'text/html' in media and not row['relative_path'].endswith(('.html','.htm')):raise ValueError('HTML page returned instead of data')
                meta.write_text(json.dumps({'etag':r.headers.get('ETag'),'source_url':row['source_url']}))
                with connect() as c:c.execute("UPDATE files SET status='downloading',error=NULL WHERE id=?",(row['id'],))
                with part.open('ab' if offset else 'wb') as f:
                    # Keep provider bytes. iter_content auto-decompresses HTTP gzip,
                    # which changes checksums and can turn a .csv.gz into plain CSV.
                    for chunk in r.raw.stream(4*1024**2,decode_content=False):
                        if chunk:
                            if shutil.disk_usage(ROOT).free<FLOOR:raise OSError('Free-space reserve reached')
                            f.write(chunk)
                    f.flush();os.fsync(f.fileno())
                if r.headers.get('Content-Length') and part.stat().st_size-offset!=int(r.headers['Content-Length']):raise ValueError('Incomplete response')
                size=adopt(row,part,r.headers)
            meta.unlink(missing_ok=True);return {'id':row['id'],'status':'verified','bytes':size}
        except Exception as e:
            # No request URLs in logs: connector materialization URLs can be signed.
            last_error=type(e).__name__+': '+(str(e) if isinstance(e,(ValueError,OSError)) and not isinstance(e,requests.RequestException) else 'HTTP '+str(e.response.status_code) if isinstance(e,requests.HTTPError) and e.response is not None else 'transfer failed')
            if 'checksum mismatch' in last_error:
                part.unlink(missing_ok=True);meta.unlink(missing_ok=True)
            if 'reserve' in last_error:break
            current_bytes=part.stat().st_size if part.exists() else 0
            progressed=current_bytes>starting_bytes and (row['expected_bytes'] is None or current_bytes<=row['expected_bytes'])
            failures=0 if progressed else failures+1
            time.sleep(min(15,2**failures))
    with connect() as c:c.execute("UPDATE files SET status='error',error=? WHERE id=?",(last_error,row['id']))
    return {'id':row['id'],'status':'error','error':last_error}

def report():
    with connect() as c:
        rows=[dict(r) for r in c.execute('SELECT * FROM files ORDER BY source,relative_path')]
    (ROOT/'catalog/files.json').write_text(json.dumps(rows,indent=2))
    summary={}
    for r in rows:
        s=summary.setdefault(r['source'],{'files':0,'verified':0,'pending':0,'errors':0,'bytes':0,'expected_bytes':0})
        s['files']+=1;s['verified']+=r['status']=='verified';s['errors']+=r['status']=='error';s['pending']+=r['status']not in ('verified','error');s['bytes']+=r['bytes']or 0;s['expected_bytes']+=r['expected_bytes']or 0
    out={'updated_at':now(),'sources':summary,'free_bytes':shutil.disk_usage(ROOT).free,'reserve_bytes':FLOOR,'verified_bytes':sum(r['bytes']or 0 for r in rows),'unique_object_bytes':sum(p.stat().st_size for p in (ROOT/'objects').rglob('*') if p.is_file())}
    (ROOT/'catalog/status.json').write_text(json.dumps(out,indent=2));return out

def main():
    ap=argparse.ArgumentParser();ap.add_argument('action',choices=['register','download','report','materialize']);ap.add_argument('--manifest');ap.add_argument('--source');ap.add_argument('--workers',type=int,default=4);ap.add_argument('--limit',type=int);ap.add_argument('--public-drive',action='store_true');args=ap.parse_args()
    if args.action=='register':print('Registered',register(json.loads(Path(args.manifest).read_text())))
    elif args.action=='report':print(json.dumps(report(),indent=2))
    elif args.action=='materialize':
        # Manifest is private, ephemeral and removed after successful materialization.
        jobs=json.loads(Path(args.manifest).read_text());out=[]
        for job in jobs:
            with connect() as c:r=c.execute('SELECT * FROM files WHERE id=?',(job['id'],)).fetchone()
            out.append(download(r,job['fetch_url']))
        print(json.dumps(out));Path(args.manifest).unlink();report()
    else:
        with connect() as c:rows=[dict(r) for r in c.execute("SELECT * FROM files WHERE status IN ('pending','downloading','error')"+(' AND source=?'if args.source else '')+' ORDER BY COALESCE(expected_bytes,0)',[args.source] if args.source else [])]
        rows=[r for r in rows if args.public_drive or not r['source_url'].startswith('https://drive.google.com/')]
        if args.manifest:
            allowed={(r['source'],r['source_url']) for r in json.loads(Path(args.manifest).read_text())}
            rows=[r for r in rows if (r['source'],r['source_url']) in allowed]
        if args.limit:rows=rows[:args.limit]
        print('Downloading',len(rows),'files',flush=True)
        with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
            def fetch(r):
                if r['source_url'].startswith('https://drive.google.com/'):
                    match=re.search(r'/file/d/([^/]+)',r['source_url'])
                    if not match:raise ValueError('Not a Drive file link')
                    return download(r,'https://drive.usercontent.google.com/download?id='+match[1]+'&export=download&confirm=t')
                return download(r)
            futures={pool.submit(fetch,r):r for r in rows}
            for f in concurrent.futures.as_completed(futures):
                r=futures[f];o=f.result();print(r['source'],r['relative_path'],o['status'],o.get('bytes',o.get('error','')),flush=True)
        print(json.dumps(report(),indent=2))

if __name__=='__main__':main()
