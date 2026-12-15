"""Incremental independent integrity checks; never delete or repair raw evidence."""
import argparse,concurrent.futures,gzip,json,os,tarfile,zipfile
from pathlib import Path
import pyarrow.parquet as pq
from library import ROOT,connect,file_hash,now

def init():
    with connect() as c:c.execute('''CREATE TABLE IF NOT EXISTS integrity (
      file_id TEXT PRIMARY KEY,sha256 TEXT,checked_at TEXT,status TEXT,format_check TEXT,error TEXT)''')
def check(row):
    p=ROOT/row['local_path'];detail='checksum and size'
    try:
        if p.stat().st_size!=row['bytes']:raise ValueError('Recorded byte count mismatch')
        if file_hash(p)!=row['sha256']:raise ValueError('SHA256 mismatch')
        blob=ROOT/'objects/sha256'/row['sha256'][:2]/row['sha256']
        if not os.path.samefile(p,blob):raise ValueError('Source link no longer points to its object')
        name=p.name.lower()
        if name.endswith(('.zip','.xlsx','.docx')):
            with zipfile.ZipFile(p)as z:
                bad=z.testzip()
                if bad:raise ValueError('ZIP CRC failure: '+bad)
            detail+='; complete ZIP member CRCs'
        elif row['source']=='covabdab' and 'PDBStructures' in p.name and p.open('rb').read(2)!=b'\x1f\x8b':
            # This released URL/HTTP header claims gzip but serves a plain tar.
            # Preserve provider bytes, check the actual format, and disclose it.
            with tarfile.open(p,'r:')as t:count=sum(1 for _ in t)
            detail+='; provider gzip label is incorrect; plain TAR headers, '+str(count)+' entries'
        elif name.endswith('.gz'):
            # OAS indexing already reads the entire gzip stream and verifies CRC.
            with connect()as c:r=c.execute("SELECT qc_json FROM derived WHERE file_id=? AND raw_sha256=? AND status='complete'",(row['id'],row['sha256'])).fetchone()
            if r:detail+='; complete gzip CRC verified by indexer'
            else:
                with gzip.open(p,'rb')as f:
                    while f.read(8*1024**2):pass
                detail+='; complete gzip CRC'
        elif name.endswith('.parquet'):
            meta=pq.ParquetFile(p).metadata;detail+='; Parquet metadata, '+str(meta.num_rows)+' rows'
        elif name.endswith('.tar'):
            with tarfile.open(p,'r:')as t:
                count=sum(1 for _ in t)
            detail+='; tar headers, '+str(count)+' entries'
        status='passed';error=None
    except Exception as e:status='failed';error=type(e).__name__+': '+str(e)
    with connect()as c:c.execute('INSERT OR REPLACE INTO integrity VALUES(?,?,?,?,?,?)',(row['id'],row['sha256'],now(),status,detail,error))
    return {'id':row['id'],'source':row['source'],'status':status,'error':error}
def run(workers=2):
    init()
    with connect()as c:rows=[dict(r)for r in c.execute("SELECT f.* FROM files f LEFT JOIN integrity i ON f.id=i.file_id WHERE f.status='verified' AND (i.file_id IS NULL OR i.sha256!=f.sha256 OR i.status!='passed')")]
    failures=[]
    with concurrent.futures.ThreadPoolExecutor(workers)as ex:
        for result in ex.map(check,rows):
            if result['status']!='passed':failures.append(result)
    with connect()as c:counts={r[0]:r[1]for r in c.execute('SELECT status,count(*)FROM integrity GROUP BY status')}
    out={'updated_at':now(),'checked_this_run':len(rows),'totals':counts,'failures':failures}
    (ROOT/'catalog/integrity.json').write_text(json.dumps(out,indent=2));return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=2);a=p.parse_args();r=run(a.workers);print(json.dumps(r,indent=2));raise SystemExit(bool(r['failures']))
