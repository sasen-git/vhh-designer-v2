import gzip,hashlib,importlib.util,json,sys,threading
from pathlib import Path
import pytest

sys.path.insert(0,str(Path(__file__).parent))
import library as lib
from index_oas import digest_sequence

@pytest.fixture
def isolated(tmp_path,monkeypatch):
    monkeypatch.setattr(lib,'ROOT',tmp_path);monkeypatch.setattr(lib,'FLOOR',0)
    monkeypatch.setattr(lib.time,'sleep',lambda _:None)
    return tmp_path

def record(content,source='test',path='file.bin',checksum=None):
    lib.register([{'id':source,'source':source,'relative_path':path,'source_url':'https://example.org/'+source,'expected_bytes':len(content),'expected_checksum':checksum}])
    with lib.connect() as c:return dict(c.execute('SELECT * FROM files WHERE id=?',(source,)).fetchone())

class Response:
    def __init__(self,body,status=200,headers=None):
        self.body=body;self.status_code=status;self.headers={'Content-Length':str(len(body)),**(headers or {})};self.raw=self
    def __enter__(self):return self
    def __exit__(self,*args):pass
    def raise_for_status(self):pass
    def stream(self,amt,decode_content):
        assert decode_content is False
        yield self.body

def test_resume_range_ignored_restarts_instead_of_appending(isolated,monkeypatch):
    body=b'correct complete bytes';r=record(body);p=isolated/'staging';p.mkdir();(p/'test.part').write_bytes(b'wrong prefix')
    monkeypatch.setattr(lib.requests,'get',lambda *a,**kw:Response(body))
    assert lib.download(r)['status']=='verified'
    assert (isolated/'raw/test/file.bin').read_bytes()==body

def test_valid_range_and_provider_checksum(isolated,monkeypatch):
    body=b'correct complete bytes';r=record(body,checksum='md5:'+hashlib.md5(body).hexdigest());p=isolated/'staging';p.mkdir();(p/'test.part').write_bytes(body[:5])
    monkeypatch.setattr(lib.requests,'get',lambda *a,**kw:Response(body[5:],206,{'Content-Range':f'bytes 5-{len(body)-1}/{len(body)}'}))
    assert lib.download(r)['status']=='verified'
    assert (isolated/'raw/test/file.bin').read_bytes()==body

def test_gzip_wire_bytes_remain_compressed(isolated,monkeypatch):
    body=gzip.compress(b'a,b\n1,2\n');r=record(body,path='data.csv.gz')
    monkeypatch.setattr(lib.requests,'get',lambda *a,**kw:Response(body,headers={'Content-Encoding':'gzip','Content-Type':'text/csv'}))
    assert lib.download(r)['status']=='verified'
    assert (isolated/'raw/test/data.csv.gz').read_bytes()==body

def test_file_dedup_keeps_two_sources_and_one_object(isolated):
    body=b'same bytes';r1=record(body,'one');r2=record(body,'two');p=isolated/'a';p.write_bytes(body);lib.adopt(r1,p);p.write_bytes(body);lib.adopt(r2,p)
    a=isolated/'raw/one/file.bin';b=isolated/'raw/two/file.bin'
    assert a.stat().st_ino==b.stat().st_ino
    with lib.connect() as c:assert c.execute("SELECT count(*) FROM files WHERE status='verified'").fetchone()[0]==2

def test_bad_checksum_never_becomes_verified(isolated,monkeypatch):
    body=b'bad';r=record(body,checksum='md5:'+hashlib.md5(b'good').hexdigest());monkeypatch.setattr(lib.requests,'get',lambda *a,**kw:Response(body))
    assert lib.download(r)['status']=='error'
    assert not (isolated/'raw/test/file.bin').exists()

def test_concurrent_duplicate_download_is_locked(isolated,monkeypatch):
    body=b'content';r=record(body);entered=threading.Event();release=threading.Event()
    class Blocking(Response):
        def stream(self,*a,**kw):entered.set();release.wait(3);yield self.body
    monkeypatch.setattr(lib.requests,'get',lambda *a,**kw:Blocking(body));thread=threading.Thread(target=lib.download,args=(r,));thread.start();assert entered.wait(2)
    assert lib.download(r)['status']=='busy in another worker';release.set();thread.join(3)
    assert (isolated/'raw/test/file.bin').read_bytes()==body

def test_paths_and_sequence_identity():
    with pytest.raises(ValueError):lib.safe_path('../outside')
    with pytest.raises(ValueError):lib.safe_path('/absolute')
    assert digest_sequence('ac d')==digest_sequence('ACD')
    assert digest_sequence('AC-D')!=digest_sequence('ACD')
    assert digest_sequence('ACX')!=digest_sequence('ACA')
    assert digest_sequence('') is None

def test_interrupted_transfer_keeps_resuming_when_progressing(isolated,monkeypatch):
    body=b'abcdefghi';r=record(body);calls=[]
    class Interrupted(Response):
        def stream(self,*a,**kw):
            yield self.body
            raise OSError('Connection cut short')
    def get(*args,**kwargs):
        start=int(kwargs['headers'].get('Range','bytes=0-')[6:-1]);calls.append(start)
        headers={'Content-Range':f'bytes {start}-8/9'}
        if start<8:return Interrupted(body[start:start+1],206,headers)
        return Response(body[8:],206,headers)
    monkeypatch.setattr(lib.requests,'get',get)
    assert lib.download(r)['status']=='verified'
    assert len(calls)==9 and (isolated/'raw/test/file.bin').read_bytes()==body
