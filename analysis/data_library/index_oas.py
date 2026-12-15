"""Stream OAS files into compact analysis tables without testing held-out hypotheses."""
import argparse,concurrent.futures,csv,gzip,hashlib,json,os,shutil,time,fcntl
from pathlib import Path
import pyarrow as pa
import pyarrow.csv as pacsv
import pyarrow.parquet as pq
from library import ROOT,FLOOR,connect,now

VERSION='oas-core-v1'
CORE=['sequence_id','sequence','sequence_aa','productive','complete_vdj','stop_codon','vj_in_frame','v_frameshift','v_call','v_call_species','v_call_species_matches_organism','v_call_2','v_call_3','v_support','v_support_secondary','v_support_2','v_support_3','v_identity','d_call','d_call_species','j_call','j_call_species','j_call_species_matches_organism','j_identity','fwr1_aa','cdr1_aa','fwr2_aa','cdr2_aa','fwr3_aa','cdr3_aa','fwr4_aa','junction_aa','junction_aa_length','Redundancy','ANARCII_numbering','tetrad_residues','ANARCII_status']

def digest_sequence(s):
    # Preserve ambiguous symbols and gaps. Case/whitespace normalization only.
    return hashlib.sha256(''.join(s.split()).upper().encode()).digest() if s else None

def init():
    with connect() as c:c.execute('''CREATE TABLE IF NOT EXISTS derived (
      file_id TEXT PRIMARY KEY, version TEXT NOT NULL, raw_sha256 TEXT NOT NULL,
      path TEXT NOT NULL, rows INTEGER, bytes INTEGER, status TEXT, qc_json TEXT,
      indexed_at TEXT)''')

def index_file(row):
    directory=ROOT/'derived'/VERSION;directory.mkdir(parents=True,exist_ok=True)
    with (directory/(row['id']+'.lock')).open('a')as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return None
        return _index_file(row)

def _index_file(row):
    row=dict(row);src=ROOT/row['local_path'];dest=ROOT/'derived'/VERSION/(row['id']+'.parquet');tmp=dest.with_suffix('.parquet.part');meta=dest.with_suffix('.metadata.json')
    with connect() as c:
        old=c.execute('SELECT * FROM derived WHERE file_id=?',(row['id'],)).fetchone()
    if old and old['status']=='complete' and old['raw_sha256']==row['sha256'] and old['version']==VERSION and dest.exists():return None
    if shutil.disk_usage(ROOT).free<FLOOR+2*row['bytes']:raise OSError('Free-space reserve reached during indexing')
    dest.parent.mkdir(parents=True,exist_ok=True)
    with gzip.open(src,'rt') as f:
        metadata=json.loads(f.readline());header=next(csv.reader(f))
    columns=[c for c in CORE if c in header]
    if not {'sequence','sequence_aa','cdr3_aa','ANARCII_numbering'}<=set(columns):raise ValueError('Missing required full-sequence/numbering columns')
    n=0;missing_aa=0;missing_nt=0;missing_cdr3=0;writer=None
    try:
        with pa.input_stream(str(src),compression='gzip') as stream:
            reader=pacsv.open_csv(stream,read_options=pacsv.ReadOptions(skip_rows=1,block_size=8*1024**2,use_threads=False),convert_options=pacsv.ConvertOptions(include_columns=columns,column_types={c:pa.string()for c in columns},strings_can_be_null=False))
            for batch in reader:
                if shutil.disk_usage(ROOT).free<FLOOR:raise OSError('Free-space reserve reached during indexing')
                table=pa.Table.from_batches([batch]);aa=table['sequence_aa'].to_pylist();nt=table['sequence'].to_pylist();loops=table['cdr3_aa'].to_pylist();m=len(aa)
                missing_aa+=sum(not s for s in aa);missing_nt+=sum(not s for s in nt);missing_cdr3+=sum(not s for s in loops)
                table=table.append_column('aa_sha256',pa.array([digest_sequence(s)for s in aa],type=pa.binary(32)))
                table=table.append_column('nt_sha256',pa.array([digest_sequence(s)for s in nt],type=pa.binary(32)))
                table=table.append_column('source_row',pa.array(range(n,n+m),type=pa.int64()))
                for name,value in [('source_file_id',row['id']),('study_accession',row['study']),('run_accession',metadata.get('Run')),('species',metadata.get('Species')),('subject_label',metadata.get('Subject')),('primer',metadata.get('Primer')),('validation_role',row['validation_role'])]:table=table.append_column(name,pa.array([value]*m,type=pa.string()))
                if writer is None:writer=pq.ParquetWriter(tmp,table.schema,compression='zstd',compression_level=3,use_dictionary=['source_file_id','study_accession','run_accession','species','subject_label','primer','validation_role','v_call','j_call','tetrad_residues','productive'],write_statistics=True)
                writer.write_table(table,row_group_size=65536);n+=m
        if writer:writer.close();writer=None
        expected=int(metadata['Unique sequences'])
        if n!=expected:raise ValueError(f'Provider row count mismatch: {n} versus {expected}')
        if pq.ParquetFile(tmp).metadata.num_rows!=n:raise ValueError('Parquet row count mismatch')
        os.replace(tmp,dest);meta.write_text(json.dumps(metadata,indent=2))
        qc={'provider_rows':expected,'missing_aa':missing_aa,'missing_native_nt':missing_nt,'missing_cdr3':missing_cdr3,'columns':columns,'full_numbering_preserved':True,'gzip_crc':'passed while reading complete file','hypothesis_outcomes_tested':False}
        with connect() as c:c.execute('INSERT OR REPLACE INTO derived VALUES(?,?,?,?,?,?,?,?,?)',(row['id'],VERSION,row['sha256'],str(dest.relative_to(ROOT)),n,dest.stat().st_size,'complete',json.dumps(qc),now()))
        return {'file':row['relative_path'],'rows':n,'bytes':dest.stat().st_size}
    except Exception:
        if writer:writer.close()
        tmp.unlink(missing_ok=True)
        raise

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--watch',action='store_true');ap.add_argument('--workers',type=int,default=2);args=ap.parse_args();init()
    while True:
        with connect() as c:rows=[dict(r) for r in c.execute("SELECT f.* FROM files f LEFT JOIN derived d ON f.id=d.file_id WHERE f.source='oas_nano' AND f.status='verified' AND (d.file_id IS NULL OR d.raw_sha256!=f.sha256 OR d.version!=?) ORDER BY f.bytes",(VERSION,))]
        failures=[]
        with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
            tasks={pool.submit(index_file,r):r for r in rows}
            for f in concurrent.futures.as_completed(tasks):
                try:
                    result=f.result()
                    if result:print(json.dumps(result),flush=True)
                except Exception as e:failures.append({'id':tasks[f]['id'],'error':type(e).__name__+': '+str(e)})
        if failures:(ROOT/'catalog/index_errors.json').write_text(json.dumps(failures,indent=2));print('INDEX ERRORS',json.dumps(failures),flush=True);return
        with connect() as c:pending=c.execute("SELECT count(*) FROM files WHERE source='oas_nano' AND status!='verified'").fetchone()[0]
        if not args.watch or pending==0:return
        time.sleep(20)

if __name__=='__main__':main()
