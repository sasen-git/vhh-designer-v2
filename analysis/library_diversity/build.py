"""Provenance-preserving V-domain inventory. Raw records are never removed.

All expensive outputs are resumable, immutable snapshot products. Sequence
identity is exact AA identity; clustering is a separate, explicitly heuristic layer.
"""
import argparse, csv, hashlib, json, os, re, sqlite3, sys, time, fcntl
from pathlib import Path
import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

PROJECT = Path(__file__).resolve().parents[2]
LIB = PROJECT / 'data_library'
OUT = LIB / 'derived/crossdb-v1'
sys.path.insert(0, str(PROJECT / 'analysis/data_library'))
from query_library import active_delta_paths

def q(x): return "'" + str(x).replace("'", "''") + "'"
def log(*x): print(time.strftime('%H:%M:%S'), *x, flush=True)
def connect():
    OUT.mkdir(parents=True, exist_ok=True)
    if __import__('shutil').disk_usage(OUT).free < 170 * 1024**3:
        raise RuntimeError('Free space below analysis reserve')
    db = duckdb.connect(str(OUT / 'work.duckdb'))
    db.execute("SET memory_limit='8GB'; SET threads=4; SET preserve_insertion_order=false")
    db.execute('SET temp_directory=' + q(OUT / 'spill'))
    return db

def snapshot():
    p=OUT/'input_snapshot.json'
    if p.exists(): return json.loads(p.read_text())
    c=sqlite3.connect(LIB/'catalog/library.sqlite');c.row_factory=sqlite3.Row
    files=[dict(r) for r in c.execute("SELECT * FROM files WHERE status='verified'")]
    oas=[dict(r) for r in c.execute("SELECT d.*,f.study,f.local_path raw_path FROM derived d JOIN files f ON d.file_id=f.id WHERE d.status='complete' AND d.raw_sha256=f.sha256")]
    indi={}
    for f in files:
        if f['source']=='indi2' and re.search(r'/_delta_log/\d{20}\.json$',f['relative_path']):
            table=f['relative_path'].split('/_delta_log/')[0]
            if table in indi:continue
            active,version=active_delta_paths(LIB/'raw/indi2'/table)
            indi[table]={'version':version,'paths':[str(LIB/'raw/indi2'/table/a)for a in active]}
    s={'created_at':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'oas':oas,'indi':indi,
       'curated':json.loads((LIB/'catalog/curated_index.json').read_text()),'files':files}
    p.write_text(json.dumps(s,indent=2));return s

def reader(paths,hive=False):
    return 'read_parquet(['+','.join(q(p)for p in paths)+'],union_by_name=true,hive_partitioning='+str(hive).lower()+')'

def copy(db,sql,name):
    p=OUT/name
    with open(str(p)+'.lock','a')as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if p.exists(): log('Reusing',name);return
        tmp=p.with_suffix(p.suffix+'.tmp')
        log('Writing',name)
        db.execute('COPY ('+sql+') TO '+q(tmp)+" (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 100000)")
        tmp.replace(p);log('Finished',name,p.stat().st_size)

def native():
    s=snapshot();db=connect()
    reg=['fwr1_aa','cdr1_aa','fwr2_aa','cdr2_aa','fwr3_aa','cdr3_aa','fwr4_aa']
    domain='upper('+ ' || '.join("coalesce("+r+",'')"for r in reg)+')'
    fw="upper(coalesce(fwr1_aa,'') || coalesce(fwr2_aa,'') || coalesce(fwr3_aa,'') || coalesce(fwr4_aa,''))"
    common=f"{domain} domain, {fw} framework, length(cdr3_aa)::SMALLINT cdr3_length, "
    qual="regexp_full_match(domain,'[ACDEFGHIKLMNPQRSTVWY]{90,170}') AND length(fwr1_aa)>=20 AND length(fwr4_aa)>=10 AND length(framework) BETWEEN 80 AND 105"
    paths=[LIB/r['path']for r in s['oas']]
    copy(db,f"SELECT 'OAS-nano' source, source_file_id file_id, source_row record_row, NULL::VARCHAR member, study_accession study, run_accession run, upper(sequence_aa) original_sequence, {common} ({qual} AND complete_vdj='T' AND productive='T') eligible, 'provider_imgt_regions' normalization FROM {reader(paths)}",'oas_observations.parquet')
    table=next(v for k,v in s['indi'].items()if k.endswith('unpaired_ngs/annotated_reads'))
    # File + native header is an unambiguous retrievable source reference.
    copy(db,f"SELECT 'INDI2' source, filename file_id, NULL::BIGINT record_row, sequence_header member, bioproject study, regexp_extract(sequence_header,'([SED]RR[0-9]+)',1) run, upper(sequence_aa) original_sequence, {common} ({qual} AND complete_vdj AND productive AND numbering_scheme='imgt') eligible, 'provider_imgt_regions' normalization FROM read_parquet([{','.join(q(p)for p in table['paths'])}],hive_partitioning=true,filename=true)",'indi_ngs_observations.parquet')
    for name in ['oas','indi_ngs']:
        p=OUT/(name+'_observations.parquet')
        log(name,db.execute('SELECT count(*), count(*) FILTER(WHERE eligible),approx_count_distinct(domain) FROM read_parquet('+q(p)+')').fetchone())
    db.close()

def legacy():
    db=connect()
    # aa_v_full contains insertions; the historical cdr3 column does not.
    # It is deliberately not used to reconstruct the full sequence.
    paths=sorted((PROJECT/'.cache/pattern_mining/input').glob('*.csv'))
    sql="SELECT 'Legacy library' source, filename file_id, NULL::BIGINT record_row, ids member, regexp_extract(ids,'(PRJ[A-Z]+[0-9]+)',1) study, regexp_extract(ids,'([SED]RR[0-9]+)',1) run, upper(aa_v_full) original_sequence, upper(aa_v_full) domain, upper(concat(fr1,fr2,fr3,fr4)) framework, (length(aa_v_full)-length(concat(fr1,fr2,fr3,fr4,cdr1,cdr2)))::SMALLINT cdr3_length, (lower(valid)='true' AND regexp_full_match(upper(aa_v_full),'[ACDEFGHIKLMNPQRSTVWY]{90,170}') AND length(fr1)>=20 AND length(fr4)>=10 AND length(framework) BETWEEN 80 AND 105) eligible, 'legacy_full_variable_domain' normalization FROM read_csv(["+','.join(q(p)for p in paths)+"],header=true,all_varchar=true,filename=true,union_by_name=true,max_line_size=2000000)"
    copy(db,sql,'legacy_observations.parquet');db.close()

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('step',choices=['native','legacy']);args=a.parse_args()
    globals()[args.step]()
