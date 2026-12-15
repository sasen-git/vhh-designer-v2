"""Finish the acquisition, indexing and checks as a resumable local batch job.

No scheduled task or external service is created. The initial worker PIDs are
observed, then unfinished transfers receive bounded recovery passes. A report
distinguishes completion from files that need attention.
"""
import argparse,concurrent.futures,fcntl,json,os,re,subprocess,sys,time
from collections import Counter,defaultdict
from pathlib import Path
from library import ROOT,PROJECT,connect,now,report,FLOOR
from query_library import build
from audit_library import run as audit

def alive(pid):
    try:os.kill(pid,0);return True
    except ProcessLookupError:return False

def status(phase):
    out=report()
    with connect()as c:
        rows=[dict(r)for r in c.execute('SELECT * FROM files')]
        indexed=c.execute("SELECT count(*),coalesce(sum(rows),0),coalesce(sum(bytes),0)FROM derived WHERE status='complete'").fetchone()
        checks=[tuple(r)for r in c.execute('SELECT status,count(*)FROM integrity GROUP BY status')]
    staging=defaultdict(int);groups=defaultdict(list)
    for r in rows:
        groups[r['source']].append(r);p=ROOT/'staging'/(r['id']+'.part')
        try:staging[r['source']]+=p.stat().st_size
        except FileNotFoundError:pass
    expected=sum(r['expected_bytes']or 0 for r in rows if r['status']not in ('unavailable','superseded_route'))
    text=['# Nanobody library status','',f'Updated {now()}. **{phase}**','',
      f"Verified downloads: **{out['verified_bytes']/1e9:,.2f} GB**. Partially transferred: **{sum(staging.values())/1e9:,.2f} GB**.",
      f"Published sizes in the current queue: **{expected/1e9:,.2f} GB**; some un-sized exports are additional.",
      f"Free disk: **{out['free_bytes']/1024**3:,.1f} GiB**. Minimum reserve: **{FLOOR/1024**3:,.0f} GiB**.",'',
      f"Searchable OAS records: **{indexed[1]:,}**, from {indexed[0]} completed files; {indexed[2]/1e9:.2f} GB of compressed analysis tables.",
      'Checks: '+', '.join(f'{n:,} files {s}'for s,n in checks)+'.','',
      '| Collection | Verified files | Verified GB | Partial GB | Remaining | Access gaps |',
      '|---|---:|---:|---:|---:|---:|']
    for name,items in sorted(groups.items()):
        count=Counter(r['status']for r in items);pending=sum(count[s]for s in ('pending','downloading','error','needs_attention'))
        text.append(f"| {name} | {count['verified']:,}/{len(items):,} | {sum(r['bytes']or 0 for r in items)/1e9:.3f} | {staging[name]/1e9:.3f} | {pending:,} | {count['unavailable']+count['superseded_route']} |")
    text+=['','## How to use this library','',
      '[Storage and analysis guide](../analysis/data_library/README.md). Originals are in `raw/`; source records and checksums are in `catalog/library.sqlite`.',
      'The query catalog separates `discovery_observations` from `held_out_candidates`. Candidate validation studies have not been tested for the proposed associations.',
      'Use `analysis.duckdb` to query compact Parquet files without copying the full library into memory. Equivalent CSV/XLSX exports are not pooled twice in curated views.',
      'Measurements retain their assay methods and sources. Identical sequence hashes link observations; they do not establish independent donors or clones.','',
      '## Access and completeness','',
      'This covers the checked download catalog, not every nanobody dataset that may exist worldwide. Broad archives are limited to relevant releases and accession-linked reads.',
      'ABCD full export requires a request to its maintainers. Historical sdAb-DB and iCAN services were not reachable. Unpublished proprietary sequences are not available. SNAC-DB is archived but excluded from analysis because of its additional reserved mining/AI rights.',
      'Original FASTQ files are being acquired as requested. NatiNb supplies merged reads. Raw SRA copies of the same reads are not duplicated.',
      'An external backup has not been made: the Sasen disk was not mounted. Keep the Mac awake and connected while downloads run. Interruptions are resumable.']
    problems=[r for r in rows if r['status']in ('error','needs_attention','unavailable')]
    if problems:
        text+=['','## Files needing attention','']
        for r in problems:text.append('- '+r['source']+' / '+r['relative_path']+': '+str(r['error']))
    tmp=ROOT/'STATUS.md.part';tmp.write_text('\n'.join(text)+'\n');os.replace(tmp,ROOT/'STATUS.md')
    state={'phase':phase,'updated_at':now(),'indexed_rows':indexed[1],'pending':sum(r['status']in ('pending','downloading','error','needs_attention')for r in rows),'active_partial_bytes':sum(staging.values())}
    (ROOT/'catalog/job_status.json').write_text(json.dumps(state,indent=2));return state

def run_command(args,label):
    with (ROOT/'catalog'/f'{label}.log').open('a')as f:
        return subprocess.Popen([sys.executable,*args],cwd=PROJECT,stdout=f,stderr=subprocess.STDOUT)

def refresh(phase,do_audit=False):
    try:build()
    except Exception as e:print('Query catalog refresh deferred:',type(e).__name__,str(e),flush=True)
    if do_audit:audit(2)
    return status(phase)

def main():
    p=argparse.ArgumentParser();p.add_argument('--observe-pids');a=p.parse_args()
    with (ROOT/'catalog/maintenance.lock').open('a')as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise SystemExit('A library maintenance job is already active')
        pids=json.loads(Path(a.observe_pids).read_text())if a.observe_pids else []
        tick=0
        while any(alive(pid)for pid in pids):
            refresh('Downloads running',do_audit=tick%10==0);tick+=1;time.sleep(30)
        for recovery in range(3):
            with connect()as c:sources=[r[0]for r in c.execute("SELECT DISTINCT source FROM files WHERE status IN ('pending','downloading','error')")]
            priorities={'oas_nano':0,'indi2':1,'ena_fastq':2}
            sources.sort(key=lambda s:(priorities.get(s,3),s))
            if not sources:break
            # Bound simultaneous source groups; each transfer retains its file lock.
            def recover(source):
                workers=12 if source=='oas_nano'else 8 if source=='indi2'else 4 if source=='ena_fastq'else 2
                return run_command(['analysis/data_library/library.py','download','--source',source,'--workers',str(workers),'--public-drive'],'recovery_'+source).wait()
            with concurrent.futures.ThreadPoolExecutor(4)as pool:
                futures=[pool.submit(recover,s)for s in sources]
                while not all(f.done()for f in futures):refresh('Recovering remaining downloads');time.sleep(30)
                for f in futures:f.result()
        # Index all newly completed repertoire units, even when the original watcher ended.
        indexer=run_command(['analysis/data_library/index_oas.py','--workers','2'],'final_oas_index')
        while indexer.poll()is None:refresh('Finishing analysis tables');time.sleep(30)
        curator=run_command(['analysis/data_library/index_curated.py'],'final_curated_index')
        while curator.poll()is None:status('Finishing curated tables');time.sleep(10)
        integrity=audit(2);build()
        with connect()as c:
            pending=c.execute("SELECT count(*)FROM files WHERE status IN ('pending','downloading','error','needs_attention')").fetchone()[0]
            unindexed=c.execute("SELECT count(*)FROM files f LEFT JOIN derived d ON d.file_id=f.id AND d.raw_sha256=f.sha256 AND d.status='complete' WHERE f.source='oas_nano'AND f.status='verified'AND d.file_id IS NULL").fetchone()[0]
        complete=not(pending or unindexed or integrity['failures'] or indexer.returncode or curator.returncode)
        status('Accessible catalog downloaded and checked; access gaps listed below'if complete else 'Finished available work; unresolved items need attention')
        raise SystemExit(0 if complete else 1)

if __name__=='__main__':main()
