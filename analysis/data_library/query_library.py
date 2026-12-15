"""Build a small DuckDB catalog over local Parquet, without copying the corpus.

INDI2 views appear only when all active files in a complete Delta snapshot have
been verified. Unsupported Delta features fail closed. Held-out OAS observations
are deliberately excluded from the default discovery view.
"""
import argparse, json, re
from pathlib import Path
from urllib.parse import unquote
import duckdb
from library import ROOT, connect, now, safe_path

def active_delta_paths(root):
    root=Path(root); log=root/'_delta_log'
    versions=sorted((int(p.stem),p) for p in log.glob('*.json') if re.fullmatch(r'\d{20}',p.stem))
    if not versions or [n for n,p in versions]!=list(range(versions[-1][0]+1)):
        raise ValueError('Complete transaction history from version zero is required; checkpoints alone are not supported')
    active={}
    for _,p in versions:
        for line in p.read_text().splitlines():
            action=json.loads(line)
            if 'protocol' in action:
                protocol=action['protocol']
                if protocol.get('minReaderVersion',1)>1 or protocol.get('readerFeatures'):
                    raise ValueError('Unsupported Delta reader protocol')
            if 'metaData' in action:
                cfg=action['metaData'].get('configuration',{})
                if cfg.get('delta.columnMapping.mode','none')!='none':raise ValueError('Unsupported Delta column mapping')
            if 'remove' in action:active.pop(safe_path(unquote(action['remove']['path'])),None)
            if 'add' in action:
                a=action['add']
                if a.get('deletionVector'):raise ValueError('Unsupported Delta deletion vector')
                active[safe_path(unquote(a['path']))]=a
    return active,versions[-1][0]

def sql_string(s):return "'"+str(s).replace("'","''")+"'"
def ident(s):return '"'+s.replace('"','""')+'"'
def parquet_view(db,name,paths,hive=False):
    if not paths:return False
    db.execute('CREATE OR REPLACE VIEW '+ident(name)+' AS SELECT * FROM read_parquet(['+','.join(sql_string(str(p)) for p in paths)+'],union_by_name=true,filename=true,hive_partitioning='+str(hive).lower()+')')
    return True

def curated_paths(root):
    """Only the indexer's declared snapshot, never sync/backup copies."""
    root=Path(root)
    manifest=root/'catalog/curated_index.json'
    if not manifest.exists():return []
    tables=json.loads(manifest.read_text()).get('tables',{})
    paths=[]
    for name,entry in sorted(tables.items()):
        path=root/safe_path(entry['path'])
        if not path.is_file():raise ValueError('Missing declared curated table: '+str(path))
        paths.append((name,path))
    return paths

def build():
    out=ROOT/'catalog/analysis.duckdb';db=duckdb.connect(str(out));db.execute("SET memory_limit='2GB'");db.execute('SET threads=2')
    for (name,) in db.execute("SELECT view_name FROM duckdb_views() WHERE schema_name='main' AND NOT internal").fetchall():db.execute('DROP VIEW '+ident(name))
    with connect() as c:
        files=[dict(r)for r in c.execute('SELECT * FROM files')]
        indexed=[dict(r)for r in c.execute("SELECT d.*,f.validation_role FROM derived d JOIN files f ON d.file_id=f.id WHERE d.status='complete' AND d.raw_sha256=f.sha256")]
    manifest={'updated_at':now(),'database':str(out),'oas_indexed_files':len(indexed),'oas_indexed_rows':sum(r['rows']for r in indexed),'views':{},'indi_snapshots':[]}
    for name,rows in [('oas_all_observations',indexed),('discovery_observations',[r for r in indexed if r['validation_role']=='previously_analyzed_study']),('held_out_candidates',[r for r in indexed if r['validation_role']!='previously_analyzed_study'])]:
        if parquet_view(db,name,[ROOT/r['path']for r in rows]):manifest['views'][name]={'files':len(rows),'rows':sum(r['rows']for r in rows)}
    # Table families, not an indiscriminate glob over historical Delta shards.
    indi=[r for r in files if r['source']=='indi2'];by_path={r['relative_path']:r for r in indi}
    tables=sorted({r['relative_path'].split('/_delta_log/')[0]for r in indi if '/_delta_log/'in r['relative_path']})
    for table in tables:
        result={'table':table,'status':'not_ready'};manifest['indi_snapshots'].append(result)
        logs=[r for r in indi if r['relative_path'].startswith(table+'/_delta_log/') and re.search(r'/\d{20}\.json$',r['relative_path'])]
        if any(r['status']!='verified'for r in logs):result['reason']='Transaction logs still downloading';continue
        try:active,version=active_delta_paths(ROOT/'raw/indi2'/table)
        except ValueError as e:result['reason']=str(e);continue
        active_rows=[by_path.get(table+'/'+p)for p in active]
        missing=[p for p,r in zip(active,active_rows)if not r or r['status']!='verified']
        result.update(version=version,active_files=len(active),missing_files=len(missing))
        if missing:result['reason']='Active Parquet files still downloading';continue
        name='indi_'+re.sub(r'[^a-zA-Z0-9]+','_',table.split('/',1)[1]).strip('_')
        if parquet_view(db,name,[ROOT/r['local_path']for r in active_rows],hive=True):result.update(status='ready',view=name)
    for table,f in curated_paths(ROOT):
        name='curated_'+re.sub('[^a-zA-Z0-9_]','_',table)
        parquet_view(db,name,[f]);manifest['views'][name]={'path':str(f)}
    db.close();(ROOT/'catalog/query_catalog.json').write_text(json.dumps(manifest,indent=2));return manifest

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--sql');a=p.parse_args()
    if a.sql:
        with duckdb.connect(str(ROOT/'catalog/analysis.duckdb'),read_only=True) as db:
            db.execute("SET memory_limit='2GB'");db.execute('SET threads=2');print(db.execute(a.sql).fetchdf().to_string(index=False))
    else:print(json.dumps(build(),indent=2))
