"""Uniform numbering of unique inputs; four bounded workers, resumable shards."""
import argparse, json, multiprocessing, re, time
from pathlib import Path
import antpack
import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
from build import OUT,connect,copy,reader,q,log

SCHEMA=pa.schema([('input_sequence',pa.string()),('domain',pa.string()),('framework',pa.string()),
 ('cdr3_length',pa.int16()),('complete',pa.bool_()),('near_complete',pa.bool_()),
 ('quality_identity',pa.float32()),('warning',pa.string()),('first_position',pa.int16()),('last_position',pa.int16())])

def prepare():
    db=connect()
    paths=[OUT/(x+'_observations.parquet')for x in ['oas','indi_ngs','legacy','curated']]
    for p in paths:
        if not p.exists():raise RuntimeError('Missing input: '+str(p))
    # Source-provided sequence, not truncated old CDR fields. Curated fusions
    # have already been split into numbered domains with retained offsets.
    sql="SELECT DISTINCT CASE WHEN normalization='AntPack_0.3.8.6.3_imgt' THEN domain ELSE original_sequence END input_sequence FROM "+reader(paths)
    copy(db,sql,'unique_inputs.parquet')
    out=OUT/'normalization_inputs'
    if not (out/'complete.json').exists():
        if out.exists():raise RuntimeError('Incomplete partition export; inspect before retry')
        db.execute("COPY (SELECT *,hash(input_sequence)%32 shard FROM read_parquet("+q(OUT/'unique_inputs.parquet')+")) TO "+q(out)+" (FORMAT PARQUET, PARTITION_BY(shard), COMPRESSION ZSTD)")
        (out/'complete.json').write_text(json.dumps({'rows':db.execute('select count(*) from read_parquet('+q(OUT/'unique_inputs.parquet')+')').fetchone()[0]}))
    log('Prepared',json.loads((out/'complete.json').read_text()));db.close()

def worker(shard):
    out=OUT/'normalization'/('part-'+shard.name.split('=')[1]+'.parquet')
    if out.exists():return {'part':shard.name,'cached':True}
    A=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
    # Repeated numbering patterns share one framework/CDR label mask.
    masks={};total=full=0;start=time.time();w=pq.ParquetWriter(str(out)+'.tmp',SCHEMA,compression='zstd')
    for p in sorted(shard.glob('*.parquet')):
        for b in pq.ParquetFile(p).iter_batches(batch_size=4000,columns=['input_sequence']):
            seqs=b.column(0).to_pylist();valid=[i for i,s in enumerate(seqs)if s and re.fullmatch('[ACDEFGHIKLMNPQRSTVWYX]{80,1000}',s)]
            annotations=iter(A.analyze_seqs([seqs[i]for i in valid]));good=set(valid);rows=[]
            for i,s in enumerate(seqs):
                r={'input_sequence':s,'domain':None,'framework':None,'cdr3_length':None,'complete':False,'near_complete':False,'quality_identity':None,'warning':'invalid_alphabet_or_length','first_position':None,'last_position':None}
                if i in good:
                    a=next(annotations);r['quality_identity']=a[1];r['warning']=a[3]
                    if a[2]=='H' and a[1]>=0.80:
                        d,nums,lo,hi=A.trim_alignment(s,a);key=tuple(nums)
                        if key not in masks:
                            labels=A.assign_cdr_labels(nums,'H');pos=[int(re.match('[0-9]+',n)[0])for n in nums if re.match('[0-9]+',n)]
                            masks[key]=([j for j,l in enumerate(labels)if l.startswith('fmwk')],sum(l=='cdr3'for l in labels),min(pos,default=0),max(pos,default=0),all(str(n)in nums for n in [23,41,104,118]))
                        inds,c3,first,last,anchors=masks[key];fw=''.join(d[j]for j in inds)
                        usable=bool(re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{90,170}',d)and 80<=len(fw)<=105 and anchors)
                        r.update(domain=d,framework=fw,cdr3_length=c3,complete=usable and first==1 and last==128,near_complete=usable and first<=3 and last>=127,first_position=first,last_position=last)
                full+=r['complete'];rows.append(r)
            w.write_table(pa.Table.from_pylist(rows,schema=SCHEMA));total+=len(rows)
            if len(masks)>50000:masks.clear()
            (out.with_suffix('.status.json')).write_text(json.dumps({'processed':total,'complete':full,'seconds':round(time.time()-start)}))
    w.close();Path(str(out)+'.tmp').replace(out)
    return {'part':shard.name,'rows':total,'complete':full,'seconds':round(time.time()-start)}

def run():
    (OUT/'normalization').mkdir(exist_ok=True)
    shards=sorted((OUT/'normalization_inputs').glob('shard=*'))
    with multiprocessing.get_context('spawn').Pool(4)as pool:
        for r in pool.imap_unordered(worker,shards):log(r)

def extra():
    """Add adapter-recovered domains without repeating the large snapshot."""
    db=duckdb.connect();db.execute("SET memory_limit='3GB';SET threads=2")
    out=OUT/'normalization_inputs/shard=32';out.mkdir(exist_ok=True)
    p=out/'extra.parquet'
    if not p.exists():
        copy(db,"SELECT DISTINCT c.domain input_sequence FROM read_parquet("+q(OUT/'curated_observations.parquet')+") c WHERE NOT EXISTS (SELECT 1 FROM read_parquet("+q(OUT/'unique_inputs.parquet')+") u WHERE u.input_sequence=c.domain)",'normalization_inputs/shard=32/extra.parquet')
    db.close();log(worker(out))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('step',choices=['prepare','run','extra']);a=p.parse_args();globals()[a.step]()
