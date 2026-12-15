"""Verify every full-database edge/bucket and export portable Parquet edges."""
import json,time,hashlib
from pathlib import Path
import numpy as np,pandas as pd,duckdb,pyarrow as pa,pyarrow.parquet as pq
from Bio.Align import substitution_matrices
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1';R=Path(__file__).resolve().parent/'results'
def log(x):print(time.strftime('%H:%M:%S'),x,flush=True)
dt=np.dtype([('a','<u4'),('b','<u4'),('distance','u1'),('penalty2','<i2')]);ed=np.memmap(D/'full_edges_r2.bin',dtype=dt,mode='r');md=np.dtype([('centre','<u4'),('distance','u1'),('penalty2','<i2')]);buckets=[np.memmap(D/f'full_buckets_r{r}.bin',dtype=md,mode='r')for r in [1,2]]
m=substitution_matrices.load('BLOSUM62');matrix=np.zeros((256,256),np.int16)
for a in 'ACDEFGHIKLMNPQRSTVWY':
 for b in 'ACDEFGHIKLMNPQRSTVWY':matrix[ord(a),ord(b)]=int(m[a,a]+m[b,b]-2*m[a,b])
c=duckdb.connect();c.execute("SET memory_limit='3GB';SET threads=2")
audit=pd.read_csv(D/'full_edges_r2.bin.audit.tsv',sep='\t').set_index('length');lengths=c.execute(f"SELECT DISTINCT cdr3_length FROM read_parquet('{D}/nodes.parquet') ORDER BY 1").fetchall();offset=0;checkednodes=0
out=D/'full_edges_r2.parquet';writer=None
for (L,)in lengths:
    nodes=c.execute(f"SELECT node_id,cdr3 FROM read_parquet('{D}/nodes.parquet') WHERE cdr3_length={L} ORDER BY node_id").df();start=int(nodes.node_id.min());n=len(nodes)
    assert np.array_equal(nodes.node_id,np.arange(start,start+n));chars=np.array(nodes.cdr3.to_numpy(),dtype=f'S{L}').view('u1').reshape(n,L)
    for radius,mem in zip([1,2],buckets):
        for lo in range(start,start+n,100000):
            hi=min(start+n,lo+100000);part=mem[lo:hi];assert ((part['centre']>=start)&(part['centre']<start+n)).all();assert (mem['centre'][part['centre']]==part['centre']).all()
            a=chars[lo-start:hi-start];b=chars[part['centre']-start];dist=(a!=b).sum(1);pen=matrix[a,b].sum(1)
            assert np.array_equal(dist,part['distance'])and np.array_equal(pen,part['penalty2'])and (dist<=radius).all()
    count=int(audit.loc[L,['edges1','edges2']].sum())if L in audit.index else 0
    for lo in range(offset,offset+count,250000):
        part=ed[lo:min(offset+count,lo+250000)];assert ((part['a']>=start)&(part['b']<start+n)&(part['a']<part['b'])).all()
        a=chars[part['a']-start];b=chars[part['b']-start];dist=(a!=b).sum(1);pen=matrix[a,b].sum(1)
        assert np.array_equal(dist,part['distance'])and np.array_equal(pen,part['penalty2'])and ((dist>=1)&(dist<=2)).all()
        table=pa.table({'cdr3_length':np.full(len(part),L,np.int16),'node_a':np.array(part['a']),'node_b':np.array(part['b']),'substitutions':np.array(part['distance']),'blosum_penalty2':np.array(part['penalty2'])})
        if writer is None:writer=pq.ParquetWriter(out,table.schema,compression='zstd')
        writer.write_table(table)
    offset+=count;checkednodes+=n;log(f'Verified length {L}: {n:,} nodes, {count:,} edges')
assert offset==len(ed)and checkednodes==len(buckets[0]);writer.close()
result={'all_full_edges_verified':len(ed),'all_nodes_verified_at_both_radii':checkednodes,'same_length_verified':True,'hamming_counts_verified':True,'BLOSUM_penalties_verified':True,'all_bucket_members_within_stated_centre_radius':True,'centre_members_do_not_chain':True,'binary_edge_bytes':dt.itemsize,'portable_edge_parquet':str(out.relative_to(ROOT))}
(R/'full_search_verification.json').write_text(json.dumps(result,indent=2));log(result)
