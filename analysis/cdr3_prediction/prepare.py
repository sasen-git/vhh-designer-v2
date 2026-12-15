"""Study-balanced canonical-domain sample and strictly non-CDR3 predictors."""
import collections, gzip, hashlib, json, os, re, shutil, time
from pathlib import Path
import antpack
import duckdb
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
OUT = ROOT / 'data_library/derived/cdr3-prediction-v1'
BASE = ROOT / 'data_library/derived/crossdb-v1'
AA = 'ACDEFGHIKLMNPQRSTVWY'
ENC = {a:i+1 for i,a in enumerate(AA)}
HALL = [42,49,50,52]
VERNIER = [2,4,41,47,52,66,67,68,69,71,76,78,82,87,89,91,94]
FW = list(range(1,27))+list(range(39,56))+list(range(66,105))+list(range(118,129))
CDR12 = list(range(27,39))+list(range(56,66))
POS = sorted(FW+CDR12)
MERGE = {'PRJNA1148326':'Wang_Zhang','PRJNA1291406':'Wang_Zhang',
         'PRJNA638614':'Hanke','PRJNA814713':'Hanke'}

def programme(s): return MERGE.get(s,s)
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)

def sample():
    if (OUT/'sample.parquet').exists(): return
    if shutil.disk_usage(OUT).free < 170*1024**3: raise RuntimeError('Free-space reserve')
    c=duckdb.connect();c.execute(f"SET threads=4; SET memory_limit='6GB'; SET max_temp_directory_size='12GB'; SET temp_directory='{OUT}/tmp'")
    links=str(BASE/'sequence_studies.parquet')
    log('Selecting up to 50,000 SHA256-min domains per study')
    c.execute(f"CREATE TEMP TABLE selected AS SELECT study, unnest(arg_min(sequence_id,sequence_id,50000)) sequence_id FROM read_parquet('{links}') GROUP BY study")
    c.execute("CREATE TEMP TABLE ids AS SELECT DISTINCT sequence_id FROM selected")
    c.execute(f"CREATE TEMP TABLE all_links AS SELECT sequence_id,list(DISTINCT study ORDER BY study) studies FROM read_parquet('{links}') JOIN ids USING(sequence_id) GROUP BY sequence_id")
    c.execute(f"COPY (SELECT s.*,l.studies FROM read_parquet('{BASE}/sequences.parquet') s JOIN all_links l USING(sequence_id)) TO '{OUT}/sample.parquet' (FORMAT parquet, COMPRESSION zstd)")
    log(f'Sampled {c.execute("select count(*) from all_links").fetchone()[0]} full domains')

def references(x):
    rows=json.loads((ROOT/'analysis/association_atlas/references/translated.json').read_text())['functional_references']
    v=np.array([[ENC.get(a,0) for a in r['aa'][:104]] for r in rows],np.uint8)
    vp=np.array([p for p in FW if p<=104 and np.all(v[:,p-1]>0)])
    dist=np.zeros((len(x),len(v)),np.uint8)
    for p in vp: dist+=((x[:,p-1,None]!=v[None,:,p-1]) & (x[:,p-1,None]>0)).astype(np.uint8)
    best=dist.min(1);ties=dist==best[:,None]
    vcall=dist.argmin(1);coverage=np.sum(x[:,vp-1]>0,axis=1)/len(vp)
    path=next((ROOT/'.venv/lib').glob('python*/site-packages/antpack/vj_tools/consensus_data/alpaca_imgt_IGHJ_2025-03-14.fa.gz'))
    jrows=[r.splitlines() for r in gzip.open(path,'rt').read().split('>')[1:]]
    tails=[]
    for r in jrows:
        seq=''.join(r[1:]).replace('-','');tail=seq[seq.index('W'):];tails.append(tail.ljust(11,'-'))
    j=np.array([[ENC.get(a,0) for a in tail] for tail in tails],np.uint8)
    common=np.flatnonzero(np.all(j>0,axis=0));jd=np.zeros((len(x),len(j)),np.uint8)
    for k in common: jd+=((x[:,117+k,None]!=j[None,:,k]) & (x[:,117+k,None]>0)).astype(np.uint8)
    jbits=np.packbits(jd==jd.min(1)[:,None],axis=1).ravel()
    # Store full positions only to support later target-masked ancestry diagnostics.
    np.savez_compressed(OUT/'reference_arrays.npz',v=v,v_positions=vp,j=j,j_positions=common+118)
    return np.column_stack([vcall,best,ties.sum(1),coverage,jbits,jd.min(1)]), {
        'v_names':[r['name'] for r in rows], 'j_names':[r[0] for r in jrows],
        'v_positions':vp.tolist(),'j_positions':(common+118).tolist(),
        'unique_v_assignment_fraction':float(np.mean(ties.sum(1)==1)),
        'note':'Alpaca framework nearest-reference proxies. Ties use deterministic first reference plus tie count; not true germline calls.'}

def encode():
    if (OUT/'features.npz').exists(): return
    t=pq.read_table(OUT/'sample.parquet').to_pydict();n=len(t['sequence_id'])
    ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
    x=np.zeros((n,128),np.uint8);props=np.zeros((n,20),np.float32)
    ys=np.zeros(n,np.int16);keep=np.ones(n,bool);stats=collections.Counter();cd1=[];cd2=[];cd3=[];studies=[];programmes=[];ids=[]
    propnames=[f'CDR{k}_{p}' for k in (1,2) for p in ('length','insertions','charge','cys_count','aromatic_fraction','hydrophobic_fraction','gly_fraction','pro_fraction','his_fraction','acidic_fraction')]
    for start in range(0,n,5000):
        seqs=t['sequence_aa'][start:start+5000]
        for i,(seq,a) in enumerate(zip(seqs,ann.analyze_seqs(seqs)),start):
            domain,nums,_,_=ann.trim_alignment(seq,a);labels=ann.assign_cdr_labels(nums,'H')
            loops=[''.join(aa for aa,label in zip(domain,labels) if label==f'cdr{k}') for k in (1,2,3)]
            fw=''.join(aa for aa,label in zip(domain,labels) if label.startswith('fmwk'))
            mismatch=domain!=seq or fw!=t['framework_aa'][i] or len(loops[2])!=t['cdr3_length'][i]
            pgms={programme(s) for s in t['studies'][i]}
            bad= mismatch or len(pgms)!=1 or not all(loops)
            keep[i]=not bad;stats['numbering_mismatch']+=mismatch;stats['multiple_programmes']+=len(pgms)!=1;stats['empty_loop']+=not all(loops)
            studies.append('|'.join(t['studies'][i]));programmes.append(sorted(pgms)[0]);ids.append(t['sequence_id'][i].hex())
            cd1.append(loops[0]);cd2.append(loops[1]);cd3.append(loops[2]);ys[i]=len(loops[2])
            for aa,num in zip(domain,nums):
                if num.isdigit():x[i,int(num)-1]=ENC[aa]
            for k,loop in enumerate(loops[:2]):
                counts=collections.Counter(loop);den=max(1,len(loop))
                insertions=sum(not num.isdigit() for num,label in zip(nums,labels) if label==f'cdr{k+1}')
                props[i,k*10:(k+1)*10]=[len(loop),insertions,counts['K']+counts['R']-counts['D']-counts['E'],counts['C'],sum(counts[a] for a in 'FWY')/den,sum(counts[a] for a in 'AVILMFWY')/den,counts['G']/den,counts['P']/den,counts['H']/den,(counts['D']+counts['E'])/den]
        if start%50000==0:log(f'Numbered {start+len(seqs):,}/{n:,}')
    df=pd.DataFrame(dict(sequence_id=ids,study=studies,programme=programmes,cdr1=cd1,cdr2=cd2,cdr3=cd3,y=ys,eligible=keep))
    # All inputs arrived in unspecified SQL order; choose representatives by SHA256 explicitly.
    valid=df[keep].sort_values('sequence_id');shared=valid.groupby('cdr3').programme.nunique();shared=set(shared[shared>1].index)
    valid=valid[~valid.cdr3.isin(shared)].drop_duplicates(['programme','cdr3'])
    primary=np.zeros(n,bool);primary[valid.index]=True
    refs,refmeta=references(x)
    # CDR3 positions are destroyed before feature persistence, preventing accidental model leakage.
    x[:,104:117]=0
    cats=[True]*len(POS)+[False]*20+[True,False,False,False,True,False]
    names=[f'IMGT{p}' for p in POS]+propnames+['V_reference','V_mismatches','V_ties','V_coverage','J_reference','J_mismatches']
    features=np.column_stack([x[:,np.array(POS)-1],props,refs]).astype(np.float32)
    np.savez_compressed(OUT/'features.npz',X=features,raw_positions=x,y=ys,eligible=keep,primary=primary,names=np.array(names),categorical=np.array(cats),sequence_id=np.array(ids),study=np.array(studies),programme=np.array(programmes))
    df.to_parquet(OUT/'provenance.parquet',index=False,compression='zstd')
    audit={'date':'2026-11-23','inventory_domains':38509428,'sample_domains':n,'qc_exclusions':dict(stats),'eligible':int(keep.sum()),'primary':int(primary.sum()),'shared_cdr3_strings_excluded':len(shared),'per_study_primary':df[primary].groupby('study').size().to_dict(),'per_programme_primary':df[primary].groupby('programme').size().to_dict(),'target_range':[int(ys[primary].min()),int(ys[primary].max())],'numberer_version':antpack.__version__,'reference':refmeta,'features':names,'categorical':cats,'no_cdr3_features':True,'protocol_sha256':hashlib.sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest()}
    (HERE/'results/data_audit.json').write_text(json.dumps(audit,indent=2));log(json.dumps({k:v for k,v in audit.items() if k not in ['features','categorical','reference']}))

if __name__=='__main__':
    OUT.mkdir(parents=True,exist_ok=True);(HERE/'results').mkdir(exist_ok=True)
    (OUT/'prepare.pid').write_text(str(os.getpid()))
    sample();encode()
