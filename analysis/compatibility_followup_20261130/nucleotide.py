"""Recover original DNA, verify translation, mask target codons and reassign V proxies."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import json,time,warnings
from pathlib import Path
import duckdb,numpy as np,pandas as pd,antpack
from Bio import SeqIO
from Bio.Seq import Seq
from Bio import BiopythonWarning
from stats import fit,codes,adjust_p
warnings.simplefilter('ignore',BiopythonWarning)
ROOT=Path(__file__).resolve().parents[2];H=Path(__file__).resolve().parent;R=H/'results';D=ROOT/'data_library/derived/compatibility-followup-20261130'
def log(s):print(time.strftime('%H:%M:%S'),s,flush=True)
def dump(p,o):Path(p).write_text(json.dumps(o,indent=2,default=lambda v:v.item() if isinstance(v,np.generic) else v.tolist(),allow_nan=False)+'\n')
def main():
    s=pd.read_parquet(D/'sequences.parquet');s=s[s.near_keep&s.strict_provider.fillna(False)&s.species.eq('alpaca')&s.programme.ne('PRJNA756264')&(s.aa52.isin(['G','L'])|s.tetrad.isin(['FERG','FARG','FGRG']))].copy()
    observations=pd.read_parquet(ROOT/'data_library/derived/germline-batch1-v1/provider_observations.parquet');wanted=observations[observations.id.isin(s.id)&observations.species.eq('alpaca')][['id','source_file_id','source_row']].drop_duplicates()
    out=D/'nucleotide_observations.parquet'
    if not out.exists():
        files=[str(ROOT/'data_library/derived/oas-core-v1'/f'{f}.parquet')for f in wanted.source_file_id.unique()]
        assert all(Path(f).exists()for f in files)
        con=duckdb.connect();con.execute("SET memory_limit='3GB';SET threads=3");con.register('wanted',wanted)
        log(f'Recovering DNA for {len(s):,} proteins from {len(files)} source files')
        o=con.execute('SELECT DISTINCT w.id,w.source_file_id,w.source_row,o.sequence FROM read_parquet(?,union_by_name=true)o JOIN wanted w USING(source_file_id,source_row)',[files]).df();o.to_parquet(out,index=False);con.close()
    o=pd.read_parquet(out);canonical=s.set_index('id').sequence_aa.to_dict()
    refs={r.description.split('|')[1]:r for r in SeqIO.parse(ROOT/'analysis/association_atlas/references/IGHV.fasta','fasta')}
    ordered=json.load(open(ROOT/'analysis/association_atlas/references/translated.json'))['functional_references'];names=[r['name']for r in ordered]
    ref_nt=[];enc={b:i+1 for i,b in enumerate('ACGT')}
    for r in ordered:
        seq=refs[r['name']];frame=int(seq.description.split('|')[7])-1;nt=str(seq.seq).upper()[frame:];nt=nt[:len(nt)//3*3]
        translated=''.join('-'if nt[i:i+3]=='...' else str(Seq(nt[i:i+3]).translate())for i in range(0,len(nt),3));assert translated==r['aa']
        ref_nt.append([enc.get(b,0)for b in nt[:312].ljust(312,'.')])
    ref_nt=np.array(ref_nt,np.uint8);ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');mapping={}
    for sid,seq in canonical.items():
        aa,labels,_,_=ann.trim_alignment(seq,ann.analyze_seq(seq));assert aa==seq
        mapping[sid]=[(i,int(p))for i,p in enumerate(labels)if p.isdigit() and int(p)<=104]
    raw=np.zeros((len(o),312),np.uint8);valid=np.zeros(len(o),bool);nt_domains=[];reverse=0
    for k,(sid,nt) in enumerate(zip(o.id,o.sequence)):
        seq=canonical[sid];nt=''.join(str(nt).upper().split());found=[]
        for orient in [nt,str(Seq(nt).reverse_complement())]:
            for frame in range(3):
                aa=str(Seq(orient[frame:len(orient)-(len(orient)-frame)%3]).translate());idx=aa.find(seq)
                if idx>=0:found.append(orient[frame+3*idx:frame+3*(idx+len(seq))])
            if found:break
        if len(set(found))!=1:nt_domains.append(None);continue
        nt=found[0];valid[k]=True;nt_domains.append(nt)
        for i,p in mapping[sid]:raw[k,3*(p-1):3*p]=[enc.get(b,0)for b in nt[3*i:3*i+3]]
    o['translation_verified']=valid;o['domain_nt']=nt_domains
    vp=np.load(ROOT/'data_library/derived/cdr3-prediction-v1/reference_arrays.npz')['v_positions'];vp=vp[vp<=104]
    counts={}
    for target in [52,55]:
        positions=np.concatenate([np.arange(3*(p-1),3*p)for p in vp if p!=target]);assert np.all(ref_nt[:,positions]>0)
        dist=np.zeros((len(o),len(names)),np.uint16)
        for p in positions:dist+=((raw[:,p,None]!=ref_nt[None,:,p])&(raw[:,p,None]>0)).astype(np.uint16)
        best=dist.min(1);ties=dist==best[:,None];packed,inv=np.unique(np.packbits(ties,axis=1),axis=0,return_inverse=True);bits=np.unpackbits(packed,axis=1)[:,:len(names)]
        labs=np.array(['|'.join(np.asarray(names)[b.astype(bool)])for b in bits]);o[f'ntV{target}']=labs[inv];o[f'ntMismatch{target}']=best;o[f'ntTies{target}']=ties.sum(1);o[f'ntCoverage{target}']=(raw[:,positions]>0).mean(1)
        masked=raw.copy();masked[:,3*(target-1):3*target]=1
        check=np.zeros_like(dist)
        for p in positions:check+=((masked[:,p,None]!=ref_nt[None,:,p])&(masked[:,p,None]>0)).astype(np.uint16)
        assert np.array_equal(dist,check),'Target perturbation must not change V assignment'
    o.to_parquet(D/'nucleotide_numbered_observations.parquet',index=False)
    good=o[o.translation_verified&(o.ntCoverage52>=.98)&(o.ntCoverage55>=.98)].copy()
    agg=good.groupby('id').agg(ntV52=('ntV52',lambda v:';'.join(sorted(set(v)))),ntV55=('ntV55',lambda v:';'.join(sorted(set(v)))),ntMismatch52=('ntMismatch52','max'),ntMismatch55=('ntMismatch55','max'),ntTies52=('ntTies52','max'),ntTies55=('ntTies55','max'),DNA_observations=('id','size'),distinct_DNA=('domain_nt','nunique')).reset_index()
    agg['consistent52']=~agg.ntV52.str.contains(';');agg['consistent55']=~agg.ntV55.str.contains(';')
    d=s.merge(agg,on='id',validate='one_to_one');d.to_parquet(D/'nucleotide_sequence_audit.parquet',index=False)
    summary=dict(requested_proteins=len(s),recovered_proteins=o.id.nunique(),recovered_observations=len(o),translation_verified_observations=int(valid.sum()),complete98_observations=len(good),retained_proteins=len(d),consistent52=int(d.consistent52.sum()),consistent55=int(d.consistent55.sum()),provider_in_nt52=int(sum(v in n.split('|') for v,n in zip(d.V_call,d.ntV52))),provider_in_nt55=int(sum(v in n.split('|')for v,n in zip(d.V_call,d.ntV55))),unique52=int(d.ntTies52.eq(1).sum()),unique55=int(d.ntTies55.eq(1).sum()),target_masking_invariance_passed=True,reference='73 functional alpaca V alleles; framework nucleotides only; provider J calls retained',not_genotypes=True)
    dump(R/'nucleotide_audit.json',summary);log(summary)
    results=[]
    def test(q,label,stage,x,y,keys,nums,designated=False):
        rr=fit(q[x],q[y],codes(q,keys),q.cluster,q[nums].to_numpy(float));rec=dict(label=label,stage=stage,designated=designated,cohort_n=len(q),**rr);results.append(rec);log(f'{label} {stage}: {rec.get("effect")} n={rec.get("n")} groups={rec.get("clusters")}')
    q=d[d.consistent52&d.aa52.isin(['G','L'])].copy();q['G52']=q.aa52.eq('G').astype(int)
    for stage,keys in [('masked_nt',['study','species','ntV52','J_call']),('provider_same_cohort',['study','species','V_call','J_call'])]:test(q,'G52−L52',stage,'G52','cdr3_length',keys,['ntMismatch52','J_mismatches'],stage=='masked_nt')
    common=q.copy()
    for _ in range(20):
        n=len(common)
        for k in ['V_call','ntV52']:common=common[common.groupby(['study','species',k,'J_call'],dropna=False).G52.transform('nunique')==2]
        if len(common)==n:break
    for v in ['ntV52','V_call']:test(common,'G52−L52','shared_overlap_'+v,'G52','cdr3_length',['study','species',v,'J_call'],['ntMismatch52','J_mismatches'])
    for tetrad in ['FERG','FARG','FGRG']:
        q=d[d.consistent55&d.tetrad.eq(tetrad)].copy();q['C55_percent']=q.C55*100
        for x,z in [('C3','C1'),('C1','C3')]:
            test(q,f'{tetrad}:{x}|{z}','masked_nt',x,'C55_percent',['study','species','ntV55','J_call','cdr3_length'],[z,'ntMismatch55'],True)
            test(q,f'{tetrad}:{x}|{z}','provider_same_cohort',x,'C55_percent',['study','species','V_call','J_call','cdr3_length'],[z,'ntMismatch55'])
    selected=[r for r in results if r['designated']];assert len(selected)==7
    for r,q in zip(selected,adjust_p([r['p']for r in selected])):r['q_nt7']=float(q)
    dump(R/'nucleotide_results.json',results);pd.DataFrame([{k:v for k,v in r.items() if not isinstance(v,(dict,list))}for r in results]).to_csv(R/'nucleotide_results.csv',index=False)
if __name__=='__main__':main()
