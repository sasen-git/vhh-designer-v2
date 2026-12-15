"""Pre-inference exposure audit. Public sequence pools are proxies, not full training manifests."""
from pathlib import Path
import json, re, subprocess, hashlib
import pandas as pd
import antpack

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
A=HERE/'inputs/audit'
OUT=HERE/'results'; OUT.mkdir(exist_ok=True)
CASES=json.loads((HERE/'inputs/cases.json').read_text()) if (HERE/'inputs/cases.json').exists() else [c for c in json.loads((ROOT/'analysis/scaffold_conditioned_cdr3/inputs/cases.json').read_text())['cases'] if c['primary']]
ANN=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
BIN=ROOT/'data_library/derived/independent-structure-validation-v1/nearest'

def number(s):
    a=ANN.analyze_seq(s)
    if a[2]!='H' or a[1]<.65: return s,''
    seq, labs, _, _=ANN.trim_alignment(s,a)
    h=''.join(x for x,l in zip(seq,labs) if 105<=int(re.match(r'\d+',l)[0])<=117)
    return seq,h

def nearest(name,pool,queries):
    pool=pool.drop_duplicates(['domain','cdr3']).reset_index(drop=True)
    pool['row']=pool.index.astype(str)
    pool[['row','domain','cdr3']].to_csv(A/(name+'_pool.tsv'),sep='\t',header=False,index=False)
    pd.DataFrame(queries,columns=['id','domain','cdr3']).to_csv(A/(name+'_queries.tsv'),sep='\t',header=False,index=False)
    subprocess.run([str(BIN),str(A/(name+'_queries.tsv')),str(A/(name+'_pool.tsv')),str(A/(name+'_nearest.tsv'))],check=True)
    n=pd.read_csv(A/(name+'_nearest.tsv'),sep='\t',dtype={'pool_row':str})
    n=n.merge(pool,left_on='pool_row',right_on='row',how='left',validate='many_to_one')
    n['pool']=name
    n.to_csv(OUT/(name+'_nearest.csv'),index=False)
    return n

def main():
    dates={r['rcsb_id']:r for r in json.loads((A/'rcsb_releases.json').read_text()) if r}
    pub=pd.read_csv(ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_summary.csv')
    pub['pdb']=pub.PDB.str[-4:].str.upper()
    pub['release']=pub.pdb.map(lambda p:dates.get(p,{}).get('rcsb_accession_info',{}).get('initial_release_date','')[:10])
    pub=pub.rename(columns={'VH':'domain','CDR-H3':'cdr3','INSTANCE':'label'})
    missing=int((pub.release=='').sum())
    pub=pub[pub.domain.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',na=False)&pub.cdr3.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',na=False)]
    q=[(c['id'],c['sequence'],c['cdr3']) for c in CASES]
    pools={}; manifests={}
    # This is the public default-model training index, not the later applied checkpoint.
    indexfile=next(A.glob('protenix_weighted*.csv.gz'))
    pids=set()
    for x in pd.read_csv(indexfile,usecols=['pdb_id'],chunksize=100000):pids.update(x.pdb_id.str.upper())
    manifests['protenix']=pids
    for name, cutoff in [('protenix','2021-09-30'),('boltz','2023-06-01'),('nbforge','2026-02-12')]:
        p=pub[(pub.release!='')&(pub.release<=cutoff)].copy()
        if name=='protenix': p=p[p.pdb.isin(pids)]
        pools[name]=nearest(name,p[['label','pdb','domain','cdr3']],q)
    nf=pd.read_csv(A/'nbforge__src__NbForge__nbframe__data__supplementary_table_all_929_structures.csv')
    seqs=nf.AHo_aligned_sequence.str.replace('-','').str.upper().map(number)
    nf['domain']=[v[0] for v in seqs];nf['cdr3']=[v[1] for v in seqs]
    nf['pdb']=nf.pdb_id.str.upper();nf['label']=nf.seqid
    for split in ['train','test']:
        p=nf[(nf.data_split==split)&(nf.cdr3!='')]
        pools['nbframe_'+split]=nearest('nbframe_'+split,p[['label','pdb','domain','cdr3']],q)
    itcounts={}
    for definition, lo, hi in [('loop',107,116),('anchors',105,118)]:
        iq=[(c['id'],''.join(a for a,l in zip(c['sequence'],c['imgt_labels']) if lo<=int(re.match(r'\d+',l)[0])<=hi)) for c in CASES]
        iq=[(i,s,s) for i,s in iq]
        for split in ['train','val','test']:
            f=A/f'itsflexible__data__{split}_align_{definition}.csv'
            p=pd.read_csv(f);p=p[p.seq.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',na=False)].copy()
            itcounts[f'{definition}_{split}']={'observations':len(p),'unique_sequences':p.seq.nunique()}
            p['domain']=p.seq;p['cdr3']=p.seq;p['label']=p.pdb.astype(str)+':'+p.chain.astype(str)
            p['pdb']=p.pdb.map(lambda s:Path(s).stem.upper())
            pools['its_'+definition+'_'+split]=nearest('its_'+definition+'_'+split,p[['label','pdb','domain','cdr3']],iq)
    rows=[]
    for c in CASES:
        pdb=c['instance'].split('-')[0][-4:].upper();release=dates[pdb]['rcsb_accession_info']['initial_release_date'][:10]
        for model,cutoff in [('protenix','2021-09-30'),('boltz','2023-06-01'),('nbforge','2026-02-12')]:
            n=pools[model];n=n[n.id==c['id']].set_index('field')
            exact_domain=n.loc['domain','similarity']>=.999999
            close=n.loc['cdr3','similarity']>=.8
            direct=pdb in manifests.get(model,set())
            predate=release<=cutoff
            tier='exact sequence in screened pool' if exact_domain else ('CDR3 near-match in screened pool' if close else ('pre-cutoff / exposure unresolved' if predate else 'no close CDR3 hit in screened pool'))
            if direct:tier='PDB in public training index'
            nftrain=pools['nbframe_train'];nftrain=nftrain[nftrain.id==c['id']].set_index('field')
            rows.append(dict(id=c['id'],instance=c['instance'],model=model,release_date=release,cutoff=cutoff,
                direct_manifest_pdb=direct,post_cutoff=not predate,domain_similarity=float(n.loc['domain','similarity']),domain_nearest=n.loc['domain','label'],
                cdr3_similarity=float(n.loc['cdr3','similarity']),cdr3_nearest=n.loc['cdr3','label'],tier=tier,
                nbframe_train_domain_similarity=float(nftrain.loc['domain','similarity']) if model=='nbforge' else None,
                nbframe_train_cdr3_similarity=float(nftrain.loc['cdr3','similarity']) if model=='nbforge' else None,
                full_training_exposure_resolved=False))
    pd.DataFrame(rows).to_csv(OUT/'training_audit.csv',index=False)
    meta={'date':'2026-11-28','cases':len(CASES),'framework_groups':len(set(c['framework_id'] for c in CASES)),
      'public_sabdab_rows':len(pub),'missing_release_rows':missing,'protenix_index_unique_pdbs':len(pids),'itsflexible':itcounts,
      'similarity':'1 - Levenshtein distance / maximum length; nearest full domain and CDR3 searched independently',
      'close_threshold':.8,'limitations':['No complete NbForge folding split located; NbFrame splits audit its architecture prior only.',
        'NbForge 2026-02-12 is public weight commit date, not a declared training cutoff; hosted checksum unresolved.',
        'Boltz PDB date pool is a conservative proxy; exact training, distillation and MD membership unresolved.',
        'Protenix PDB index audited, but homology search restricted to public single-domain-heavy pool.',
        'Public sequence/MSA exposure is separate from structural-label exposure; none of these screens proves no leakage.',
        'Near H3 matches in ITsFlexible general-loop training do not prove the entire VHH structure was seen.'],
      'sources':{'nbforge':'https://gitlab.doc.ic.ac.uk/sormanni-lab/nbforge','itsflexible':'https://github.com/oxpig/ITsFlexible',
        'protenix_indices':'https://protenix.tos-cn-beijing.volces.com/indices.tar.gz','boltz':'https://github.com/jwohlwend/boltz'},
      'sha256':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in A.iterdir() if f.is_file() and not f.name.endswith(('.tsv','.tar.gz'))}}
    (OUT/'audit_metadata.json').write_text(json.dumps(meta,indent=2))
    (HERE/'inputs/cases.json').write_text(json.dumps(CASES,indent=2))
    print(pd.DataFrame(rows)[['instance','model','release_date','domain_similarity','cdr3_similarity','tier']].to_string(index=False))
    print('missing release rows:',missing)

if __name__=='__main__':main()
