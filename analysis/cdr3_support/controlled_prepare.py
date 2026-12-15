import json,gzip,tarfile
from pathlib import Path
import gemmi
import antpack
import numpy as np
import pandas as pd
from common import ROOT,OUT,AA,log
from midpoint import getrows
from controlled_common import DEST,RES,ancestry,BIO

def canonical_citations(df):
    cache=DEST/'citation_audit.json'
    if cache.exists():metadata=json.loads(cache.read_text())['metadata']
    else:
        metadata={};wanted=set(df.pdb)
        with tarfile.open(ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_structures.tar')as archive:
            for m in archive:
                pdb=Path(m.name).name.replace('_sabdab.cif.gz','')
                if pdb not in wanted:continue
                b=gemmi.cif.read_string(gzip.decompress(archive.extractfile(m).read())).sole_block();rows=[list(v)for v in b.find('_citation.',['id','pdbx_database_id_PubMed','pdbx_database_id_DOI'])];r=next((v for v in rows if v[0]=='primary'),rows[0]if rows else None)
                if r:metadata[pdb]={'pmid':r[1]if r[1]not in['.','?','']else None,'doi':r[2].lower()if r[2]not in['.','?','']else None}
    doi2pmid={v['doi']:v['pmid']for v in metadata.values()if v.get('doi')and v.get('pmid')};changes=[];df['original_citation']=df.citation
    for i,r in df.iterrows():
        m=metadata.get(r.pdb,{});pmid=m.get('pmid')or doi2pmid.get(m.get('doi'));canonical='pmid:'+pmid if pmid else'doi:'+m['doi']if m.get('doi')else r.citation
        if canonical!=r.citation:changes.append((r.instance,r.citation,canonical))
        df.loc[i,'citation']=canonical
    df['known_publication']=df.citation.str.startswith(('pmid:','doi:'));cache.write_text(json.dumps({'metadata':metadata,'aliases_to_merge':changes},indent=2));return df

def run():
    rows=[r for r in getrows()if r['cdr3_length']>=9];by={r['instance']:r for r in rows};df=pd.read_parquet(OUT/'midpoint_domains.parquet');df=df[df.cdr3_length>=9].reset_index(drop=True);ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');raw=np.zeros((len(df),128),np.uint8);observed=np.zeros((len(df),128),bool);letters=np.full((len(df),128),'-',dtype='<U1')
    for k,row in df.iterrows():
        seq,nums,_,_=ann.trim_alignment(row.sequence,ann.analyze_seq(row.sequence));lookup=dict(zip(nums,seq))
        for p,a in lookup.items():
            if p.isdigit():raw[k,int(p)-1]=AA.index(a)+1 if a in AA else 0;letters[k,int(p)-1]=a
        for p in by[row.instance]['position_contacts']:
            if p['position'].isdigit():observed[k,int(p['position'])-1]=True
        for q,idx in [('N1',0),('N2',1),('N3',2),('C3',-3),('C2',-2),('C1',-1)]:df.loc[k,q]=row.cdr3[idx];df.loc[k,q+'_bio']=BIO.get(row.cdr3[idx],'unknown')
        L=len(row.cdr3);edges=[e for e in by[row.instance]['nonlocal_contact_edges']if e['distance']<=4.5 and e['other_region']=='FR2'and 3<=e['cdr3_index']<L-3];n=len({e['cdr3_index']for e in edges});df.loc[k,'internal_FR2_contact_residues']=n;df.loc[k,'internal_FR2_class']='contacting'if n>=2 else'detached'if n==0 else'mixed'
    for name,value in ancestry(raw).items():df[name]=value
    df=canonical_citations(df);df['N_triplet']=df.cdr3.str[:3];df['C_triplet']=df.cdr3.str[-3:];df['ends_joint']=df.N_triplet+' / '+df.C_triplet
    df.to_parquet(DEST/'domains.parquet',index=False);np.savez_compressed(DEST/'positions.npz',raw=raw,letters=letters,observed=observed,instance=df.instance.to_numpy(dtype=str))
    audit={'n':len(df),'midpoint_classes':df.framework_class.value_counts().to_dict(),'internal_FR2_classes':df.internal_FR2_class.value_counts().to_dict(),'V_proxy_groups':df.V_proxy.nunique(),'J_proxy_groups':df.J_proxy.nunique(),'V_unique_fraction':float((df.V_ties==1).mean()),'V_mismatch_quantiles':df.V_mismatches.quantile([0,.5,.9,1]).to_dict(),'unknown_base_residue_count':int(((letters!='-')&(raw==0)).sum()),'missingness':'Observed atom positions retained separately from sequence residues. Unknown amino acids are omitted from ancestry mismatch calculations. CDR3 is not used for ancestry assignment.'}
    audit.update(known_publication_domains=int(df.known_publication.sum()),unknown_publication_domains=int((~df.known_publication).sum()),publication_or_PDB_groups=df.citation.nunique(),known_publication_groups=df.loc[df.known_publication,'citation'].nunique());(RES/'prepare.json').write_text(json.dumps(audit,indent=2));log(audit)

if __name__=='__main__':run()
