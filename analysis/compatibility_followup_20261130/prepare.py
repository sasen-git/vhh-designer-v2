import json,hashlib,sys,time
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];H=Path(__file__).resolve().parent;D=ROOT/'data_library/derived/compatibility-followup-20261130';R=H/'results';D.mkdir(exist_ok=True,parents=True)
AA='-ACDEFGHIKLMNPQRSTVWY'
sys.path.insert(0,str(ROOT/'analysis/germline_batch1'))
from common import ancestry

def log(s):print(time.strftime('%H:%M:%S'),s,flush=True)
def split_framework(seq,c1,c2,c3,expected):
    solutions=[];i=seq.find(c1)
    while i>=0:
        j=seq.find(c2,i+len(c1))
        while j>=0:
            k=seq.find(c3,j+len(c2))
            while k>=0:
                parts=(seq[:i],seq[i+len(c1):j],seq[j+len(c2):k],seq[k+len(c3):])
                if all(parts) and ''.join(parts)==expected:
                    solutions.append(parts)
                    if len(solutions)>1:return None
                k=seq.find(c3,k+1)
            j=seq.find(c2,j+1)
        i=seq.find(c1,i+1)
    return solutions[0] if len(solutions)==1 else None

def main():
    s=pd.read_parquet(ROOT/'data_library/derived/germline-batch1-v1/sequences.parquet')
    f=np.load(ROOT/'data_library/derived/cdr3-prediction-v1/features.npz');raw=f['raw_positions'][s.sample_index]
    assert np.array_equal(f['sequence_id'][s.sample_index],s.id)
    full=pd.read_parquet(ROOT/'data_library/derived/cdr3-prediction-v1/sample.parquet',columns=['sequence_id','sequence_aa','framework_aa']);full['id']=full.sequence_id.map(bytes.hex)
    s=s.merge(full[['id','sequence_aa','framework_aa']],on='id',validate='one_to_one');assert np.array_equal(f['sequence_id'][s.sample_index],s.id)
    s['tetrad']=[''.join(AA[k] for k in r)for r in raw[:,np.array([42,49,50,52])-1]]
    s['C1']=s.cdr1.str.contains('C').astype(int);s['C3']=s.cdr3.str.contains('C').astype(int);s['C55']=s.aa55.eq('C').astype(int)
    log('Calculating candidate-masked ancestry')
    a=ancestry(raw,[52]);s['V52']=a.V.to_numpy();s['J52']=a.J.to_numpy();s['mismatch52']=a.V_mismatches.to_numpy();s['unique52']=a.V_ties.eq(1).to_numpy();s['agree52']=s.V_call.eq(s.V52)
    refs=np.load(ROOT/'data_library/derived/cdr3-prediction-v1/reference_arrays.npz');names=[x['name']for x in json.load(open(ROOT/'analysis/association_atlas/references/translated.json'))['functional_references']]
    lookup={n:AA[v[51]]for n,v in zip(names,refs['v'])};s['reference52']=s.V_call.map(lookup).where(s.V_reference_species.eq('alpaca'))
    log('Recovering exact framework boundaries')
    keys=[];invalid=0
    for r in s.itertuples():
        p=split_framework(r.sequence_aa,r.cdr1,r.cdr2,r.cdr3,r.framework_aa)
        if p is None or len(p[1])!=17 or p[1][13]!=r.aa52:keys.append(None);invalid+=1
        else:keys.append('|'.join([p[0],p[1][:13]+'*'+p[1][14:],p[2],p[3]]))
    s['framework_without52']=keys
    obs=pd.read_parquet(ROOT/'data_library/derived/germline-batch1-v1/provider_observations.parquet',columns=['id','d_call'])
    dcall=obs.groupby('id').d_call.agg(lambda z:'|'.join(sorted(set(z.dropna().astype(str))-{''})))
    s['D_call']=s.id.map(dcall);s['D_consistent']=s.D_call.fillna('').ne('')&~s.D_call.fillna('').str.contains(r'[,;|]')
    s.to_parquet(D/'sequences.parquet',index=False)
    struct=pd.read_parquet(ROOT/'data_library/derived/germline-batch1-v1/structures.parquet')
    sx=np.load(ROOT/'data_library/derived/cdr3-support-v1/controlled/positions.npz');assert np.array_equal(sx['instance'],struct.instance)
    a=ancestry(sx['raw'],[57,66])
    struct['V_surface']=a.V.to_numpy();struct['J_surface']=a.J.to_numpy();struct['mismatch_surface']=a.V_mismatches.to_numpy();struct['aa57']=[AA[k]for k in sx['raw'][:,56]]
    exp=pd.read_parquet(ROOT/'data_library/derived/identical-framework-cdr3-v1/experimental_domains.parquet',columns=['instance','framework_key','numbered_labels'])
    struct=struct.merge(exp,on='instance',how='left',validate='one_to_one');struct=struct[~struct.pdb.str.lower().str.contains('9g13')].copy()
    struct['near_clean']=False
    # Rebuild components in the actual primary cohort so excluded/unknown-publication
    # sequences cannot bridge two retained components.
    known=struct[struct.known_publication];parent={i:i for i in known.index};seen={}
    def root(i):
        while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
        return i
    for i,seq in known.cdr3.items():
        for k in range(len(seq)):
            key=(len(seq),k,seq[:k]+seq[k+1:])
            if key in seen:parent[root(i)]=root(seen[key])
            else:seen[key]=i
    struct['clean_component']=[root(i) if i in parent else -1 for i in struct.index]
    eligible=struct[struct.known_publication].sort_values(['resolution','instance']).drop_duplicates('clean_component').index
    struct.loc[eligible,'near_clean']=True
    # A connected component ID remains valid after removing 9G13; verify no retained member shares its component.
    old=pd.read_parquet(ROOT/'data_library/derived/germline-batch1-v1/structures.parquet',columns=['pdb','near_component'])
    excluded=set(old.loc[old.pdb.str.lower().str.contains('9g13'),'near_component'])
    assert not set(struct.near_component)&excluded, 'Recompute components if exclusion bridges other sequences'
    struct.to_parquet(D/'structures.parquet',index=False)
    manifest={'sequence_rows':len(s),'near_sequence_rows':int(s.near_keep.sum()),'framework52_unavailable':invalid,'structure_rows_excluding_9G13':len(struct),'known_publication_structures':int(struct.known_publication.sum()),'primary_structure_rows':int(struct.near_clean.sum()),'primary_publications':int(struct.loc[struct.near_clean,'citation'].nunique()),'primary_structure_no9g13':True,'exact_keys_preserve_FR_boundaries_and_other_CDRs':True}
    (R/'cohort_audit.json').write_text(json.dumps(manifest,indent=2));log(manifest)
if __name__=='__main__':main()
