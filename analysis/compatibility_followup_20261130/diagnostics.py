"""Post-fit provenance and species diagnostics; no new confirmatory searches."""
import json
from pathlib import Path
import numpy as np,pandas as pd,antpack
from stats import fit,codes,adjust_p
ROOT=Path(__file__).resolve().parents[2];H=Path(__file__).resolve().parent;R=H/'results';D=ROOT/'data_library/derived/compatibility-followup-20261130'
def main():
    s=pd.read_parquet(D/'sequences.parquet')
    q=s[s.near_keep&s.programme.ne('PRJNA756264')&s.tetrad.eq('FERG')&s.consistent_VJ.fillna(False)&s.C3.eq(1)].copy()
    q['total_C']=q.sequence_aa.str.count('C');q['CDR3_C_count']=q.cdr3.str.count('C')
    groups=[]
    for stage,v in [('Pooled',q),('Alpaca',q[q.species.eq('alpaca')]),('Bactrian camel',q[q.species.eq('domestic_bactrian_camel')]),('Llama',q[q.species.eq('llama')]),('Strict alpaca',q[q.strict_provider.fillna(False)]),('Strict alpaca; A/C only',q[q.strict_provider.fillna(False)&q.aa55.isin(['A','C'])])]:
        for c1,w in v.groupby('C1'):
            groups.append(dict(group=stage,CDR1_C=bool(c1),n=len(w),C55=int(w.C55.sum()),C55_percent=100*w.C55.mean(),programmes=w.cluster.nunique(),median_total_C=w.total_C.median(),odd_total_C_percent=100*(w.total_C%2==1).mean()))
    pd.DataFrame(groups).to_csv(R/'FERG_species_cysteines.csv',index=False)
    ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
    rows=[]
    for v in q[q.C1.eq(1)].itertuples():
        seq,labs,_,_=ann.trim_alignment(v.sequence_aa,ann.analyze_seq(v.sequence_aa));assert seq==v.sequence_aa
        pos=[p for p,a in zip(labs,seq)if a=='C' and 27<=int(''.join(filter(str.isdigit,p)))<=38]
        rows.append(dict(species=v.species,CDR1_C_positions=';'.join(pos),C55=v.C55,CDR3_C_count=v.CDR3_C_count,total_C=v.total_C,programme=v.cluster,id=v.id))
    d=pd.DataFrame(rows);d.to_csv(R/'FERG_CDR1_cysteine_positions.csv',index=False)
    d.groupby(['species','CDR1_C_positions','C55','CDR3_C_count','total_C']).size().rename('n').reset_index().to_csv(R/'FERG_cysteine_position_summary.csv',index=False)
    # Rebuild the near-CDR3 components without the entire engineered study.
    st=pd.read_parquet(D/'structures.parquet');st=st[st.known_publication&st.citation.ne('pmid:41519125')].copy()
    parent={i:i for i in st.index};seen={}
    def root(i):
        while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
        return i
    for i,seq in st.cdr3.items():
        for k in range(len(seq)):
            key=(len(seq),k,seq[:k]+seq[k+1:])
            if key in seen:parent[root(i)]=root(seen[key])
            else:seen[key]=i
    st['component2']=[root(i)for i in st.index];keep=set(st.sort_values(['resolution','instance']).drop_duplicates('component2').instance)
    obs=pd.read_parquet(D/'contact_observations.parquet');out=[]
    for site in [57,66]:
        v=obs[obs.instance.isin(keep)&obs.site.eq(site)&obs.cutoff.eq(4.5)].copy()
        z=np.column_stack([v[['mismatch_surface','J_mismatches']].to_numpy(float),pd.get_dummies(v[['species','V_surface','J_surface','aa']].astype(str),dtype=float).to_numpy()])
        for y in ['any_contact','partner_count','partner_fraction']:
            rr=fit(v.length4,v[y],codes(v,['citation']),v.citation,z)
            out.append(dict(label=f'{site}:{y}',stage='exclude_entire_EvolveX_study',cohort_n=len(v),**rr))
    for r,qq in zip(out,adjust_p([r['p']for r in out])):r['q_sensitivity6']=float(qq)
    (R/'engineering_exclusion_results.json').write_text(json.dumps(out,indent=2)+'\n')
    pd.DataFrame([{k:v for k,v in r.items()if not isinstance(v,(list,dict))}for r in out]).to_csv(R/'engineering_exclusion_results.csv',index=False)
    print(pd.DataFrame(groups).to_string(index=False));print(pd.read_csv(R/'engineering_exclusion_results.csv')[['label','effect','low','high','n','clusters','q_sensitivity6']].to_string(index=False))
if __name__=='__main__':main()
