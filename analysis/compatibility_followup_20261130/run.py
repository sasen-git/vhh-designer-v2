"""Targeted, controlled follow-up. Never treats predictions as experimental evidence."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2');os.environ.setdefault('OMP_NUM_THREADS','2')
import sys,json,time,itertools,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from stats import fit,codes,adjust_p
ROOT=Path(__file__).resolve().parents[2];H=Path(__file__).resolve().parent;R=H/'results';D=ROOT/'data_library/derived/compatibility-followup-20261130'
ALL=[]
def log(s):print(time.strftime('%H:%M:%S'),s,flush=True)
def enc(v):
    if isinstance(v,np.generic):return v.item()
    if isinstance(v,np.ndarray):return v.tolist()
    raise TypeError(type(v))
def dump(p,obj):Path(p).write_text(json.dumps(obj,indent=2,default=enc,allow_nan=False)+'\n')
def test(d,lead,label,stage,x,y,keys,numeric=(),categorical=(),primary=False,min_cell=1):
    z=[]
    if len(d):
        if numeric:z.append(d[list(numeric)].to_numpy(float))
        if categorical:z.append(pd.get_dummies(d[list(categorical)].fillna('unknown').astype(str),dtype=float).to_numpy())
    zz=np.column_stack(z) if z else None
    out=fit(d[x],d[y],codes(d,keys),d.cluster,zz,min_cell=min_cell)
    rec=dict(lead=lead,label=label,stage=stage,primary=primary,cohort_n=len(d),**out);ALL.append(rec)
    dump(R/'checkpoint_results.json',ALL)
    log(f'{lead} {label} {stage}: effect={rec.get("effect")} n={rec.get("n")} groups={rec.get("clusters")} p={rec.get("p")}')
    return rec

def surfaces():
    d=pd.read_parquet(D/'structures.parquet');records={r['instance']:r for r in map(json.loads,open(ROOT/'data_library/derived/cdr3-support-v1/experimental_structures.jsonl'))}
    rows=[];edges=[];topologies=[]
    for r in d.itertuples():
        raw=records[r.instance];known={v['position']:v for v in raw['position_contacts']};L=r.cdr3_length
        bonds=[b for b in raw['bonds'] if set([b['a'],b['b']])!={'23','104'}]
        t=[]
        for b in bonds:
            if 'CDR3' in [b['region_a'],b['region_b']]:
                outside=b['b'] if b['region_a']=='CDR3' else b['a'];partner=b['a'] if b['region_a']=='CDR3' else b['b']
                kind='intra-CDR3' if b['region_a']==b['region_b']=='CDR3' else 'C55–CDR3' if outside=='55' else 'CDR1–CDR3' if 'CDR1' in [b['region_a'],b['region_b']] else 'other–CDR3'
                t.append(kind);topologies.append(dict(instance=r.instance,citation=r.citation,hallmark=r.hallmark,cdr3_length=L,topology=kind,outside=outside,partner=partner,SG_distance=b['distance'],complete_sulfur=bool(r.all_cys_sg_observed),ambiguous=bool(r.ambiguous_bonds)))
        for site in [38,52,55,57,66]:
            if str(site) not in known:continue
            for cutoff in [4.,4.5,5.]:
                ee=[e for e in raw['nonlocal_contact_edges'] if e['other_position']==str(site) and e['distance']<=cutoff]
                partner={e['cdr3_index'] for e in ee};inside={i for i in partner if 3<=i<L-3}
                rows.append(dict(instance=r.instance,site=site,cutoff=cutoff,aa=known[str(site)]['aa'],any_contact=float(bool(partner))*100,partner_count=len(partner),partner_fraction=100*len(partner)/L,interior_count=len(inside),interior_fraction=100*len(inside)/max(1,L-6),N_count=sum(i<3 for i in partner),C_count=sum(i>=L-3 for i in partner)))
                if cutoff==4.5:
                    for e in ee:edges.append(dict(instance=r.instance,citation=r.citation,hallmark=r.hallmark,length=L,topology=';'.join(sorted(set(t))) or 'no extra bond detected',site=site,zone='first3' if e['cdr3_index']<3 else 'last3' if e['cdr3_index']>=L-3 else 'interior',**e))
    obs=pd.DataFrame(rows).merge(d,on='instance',validate='many_to_one');obs['length4']=obs.cdr3_length/4;obs['cluster']=obs.citation
    obs.to_parquet(D/'contact_observations.parquet',index=False);pd.DataFrame(edges).to_csv(R/'contact_partner_records.csv',index=False);pd.DataFrame(topologies).to_csv(R/'observed_disulfide_pairs.csv',index=False)
    stages=['primary','all_unique','no_extra','confirmed_canonical_only','cutoff4','cutoff5','strict_ancestry','exact_framework']
    for site in [57,66]:
        for stage in stages:
            cut=4. if stage=='cutoff4' else 5. if stage=='cutoff5' else 4.5
            q=obs[(obs.site==site)&(obs.cutoff==cut)&obs.known_publication].copy()
            if stage!='all_unique':q=q[q.near_clean]
            if stage in ['no_extra','confirmed_canonical_only']:q=q[q.n_extra_bonds.eq(0)]
            if stage=='confirmed_canonical_only':q=q[q.canonical_bond&q.all_cys_sg_observed&~q.ambiguous_bonds]
            keys=['citation'];cats=['species','V_surface','J_surface','aa'];nums=['mismatch_surface','J_mismatches']
            if stage=='strict_ancestry':keys+=['species','V_surface','J_surface'];cats=['aa']
            if stage=='exact_framework':q=q[q.framework_key.notna()];keys+=['framework_key'];cats=['aa'];nums=[]
            for outcome in ['any_contact','partner_count','partner_fraction']:
                test(q,'surface',f'{site}:{outcome}',stage,'length4',outcome,keys,nums,cats,stage=='primary')
    # End/interior decomposition is descriptive; denominators are explicit.
    q=obs[(obs.cutoff==4.5)&obs.near_clean].copy();q['length_bin']=pd.cut(q.cdr3_length,[8,11,14,17,20,23,26,99],labels=['9–11','12–14','15–17','18–20','21–23','24–26','27+'])
    out=q.groupby(['site','length_bin'],observed=True).agg(n=('instance','size'),publications=('citation','nunique'),any_contact=('any_contact','mean'),partner_count=('partner_count','mean'),partner_fraction=('partner_fraction','mean'),interior_fraction=('interior_fraction','mean'),N_count=('N_count','mean'),C_count=('C_count','mean'),interior_count=('interior_count','mean')).reset_index();out.to_csv(R/'contact_length_bins.csv',index=False)
    return d,records

def g52(s):
    base=s[s.near_keep&s.programme.ne('PRJNA756264')&s.aa52.isin(['G','L'])].copy();base['G52']=base.aa52.eq('G').astype(int)
    strict=base[base.strict_provider.fillna(False)].copy()
    summary=strict.groupby(['V_call','reference52','aa52'],dropna=False).agg(n=('id','size'),studies=('cluster','nunique'),mean_length=('cdr3_length','mean'),median_length=('cdr3_length','median')).reset_index();summary.to_csv(R/'g52_gene_state_counts.csv',index=False)
    stages=['primary','masked_same_cohort','agreement','no_equal_alternate','identity90','donor','D_call','min5_cells','exact_framework','exact_outside','exclude_PRJDB13473']
    for stage in stages:
        q=strict.copy();keys=['study','species','V_call','J_call'];nums=['mismatch52','J_mismatches'];mincell=1
        if stage=='masked_same_cohort':keys=['study','species','V52','J52']
        if stage=='agreement':q=q[q.agree52&q.unique52]
        if stage=='no_equal_alternate':q=q[~q.alternate_equal_support.fillna(True).astype(bool)]
        if stage=='identity90':q=q[q.v_identity_min>=90]
        if stage=='donor':q=q[q.donor_available.fillna(False)];keys+=['subjects']
        if stage=='D_call':q=q[q.D_consistent];keys+=['D_call']
        if stage=='min5_cells':mincell=5
        if stage=='exclude_PRJDB13473':q=q[q.programme!='PRJDB13473']
        if stage in ['exact_framework','exact_outside']:
            q=q[q.framework_without52.notna()];keys=['study','species','framework_without52'];nums=[]
            if stage=='exact_outside':keys+=['cdr1','cdr2']
        test(q,'G52','G52−L52',stage,'G52','cdr3_length',keys,nums,primary=stage=='primary',min_cell=mincell)
    # Fixing the cohort allows comparison of ancestry definitions without a sample switch.
    common=strict.copy()
    for _ in range(20):
        n=len(common)
        for keys in [['study','species','V_call','J_call'],['study','species','V52','J52']]:
            common=common[common.groupby(keys,dropna=False).G52.transform('nunique')==2]
        if len(common)==n:break
    for name,keys in [('same_rows_provider',['study','species','V_call','J_call']),('same_rows_masked',['study','species','V52','J52'])]:
        test(common,'G52','G52−L52',name,'G52','cdr3_length',keys,['mismatch52','J_mismatches'])
    gene=[]
    for name,q in strict.groupby('V_call'):
        if q.G52.nunique()<2:continue
        r=fit(q.G52,q.cdr3_length,codes(q,['study','species','J_call']),q.cluster,q[['mismatch52','J_mismatches']].to_numpy())
        gene.append(dict(gene=name,reference52=str(q.reference52.iloc[0]),cohort_n=len(q),**r))
    dump(R/'g52_per_gene.json',gene)
    pd.DataFrame([{k:v for k,v in r.items() if not isinstance(v,(dict,list))}for r in gene]).to_csv(R/'g52_per_gene.csv',index=False)
    # Same background except 52, retained as retrieval-ready observational contrast cells.
    for name,cols in [('framework',['framework_without52']),('outside',['framework_without52','cdr1','cdr2'])]:
        q=strict[strict.framework_without52.notna()].copy();keys=['study','species']+cols
        q=q[q.groupby(keys,dropna=False).G52.transform('nunique')==2]
        q[['id','sequence_aa','V_call','J_call','study','programme','species','aa52','cdr3','cdr3_length']+cols].to_csv(R/f'g52_matched_{name}_sequences.csv',index=False)
    return strict

def cysteines(s):
    base=s[s.near_keep&s.programme.ne('PRJNA756264')&s.aa55.isin(list('ACDEFGHIKLMNPQRSTVWY'))].copy()
    counts=[]
    for tetrad in ['FERG','FARG','FGRG']:
        for stage in ['primary','consistent_calls','AC_selected','donor']:
            q=base[base.tetrad.eq(tetrad)].copy()
            q=q[q.consistent_VJ.fillna(False)] if stage=='consistent_calls' else q[q.strict_provider.fillna(False)]
            if stage=='AC_selected':q=q[q.aa55.isin(['A','C'])]
            if stage=='donor':q=q[q.donor_available.fillna(False)]
            keys=['study','species','V_call','J_call','cdr3_length']
            if stage=='donor':keys+=['subjects']
            for (c1,c3),z in q.groupby(['C1','C3']):
                counts.append(dict(tetrad=tetrad,stage=stage,C1=c1,C3=c3,n=len(z),C55=int(z.C55.sum()),C55_percent=float(z.C55.mean()*100),programmes=z.cluster.nunique()))
            for x,other in [('C3','C1'),('C1','C3')]:
                q['C55_percent']=q.C55*100
                test(q,'cysteine',f'{tetrad}:{x}|{other}',stage,x,'C55_percent',keys,[other],primary=stage=='primary')
    pd.DataFrame(counts).to_csv(R/'cysteine_joint_cells.csv',index=False)
    # Allocation of sequence-compatible anchors; explicit absence of bond confirmation.
    q=base[base.strict_provider.fillna(False)].copy()
    q['anchor_state']=np.select([q.C1.eq(1)&q.C55.eq(1),q.C1.eq(1),q.C55.eq(1)],['both CDR1 and 55','CDR1 only','55 only'],default='neither')
    q.groupby(['tetrad','C3','anchor_state']).agg(n=('id','size'),studies=('cluster','nunique')).reset_index().to_csv(R/'sequence_anchor_states.csv',index=False)

def structural_pairs(d,raw):
    # Candidate retrieval; no significance or causal attribution from selected pairs.
    import antpack
    annotator=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');lookup={}
    for r in d.itertuples():
        seq,labels,_,_=annotator.trim_alignment(r.sequence,annotator.analyze_seq(r.sequence));lookup[r.instance]=dict(zip(labels,seq))
    pairs=[]
    known=d[d.known_publication].reset_index(drop=True)
    for _,group in known.groupby('cdr3_length'):
        for a,b in itertools.combinations(group.itertuples(),2):
            aa,bb=lookup[a.instance],lookup[b.instance];keys=set(aa)|set(bb)
            for site in [52,57,66]:
                p=str(site)
                if p not in aa or p not in bb or aa[p]==bb[p]:continue
                fw=[k for k in keys if int(''.join(filter(str.isdigit,k)))not in list(range(27,39))+list(range(56,66))+list(range(105,118)) and k!=p]
                outside=[k for k in keys if not 105<=int(''.join(filter(str.isdigit,k)))<=117 and k!=p]
                fwd=sum(aa.get(k,'-')!=bb.get(k,'-')for k in fw);od=sum(aa.get(k,'-')!=bb.get(k,'-')for k in outside)
                if fwd>2:continue
                ac={p['position']:np.array(p['xyz'])for p in raw[a.instance]['ca_trace']};bc={p['position']:np.array(p['xyz'])for p in raw[b.instance]['ca_trace']}
                align=[p for p in fw if p in ac and p in bc]
                if len(align)<50:continue
                A=np.array([ac[p]for p in align]);B=np.array([bc[p]for p in align]);am=A.mean(0);bm=B.mean(0);u,_,vt=np.linalg.svd((B-bm).T@(A-am));rot=u@vt
                if np.linalg.det(rot)<0:u[:,-1]*=-1;rot=u@vt
                h3=[p for p in ac if 105<=int(''.join(filter(str.isdigit,p)))<=117 and p in bc]
                rms=float(np.sqrt(np.mean(np.sum(((np.array([bc[p]for p in h3])-bm)@rot+am-np.array([ac[p]for p in h3]))**2,axis=1))))
                def contacts(r):return {(e['other_position'],e['cdr3_index'])for e in raw[r.instance]['nonlocal_contact_edges']if e['distance']<=4.5}
                ca,cb=contacts(a),contacts(b);jacc=len(ca&cb)/len(ca|cb) if ca|cb else 1.
                pairs.append(dict(site=site,a=a.instance,b=b.instance,aa_a=aa[p],aa_b=bb[p],length=a.cdr3_length,other_framework_edits=fwd,other_outside_edits=od,cdr3_edits=sum(x!=y for x,y in zip(a.cdr3,b.cdr3)),same_publication=a.citation==b.citation,same_species=a.species==b.species,topology_a=a.topology,topology_b=b.topology,matched_h3_atoms=len(h3),h3_CA_rmsd=rms,contact_Jaccard=jacc,citation_a=a.citation,citation_b=b.citation))
    out=pd.DataFrame(pairs)
    if len(out):out=out.sort_values(['site','other_outside_edits','other_framework_edits','cdr3_edits'])
    out.to_csv(R/'experimental_matched_pairs.csv',index=False)
    log(f'Experimental matched candidates: {len(out)}')

def main():
    s=pd.read_parquet(D/'sequences.parquet');d,raw=surfaces();g52(s);cysteines(s);structural_pairs(d,raw)
    primary=[r for r in ALL if r['primary']];assert len(primary)==13
    for r,q,b in zip(primary,adjust_p([r['p']for r in primary]),adjust_p([r['p']for r in primary],True)):r.update(q_joint13=float(q),q_BY13=float(b))
    for lead in ['surface','cysteine']:
        rr=[r for r in primary if r['lead']==lead]
        for r,q in zip(rr,adjust_p([r['p']for r in rr])):r['q_within_lead']=float(q)
    dump(R/'all_results.json',ALL)
    pd.DataFrame([{k:v for k,v in r.items()if not isinstance(v,(list,dict))}for r in ALL]).to_csv(R/'all_results.csv',index=False)
    pd.DataFrame([{k:v for k,v in r.items()if not isinstance(v,(list,dict))}for r in primary]).to_csv(R/'primary_results.csv',index=False)
    log('Complete: all designated results and sensitivities saved')
if __name__=='__main__':main()
