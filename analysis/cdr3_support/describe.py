"""Sequence-topology associations and experimentally observed loop contacts."""
import collections,itertools,json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from common import ROOT,HERE,OUT,OLD,RESULTS,data,AA,POS,FW,HALL,log

def structural():
    records=[json.loads(line)for line in (OUT/'experimental_structures.jsonl').open()]
    records.sort(key=lambda r:(r['resolution'],r['pdb'],r['chain']));chosen={}
    for r in records:
        if r['loops_complete']:chosen.setdefault(r['sequence'],r)
    rows=list(chosen.values());clean=[r for r in rows if r['all_cys_sg_observed'] and r['canonical_bond']and not r['ambiguous_bonds']]
    one=[r for r in clean if r['cysteines']==2 and r['n_bonds']==1];two=[r for r in clean if r['cysteines']==4 and r['n_bonds']==2]
    def summary(rs):
        y=np.array([r['cdr3_length']for r in rs]);rng=np.random.default_rng(20261123)
        return {'n':len(y),'mean':float(y.mean()),'median':float(np.median(y)),'p10':float(np.quantile(y,.1)),'p90':float(np.quantile(y,.9)),
                'mean_bootstrap_interval':np.quantile(y[rng.integers(len(y),size=(5000,len(y)))].mean(1),[.025,.975]).tolist(),
                'length_counts':dict(sorted(collections.Counter(y.tolist()).items()))}
    rng=np.random.default_rng(20261123);y1=np.array([r['cdr3_length']for r in one]);y2=np.array([r['cdr3_length']for r in two]);diff=y2[rng.integers(len(y2),size=(10000,len(y2)))].mean(1)-y1[rng.integers(len(y1),size=(10000,len(y1)))].mean(1)
    # Metadata-stratified contrast, preserving real species rather than treating all camelids alike.
    contrasts=[]
    for grouping in ['species','species_hallmark']:
        strata=collections.defaultdict(lambda:[[],[]])
        for k,rr in enumerate([one,two]):
            for r in rr:strata[r['species']+(':'+r['hallmark']if grouping=='species_hallmark'else'')][k].append(r['cdr3_length'])
        used=[]
        for name,(a,b)in strata.items():
            if min(len(a),len(b))<5:continue
            used.append({'stratum':name,'one_n':len(a),'two_n':len(b),'difference':float(np.mean(b)-np.mean(a))})
        contrasts.append({'control':grouping,'strata':used,'weighted_difference':float(np.average([u['difference']for u in used],weights=[u['one_n']*u['two_n']/(u['one_n']+u['two_n'])for u in used]))if used else None})
    # Exact-CDR3 collapse removes repeated loop lineages from the descriptive comparison.
    byc3={}
    for r in one+two:
        key=r['cdr3']
        if key not in byc3 or r['resolution']<byc3[key]['resolution']:byc3[key]=r
    c1=[r for r in byc3.values()if r['n_bonds']==1];c2=[r for r in byc3.values()if r['n_bonds']==2]
    contactsummary=[];position=collections.defaultdict(list)
    for r in rows:
        for p in r['position_contacts']:position[p['position']].append(p['distance'])
    for group in ['CDR1','CDR2','FR2']:
        for cutoff in ['4p0','4p5','5p0']:
            counts=np.array([r[f'{group}_support_residues_{cutoff}']for r in rows]);frac=np.array([r[f'{group}_cdr3_fraction_{cutoff}']for r in rows]);length=np.array([r['cdr3_length']for r in rows])
            contactsummary.append({'region':group,'cutoff':cutoff,'n':len(rows),'has_contact_n':int((counts>0).sum()),'has_contact_fraction':float((counts>0).mean()),'median_supporting_residues':float(np.median(counts)),'median_cdr3_contact_fraction':float(np.median(frac)),'length_spearman_support_count':float(spearmanr(length,counts).statistic),'length_spearman_contact_fraction':float(spearmanr(length,frac).statistic)})
    central_summary=[]
    for group in ['CDR1','CDR2','FR2']:
        for cutoff in ['4p0','4p5','5p0']:
            valid=[r for r in rows if r['central_cdr3_length']>0];counts=np.array([r[f'{group}_central_support_residues_{cutoff}']for r in valid]);frac=np.array([r[f'{group}_central_cdr3_fraction_{cutoff}']for r in valid]);length=np.array([r['cdr3_length']for r in valid])
            central_summary.append({'region':group,'cutoff':cutoff,'n':len(valid),'has_contact_n':int((counts>0).sum()),'has_contact_fraction':float((counts>0).mean()),'median_supporting_residues':float(np.median(counts)),'median_cdr3_contact_fraction':float(np.median(frac)),'length_spearman_support_count':float(spearmanr(length,counts).statistic),'length_spearman_contact_fraction':float(spearmanr(length,frac).statistic)})
    centralpos=collections.defaultdict(list)
    for r in rows:
        for q in r['position_contacts']:
            if q['central_distance']is not None:centralpos[q['position']].append(q['central_distance'])
    pc=[{'position':p,'region':next(q['region']for r in rows for q in r['position_contacts']if q['position']==p),'n':len(v),'fraction_4p5':float(np.mean(np.array(v)<=4.5)),'central_fraction_4p5':float(np.mean(np.array(centralpos[p])<=4.5))if centralpos[p]else None}for p,v in position.items()]
    pc.sort(key=lambda r:-r['fraction_4p5'])
    sensitivity=[]
    for cutoff in [2.1,2.3,2.5]:
        a=[];b=[]
        for r in rows:
            if not r['all_cys_sg_observed']:continue
            bonds=[b for b in r['sg_pairs_under2p8']if 1.8<=b['distance']<=cutoff];cnt=collections.Counter(v for b in bonds for v in[b['a'],b['b']]);canonical=any({b['a'],b['b']}=={'23','104'}for b in bonds)
            if not canonical or any(v>1 for v in cnt.values()):continue
            if r['cysteines']==2 and len(bonds)==1:a.append(r['cdr3_length'])
            if r['cysteines']==4 and len(bonds)==2:b.append(r['cdr3_length'])
        sensitivity.append({'SG_cutoff':cutoff,'one_n':len(a),'two_n':len(b),'difference':float(np.mean(b)-np.mean(a))})
    result={'complete_unique_domains':len(rows),'one_bond':summary(one),'two_bonds':summary(two),'difference':float(y2.mean()-y1.mean()),'difference_bootstrap_interval':np.quantile(diff,[.025,.975]).tolist(),'bond_topologies':dict(collections.Counter(r['topology']for r in two)),'species_controls':contrasts,'exact_cdr3_collapse':{'one':summary(c1),'two':summary(c2)},'distance_sensitivity':sensitivity,'contacts':contactsummary,'central_contacts':central_summary,'position_contacts':pc,'interpretation':'SG geometry in observed experimental structures; not solution-state bond measurements or a proof of stabilizing energy. Sequence deduplication does not make publications or clone families independent.'}
    (RESULTS/'structural_summary.json').write_text(json.dumps(result,indent=2))
    flat=[{k:v for k,v in r.items()if k not in ['position_contacts','bonds','sg_pairs_under2p8','ca_trace','cys_sg','cdr3_residue_support','nonlocal_contact_edges']}for r in rows];pd.DataFrame(flat).to_csv(RESULTS/'experimental_domains.csv',index=False)
    (RESULTS/'one_two_structure_ids.json').write_text(json.dumps({'one':[r['instance']for r in one],'two':[r['instance']for r in two]},indent=2));log({k:v for k,v in result.items()if k in ['complete_unique_domains','one_bond','two_bonds','difference','bond_topologies']})

def matched_binary(a,y,strata,g):
    results=[]
    for pg in sorted(set(g)):
        z=g==pg;aa=a[z];yy=y[z];_,st=np.unique(strata[z],return_inverse=True);n=st.max()+1
        n1=np.bincount(st[aa],minlength=n);n0=np.bincount(st[~aa],minlength=n);s1=np.bincount(st[aa],weights=yy[aa],minlength=n);s0=np.bincount(st[~aa],weights=yy[~aa],minlength=n);ok=(n1>=10)&(n0>=10)
        if not ok.any():continue
        covered=int((n1[ok]+n0[ok]).sum());w=n1[ok]*n0[ok]/(n1[ok]+n0[ok]);delta=s1[ok]/n1[ok]-s0[ok]/n0[ok]
        results.append({'programme':str(pg),'difference':float(np.average(delta,weights=w)),'covered_n':covered,'coverage':covered/int(z.sum()),'strata':int(ok.sum())})
    used=[r for r in results if r['covered_n']>=500 and r['coverage']>=.05];v=np.array([r['difference']for r in used]);rng=np.random.default_rng(20261123)
    return {'programmes':results,'eligible_programmes':len(v),'mean_difference':float(v.mean())if len(v)else None,'positive_programmes':int((v>0).sum()),'interval':np.quantile(v[rng.integers(len(v),size=(10000,len(v)))].mean(1),[.025,.975]).tolist()if len(v)>=3 else None}

def sequence():
    d,ix=data();pr=pd.read_parquet(OLD/'provenance.parquet').iloc[ix];raw=d['raw_positions'][ix];y=d['y'][ix].astype(float);g=d['programme'][ix];x=d['X'][ix];names=d['names'].tolist();c=AA.index('C')+1
    n1=pr.cdr1.str.count('C').to_numpy();n2=pr.cdr2.str.count('C').to_numpy();n3=pr.cdr3.str.count('C').to_numpy()
    sample=pd.read_parquet(OLD/'sample.parquet',columns=['sequence_id','framework_aa']).iloc[ix]
    assert np.array_equal(sample.sequence_id.map(bytes.hex).to_numpy(),pr.sequence_id.to_numpy())
    nfw=sample.framework_aa.str.count('C').to_numpy();base_nfw=(raw[:,np.array(FW)-1]==c).sum(1)
    canonical=(raw[:,22]==c)&(raw[:,103]==c);canonical_count=(raw[:,22]==c).astype(int)+(raw[:,103]==c).astype(int)
    total=n1+n2+n3+nfw;outside=n1+n2+nfw-canonical_count
    classes=np.full(len(ix),'other / ambiguous',object)
    classes[canonical&(total==2)]='canonical pair only'
    pair=canonical&(total==4)&(n3==1)&(outside==1)
    classes[pair&(n1==1)]='CDR1–CDR3 compatible'
    classes[pair&(n2==1)]='CDR2–CDR3 compatible'
    classes[pair&(raw[:,54]==c)]='FR2(55)–CDR3 compatible'
    classes[pair&(n1==0)&(n2==0)&(raw[:,54]!=c)]='other framework–CDR3 compatible'
    classes[canonical&(total==4)&(n3==2)&(outside==0)]='intra-CDR3 compatible'
    groupstats=[]
    for k in sorted(set(classes)):
        q=classes==k;groupstats.append({'topology':k,'n':int(q.sum()),'mean':float(y[q].mean()),'median':float(np.median(y[q])),'p10':float(np.quantile(y[q],.1)),'p90':float(np.quantile(y[q],.9)),'programmes':len(set(g[q])),'per_programme':[{'programme':str(pg),'n':int((q&(g==pg)).sum()),'mean':float(y[q&(g==pg)].mean())}for pg in sorted(set(g[q]))]})
    # Mask candidate cysteine sites from framework-only V matching; retain ties.
    refs=np.load(OLD/'reference_arrays.npz');v=refs['v'];vp=[p for p in refs['v_positions']if p not in set(HALL+[38,40,54,55,66,78])];dist=np.zeros((len(y),len(v)),np.uint8)
    for p in vp:dist+=((raw[:,p-1,None]!=v[None,:,p-1])&(raw[:,p-1,None]>0)).astype(np.uint8)
    best=dist.min(1);ties=np.ascontiguousarray(np.packbits(dist==best[:,None],axis=1));_,vg=np.unique(ties.view(f'V{ties.shape[1]}').ravel(),return_inverse=True)
    hallmark=[''.join(AA[z-1]if z else'-'for z in rr)for rr in raw[:,np.array(HALL)-1]];jgroup=x[:,names.index('J_reference')]
    base=[g,vg,jgroup,np.digitize(best,[4,7,11]),hallmark,pr.cdr1.str.len().to_numpy(),pr.cdr2.str.len().to_numpy()];strata=pd.MultiIndex.from_arrays(base).factorize()[0]
    predictors={'CDR1_cysteine':n1>0,'CDR2_cysteine':n2>0,'C55':raw[:,54]==c,'any_extra_outside_CDR3':outside>0}
    contrasts={k:matched_binary(a,y,strata,g)for k,a in predictors.items()}
    # CDR3 is used here as an outcome: does an external cysteine predict an extra CDR3 cysteine at fixed length?
    fixedlen=pd.MultiIndex.from_arrays(base+[y]).factorize()[0]
    pairconsistency={k:matched_binary(a,(n3>0).astype(float),fixedlen,g)for k,a in predictors.items()}
    # Same analyses after stricter near-CDR3 collapse.
    near=np.load(OLD/'near_representatives.npz')['keep'][ix]
    nearcontrasts={k:matched_binary(a[near],y[near],strata[near],g[near])for k,a in predictors.items()}
    canonical_contrasts={k:matched_binary(a[canonical],y[canonical],strata[canonical],g[canonical])for k,a in predictors.items()}
    np.savez_compressed(OUT/'sequence_topology.npz',row_index=ix,topology=np.array(classes,dtype=str),cdr3_cysteines=n3,external_cysteines=outside,canonical=canonical)
    result={'n':len(ix),'groups':groupstats,'external_anchor_length_contrasts':contrasts,'near_external_anchor_length_contrasts':nearcontrasts,'canonical_pair_external_anchor_length_contrasts':canonical_contrasts,'external_anchor_to_cdr3_cysteine_at_fixed_length':pairconsistency,
            'count_audit':{'full_framework_vs_base_position_discrepancies':int((nfw!=base_nfw).sum()),'noncanonical_pair_n':int((~canonical).sum())},
            'qualification':'Topology classes are sequence-compatible hypotheses, not observed bonds. CDR3 cysteine status is used descriptively/as an outcome, never as a forward length predictor. Matched strata: programme, cysteine-site-masked V-reference tie group, J proxy, mutation bin, tetrad and CDR1/2 lengths. Full framework cysteine counts include insertions; prediction models retain their predefined base-position framework count.'}
    (RESULTS/'sequence_summary.json').write_text(json.dumps(result,indent=2));log('Sequence cysteine contrasts complete')

if __name__=='__main__':
    import sys
    {'structure':structural,'sequence':sequence}[sys.argv[1]]()
