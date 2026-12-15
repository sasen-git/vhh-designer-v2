"""Midpoint contact profiles, reach and intraloop/antigen support."""
import collections,json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from common import OUT,RESULTS,log

def getrows():
    raw=[json.loads(s)for s in (OUT/'experimental_structures.jsonl').open()];raw.sort(key=lambda r:(r['resolution'],r['pdb'],r['chain']));chosen={}
    for r in raw:
        if r['loops_complete']:chosen.setdefault(r['sequence'],r)
    return list(chosen.values())

def window(L,width=2):
    a=np.arange(L);return (a>=L/3)&(a<2*L/3)if width=='third'else abs(a-(L-1)/2)<=width

def fraction(rs,group,mask,cutoff):
    vals=[q[group]for q,m in zip(rs,mask)if m];return float(np.mean([v is not None and v<=cutoff for v in vals]))if vals else None

def wilson(k,n):
    if not n:return[None,None]
    z=1.95996398454;p=k/n;den=1+z*z/n;mid=(p+z*z/(2*n))/den;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den;return[mid-half,mid+half]

def describe():
    structures=getrows();rows=[]
    for r in structures:
        L=r['cdr3_length'];mask=window(L);q={k:r[k]for k in ['instance','pdb','chain','sequence','cdr1','cdr2','cdr3','cdr3_length','resolution','species','hallmark','citation','n_bonds','n_extra_bonds','canonical_bond','all_cys_sg_observed','ambiguous_bonds','topology','antigen_atoms_observed']};support=r['cdr3_residue_support']
        for group in ['framework','CDR1','CDR2','FR2','nonCDR3','self_nonlocal','antigen']:
            q[group+'_mid_fraction']=fraction(support,group,mask,4.5)
            if group=='antigen'and not r['antigen_atoms_observed']:q[group+'_mid_fraction']=None
        q['mid_sequence']=''.join(a for a,m in zip(r['cdr3'],mask)if m);q['mid_positions']=[s['position']for s,m in zip(support,mask)if m]
        for group in ['framework','nonCDR3']:
            f=q[group+'_mid_fraction'];q[group+'_class']='contacting'if f>=.5 else'detached'if f==0 else'mixed'
        ca={v['position']:np.array(v['xyz'])for v in r['ca_trace']};c3=np.array([v['xyz']for v in r['ca_trace']if v['region']=='CDR3'])
        if '104'in ca and'118'in ca:
            base=(ca['104']+ca['118'])/2;rr=np.linalg.norm(c3-base,axis=1);q['reach']=float(rr.max());q['compactness']=L/q['reach'];q['mid_distance_from_base']=float(rr[mask].mean())
        else:q['reach']=q['compactness']=q['mid_distance_from_base']=None
        rows.append(q)
    df=pd.DataFrame(rows);df['length_bin']=pd.cut(df.cdr3_length,[-np.inf,12,16,20,np.inf],labels=['≤12','13–16','17–20','≥21']).astype(str);valid=df.cdr3_length>=9
    summaries=[]
    for label,subset in [('all ≥9',df[valid])]+[(label,g)for label,g in df[valid].groupby('length_bin',sort=False)]+[('long ≥18',df[df.cdr3_length>=18])]:
        d={'group':label,'n':len(subset),'mean_length':float(subset.cdr3_length.mean())}
        for group in ['framework','nonCDR3']:
            d[group+'_classes']=subset[group+'_class'].value_counts().to_dict();k=int((subset[group+'_class']=='contacting').sum());d[group+'_contacting_fraction']=k/len(subset);d[group+'_contacting_interval']=wilson(k,len(subset))
        for group in ['framework','CDR1','CDR2','FR2','nonCDR3','self_nonlocal','antigen']:d[group+'_mean_mid_fraction']=float(subset[group+'_mid_fraction'].mean())
        d['antigen_observed_n']=int((subset.antigen_atoms_observed>0).sum());summaries.append(d)
    sensitivity=[]
    for width in [1,2,3,'third']:
        for cutoff in [4.,4.5,5.]:
            for label,rr in [('all ≥9',[r for r in structures if r['cdr3_length']>=9]),('long ≥18',[r for r in structures if r['cdr3_length']>=18])]:
                v=np.array([fraction(r['cdr3_residue_support'],'framework',window(r['cdr3_length'],width),cutoff)for r in rr]);sensitivity.append({'window_halfwidth':width,'cutoff':cutoff,'group':label,'n':len(v),'contacting_fraction':float(np.mean(v>=.5)),'detached_fraction':float(np.mean(v==0))})
    # Within-sequence profile: every structure contributes one mean per occupied bin.
    profiles=[]
    for label in ['≤12','13–16','17–20','≥21']:
        ids=set(df[valid&(df.length_bin==label)].instance);rr=[r for r in structures if r['instance']in ids]
        for group in ['framework','CDR1','CDR2','nonCDR3','self_nonlocal']:
            for b in range(10):
                vals=[]
                for r in rr:
                    L=r['cdr3_length'];bins=np.minimum(9,((np.arange(L)+.5)*10/L).astype(int));mask=bins==b
                    if mask.any():vals.append(fraction(r['cdr3_residue_support'],group,mask,4.5))
                profiles.append({'length_bin':label,'region':group,'relative_position':(b+.5)/10,'n':len(vals),'fraction':float(np.mean(vals))if vals else None})
    correlation={g:float(spearmanr(df.loc[valid,'cdr3_length'],df.loc[valid,g+'_mid_fraction']).statistic)for g in ['framework','CDR1','CDR2','nonCDR3','self_nonlocal']}
    # Keep geometry comparisons at equal length; no causal or independent-energy claim.
    comparisons=[]
    for cls,g in df[valid].groupby('framework_class'):
        comparisons.append({'class':cls,'n':len(g),'mean_length':float(g.cdr3_length.mean()),'median_reach':float(g.reach.median()),'median_compactness':float(g.compactness.median()),'mean_self_mid_fraction':float(g.self_nonlocal_mid_fraction.mean()),'mean_antigen_mid_fraction':float(g.antigen_mid_fraction.mean()),'antigen_observed_n':int(g.antigen_mid_fraction.notna().sum())})
    result={'n':len(df),'primary_n':int(valid.sum()),'primary_publications':int(df.loc[valid,'citation'].nunique()),'summary':summaries,'sensitivity':sensitivity,'profiles':profiles,'length_correlations':correlation,'classes':comparisons,'definition':'Midpoint ±2 positions: 5 residues at odd length, 4 at even length. Contacting: at least half touch framework within 4.5 Å; detached: none. Primary length >=9. These are contact classes, not canonical kink-angle labels.'}
    df.to_parquet(OUT/'midpoint_domains.parquet',index=False);df.drop(columns=['sequence','mid_positions']).to_csv(RESULTS/'midpoint_domains.csv',index=False);(RESULTS/'midpoint_summary.json').write_text(json.dumps(result,indent=2));log({k:v for k,v in result.items()if k in ['primary_n','length_correlations','classes']})

if __name__=='__main__':describe()
