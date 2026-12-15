"""Positional framework-contact profile, C55-anchored vs canonical-only, at matched CDR3 length."""
import sys,json
sys.path.insert(0,"/Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_support")
import numpy as np, pandas as pd
from controlled_common import DEST
from common import OUT

dom=pd.read_parquet(DEST/'domains.parquet')
want=set(dom.instance)
meta=dom.set_index('instance')[['cdr3_length','topology','citation','n_extra_bonds']].to_dict('index')

CUT=4.5
def profile(support,L,group='framework'):
    b=np.minimum(9,((np.arange(L)+.5)*10/L).astype(int))
    out=np.full(10,np.nan)
    d=np.array([ (s[group] if s[group] is not None else np.inf) for s in support],float)
    for k in range(10):
        m=b==k
        if m.any(): out[k]=float((d[m]<=CUT).mean())
    return out

rows=[]
with (OUT/'experimental_structures.jsonl').open() as fh:
    for line in fh:
        r=json.loads(line)
        inst=r.get('instance')
        if inst not in want: continue
        L=r['cdr3_length']; sup=r['cdr3_residue_support']
        if len(sup)!=L: continue
        rec=dict(instance=inst,L=L,topology=meta[inst]['topology'],
                 citation=meta[inst]['citation'],extra=meta[inst]['n_extra_bonds'])
        for g,tag in [('framework','fw'),('CDR2','c2'),('self_nonlocal','slf')]:
            p=profile(sup,L,g)
            for k in range(10): rec[f'{tag}{k}']=p[k]
        rows.append(rec)
P=pd.DataFrame(rows)
print('domains with profiles:',len(P),'of',len(dom))
P['grp']=np.where(P.topology=='FR2–CDR3 (55)','C55',
         np.where(P.topology=='canonical only','canonical','other'))
print(P.grp.value_counts().to_dict())

def boot_mean(vals,cites,B=4000,seed=7):
    """publication-cluster bootstrap mean"""
    vals=np.asarray(vals,float); cites=np.asarray(cites)
    ok=np.isfinite(vals); vals=vals[ok]; cites=cites[ok]
    if len(vals)<3: return np.nan,np.nan,np.nan
    u,inv=np.unique(cites,return_inverse=True); G=len(u)
    idx=[np.flatnonzero(inv==g) for g in range(G)]
    rng=np.random.default_rng(seed); out=np.empty(B)
    for b in range(B):
        pick=rng.integers(0,G,G)
        sel=np.concatenate([idx[g] for g in pick])
        out[b]=vals[sel].mean()
    return float(vals.mean()),float(np.quantile(out,.025)),float(np.quantile(out,.975))

print('\n'+'='*104)
print('A. FRAMEWORK-CONTACT PROFILE, CDR3 length 17-22 (overlapping range)')
band=P[(P.L>=17)&(P.L<=22)]
print(f"   C55 n={(band.grp=='C55').sum()} (mean L {band[band.grp=='C55'].L.mean():.1f}, "
      f"{band[band.grp=='C55'].citation.nunique()} pubs)   "
      f"canonical n={(band.grp=='canonical').sum()} (mean L {band[band.grp=='canonical'].L.mean():.1f}, "
      f"{band[band.grp=='canonical'].citation.nunique()} pubs)")
print(f"\n{'rel pos':>8}{'C55':>24}{'canonical only':>24}{'difference':>12}")
for k in range(10):
    a=band[band.grp=='C55']; b=band[band.grp=='canonical']
    ma,la,ha=boot_mean(a[f'fw{k}'],a.citation)
    mb,lb,hb=boot_mean(b[f'fw{k}'],b.citation)
    print(f"{(k+.5)/10:>8.2f}  {ma*100:>6.1f}% [{la*100:>4.0f},{ha*100:>4.0f}]  "
          f"  {mb*100:>6.1f}% [{lb*100:>4.0f},{hb*100:>4.0f}]  {(ma-mb)*100:>+9.1f}pp")

print('\n'+'='*104)
print('B. LENGTH-STRATIFIED DIFFERENCE (exact length matching, lengths with >=3 in each group)')
lens=sorted(set(P[P.grp=='C55'].L)&set(P[P.grp=='canonical'].L))
use=[L for L in lens if (P[(P.grp=='C55')&(P.L==L)].shape[0]>=3 and P[(P.grp=='canonical')&(P.L==L)].shape[0]>=3)]
nA=P[(P.grp=='C55')&P.L.isin(use)].shape[0]; nB=P[(P.grp=='canonical')&P.L.isin(use)].shape[0]
print(f"   lengths used: {use}   C55 n={nA}  canonical n={nB}")
print(f"\n{'rel pos':>8}{'mean diff (C55 - canonical)':>32}{'per-length diffs':>44}")
for k in range(10):
    ds=[];det=[]
    for L in use:
        a=P[(P.grp=='C55')&(P.L==L)][f'fw{k}'].dropna()
        b=P[(P.grp=='canonical')&(P.L==L)][f'fw{k}'].dropna()
        if len(a)<3 or len(b)<3: continue
        ds.append(a.mean()-b.mean()); det.append(f'{L}:{(a.mean()-b.mean())*100:+.0f}')
    if not ds: continue
    arr=np.array(ds)
    print(f"{(k+.5)/10:>8.2f}{arr.mean()*100:>+28.1f}pp    {' '.join(det)}")

print('\n'+'='*104)
print('C. SAME, for CDR2 contact and intra-loop contact (length 17-22)')
for tag,label in [('c2','CDR2'),('slf','loop itself')]:
    print(f'\n  {label}:')
    print(f"{'rel pos':>8}{'C55':>12}{'canonical':>12}{'diff':>10}")
    for k in range(10):
        a=band[band.grp=='C55'][f'{tag}{k}'].dropna()
        b=band[band.grp=='canonical'][f'{tag}{k}'].dropna()
        print(f"{(k+.5)/10:>8.2f}{a.mean()*100:>11.1f}%{b.mean()*100:>11.1f}%{(a.mean()-b.mean())*100:>+9.1f}pp")
P.to_csv('/private/tmp/claude-501/-Users-sasenefrem/d91061b1-6c68-4625-b1d5-b7b161bc8022/scratchpad/a2_profiles.csv',index=False)
