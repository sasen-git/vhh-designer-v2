import sys
sys.path.insert(0,"/Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_support")
import numpy as np, pandas as pd
P=pd.read_csv('/private/tmp/claude-501/-Users-sasenefrem/d91061b1-6c68-4625-b1d5-b7b161bc8022/scratchpad/a2_profiles.csv')
rng=np.random.default_rng(11)

def cluster_boot_diff(a,b,col,B=6000):
    """Publication-clustered bootstrap of mean(a)-mean(b)."""
    def pack(d):
        v=d[col].to_numpy(float); c=d.citation.to_numpy(); ok=np.isfinite(v)
        v,c=v[ok],c[ok]; u,inv=np.unique(c,return_inverse=True)
        return v,[np.flatnonzero(inv==g) for g in range(len(u))]
    va,ia=pack(a); vb,ib=pack(b)
    if len(va)<3 or len(vb)<3: return (np.nan,)*4
    out=np.empty(B)
    for k in range(B):
        pa=rng.integers(0,len(ia),len(ia)); pb=rng.integers(0,len(ib),len(ib))
        sa=np.concatenate([ia[g] for g in pa]); sb=np.concatenate([ib[g] for g in pb])
        out[k]=va[sa].mean()-vb[sb].mean()
    d=va.mean()-vb.mean()
    return d,float(np.quantile(out,.025)),float(np.quantile(out,.975)),float(2*min((out<=0).mean(),(out>=0).mean()))

band=P[(P.L>=17)&(P.L<=22)]
A=band[band.topology=='FR2–CDR3 (55)']; B_=band[band.topology=='canonical only']
print('CDR2 CONTACT, C55 vs canonical-only, CDR3 length 17-22')
print(f'  C55 n={len(A)} ({A.citation.nunique()} pubs)   canonical n={len(B_)} ({B_.citation.nunique()} pubs)')
print(f"\n{'rel pos':>8}{'C55':>9}{'canon':>9}{'diff':>9}{'95% CI (clustered)':>24}{'boot p':>9}")
for k in range(10):
    c=f'c2{k}'
    d,lo,hi,p=cluster_boot_diff(A,B_,c)
    if not np.isfinite(d): continue
    print(f"{(k+.5)/10:>8.2f}{A[c].mean()*100:>8.1f}%{B_[c].mean()*100:>8.1f}%"
          f"{d*100:>+8.1f}pp  [{lo*100:>+6.1f},{hi*100:>+6.1f}]{p:>9.3f}")

print('\nLENGTH-STRATIFIED (exact length, >=3 per group), CDR2 bins 0.25/0.35/0.45')
lens=[L for L in sorted(set(P[P.topology=='FR2–CDR3 (55)'].L)&set(P[P.topology=='canonical only'].L))
      if (P[(P.topology=='FR2–CDR3 (55)')&(P.L==L)].shape[0]>=3
      and P[(P.topology=='canonical only')&(P.L==L)].shape[0]>=3)]
print(f'  lengths: {lens}')
for k in [2,3,4]:
    det=[];ds=[]
    for L in lens:
        a=P[(P.topology=='FR2–CDR3 (55)')&(P.L==L)][f'c2{k}'].dropna()
        b=P[(P.topology=='canonical only')&(P.L==L)][f'c2{k}'].dropna()
        ds.append(a.mean()-b.mean()); det.append(f'{L}:{(a.mean()-b.mean())*100:+.0f}')
    arr=np.array(ds); pos=int((arr>0).sum())
    print(f"  bin {(k+.5)/10:.2f}: mean {arr.mean()*100:+.1f}pp, positive in {pos}/{len(arr)} lengths   {' '.join(det)}")
