"""Within-stratum associations with programme-level sensitivity and support gates."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
os.environ.setdefault('OMP_NUM_THREADS','2')
import numpy as np
import pandas as pd
from scipy import stats as st

def codes(df, columns):
    return pd.MultiIndex.from_frame(df[columns].fillna('unknown').astype(str)).factorize()[0]

def adjust_p(p, by=False):
    p=np.asarray(p,float);p=np.where(np.isfinite(p),p,1.);o=np.argsort(p);n=len(p)
    q=np.minimum.accumulate((p[o]*n/np.arange(1,n+1))[::-1])[::-1]
    if by:q*=sum(1/np.arange(1,n+1))
    out=np.empty(n);out[o]=np.minimum(1,q);return out

def score_flip(scores):
    scores=np.asarray(scores);scores=scores[abs(scores)>1e-12];g=len(scores)
    if not g:return 1.
    rng=np.random.default_rng(20261130)
    if g<=16:
        signs=1-2*((np.arange(2**g,dtype=np.uint64)[:,None]>>np.arange(g,dtype=np.uint64))&1).astype(np.int8)
        return float((abs(signs@scores)>=abs(scores.sum())-1e-10).mean())
    n=16383;hit=0
    for start in range(0,n,512):
        signs=rng.choice([-1,1],(min(512,n-start),g));hit+=int((abs(signs@scores)>=abs(scores.sum())-1e-10).sum())
    return (hit+1)/(n+1)

def _fit(x,y,s,g,z, min_cell=1):
    x=np.asarray(x,float);y=np.asarray(y,float);s=np.asarray(s);g=np.asarray(g)
    z=np.zeros((len(x),0)) if z is None else np.asarray(z,float)
    good=np.isfinite(x)&np.isfinite(y)&np.isfinite(z).all(1)
    x,y,s,g,z=x[good],y[good],s[good],g[good],z[good]
    if len(x)<4:return None
    _,si=np.unique(s,return_inverse=True);n=np.bincount(si)
    mu=np.bincount(si,weights=x)/n;var=np.bincount(si,weights=(x-mu[si])**2)
    keep=var[si]>1e-10
    if min_cell>1 and set(np.unique(x))<={0.,1.}:
        a=np.bincount(si,weights=x);keep&=((a>=min_cell)&(n-a>=min_cell))[si]
    x,y,s,g,z=x[keep],y[keep],s[keep],g[keep],z[keep]
    if len(x)<4:return None
    _,si=np.unique(s,return_inverse=True);n=np.bincount(si);N=len(x);H=len(n)
    def dm(a):
        if a.ndim==1:return a-np.bincount(si,weights=a)[si]/n[si]
        return np.column_stack([dm(a[:,j]) for j in range(a.shape[1])]) if a.shape[1] else a
    xd=dm(x);yd=dm(y);zd=dm(z);rank=0
    xr=xd.copy();yr=yd.copy()
    if zd.shape[1]:
        scale=np.linalg.norm(zd,axis=0);zz=zd[:,scale>1e-10]/scale[scale>1e-10]
        if zz.shape[1]:
            u,ss,_=np.linalg.svd(zz,full_matrices=False);rank=int((ss>max(zz.shape)*np.finfo(float).eps*ss[0]).sum());Q=u[:,:rank]
            xr-=Q@(Q.T@xr);yr-=Q@(Q.T@yr)
    den=float(xr@xr);df=N-H-rank-1
    if den<1e-8 or df<3:return None
    beta=float(xr@yr/den);names,gi=np.unique(g,return_inverse=True)
    weights=np.bincount(gi,weights=xr*xr)/den;active=weights>1e-10
    res=yr-beta*xr;scores=np.bincount(gi,weights=xr*res);null=np.bincount(gi,weights=xr*yr)
    G=int(active.sum());se=np.sqrt(max(0,float(scores@scores))*G/max(1,G-1)*(N-1)/df)/den
    return dict(beta=beta,se=se,n=N,strata=H,residual_df=df,names=names,weights=weights,active=active,
                scores=null,x=x,y=y,s=s,g=g,z=z,xr=xr,yr=yr,den=den,gi=gi)

def fit(x,y,s,g,z=None,*,jackknife=True,min_cell=1):
    f=_fit(x,y,s,g,z,min_cell)
    if f is None:
        tab=pd.DataFrame({'x':np.asarray(x,float),'y':np.asarray(y,float),'s':np.asarray(s),'g':np.asarray(g)}).dropna()
        n=len(tab);eligible=tab.groupby('s').x.transform('var').fillna(0)>1e-10
        tab=tab[eligible]
        if min_cell>1 and len(tab) and set(tab.x.unique())<={0.,1.}:
            size=tab.groupby('s').x.transform('size');ones=tab.groupby('s').x.transform('sum');tab=tab[(ones>=min_cell)&(size-ones>=min_cell)]
        return dict(estimable=False,inferential=False,p=1.,p_ungated=None,reason='No adequate within-stratum variation or residual degrees of freedom',n=len(tab),strata=tab.s.nunique(),clusters=tab.g.nunique())
    beta=f['beta'];names=f['names'][f['active']];G=len(names)
    out={k:f[k] for k in ['n','strata','residual_df']}
    out.update(estimable=True,effect=beta,clusters=G,effective_clusters=float(1/sum(f['weights']**2)),largest_cluster_weight=float(max(f['weights'])),se_cr1=float(f['se']))
    pt=float(2*st.t.sf(abs(beta/f['se']),max(1,G-1))) if f['se']>1e-12 else 1.
    pf=score_flip(f['scores'][f['active']])
    per=[];loo=[]
    if jackknife:
        for name in names:
            k=f['g']!=name;ff=_fit(f['x'][k],f['y'][k],f['s'][k],f['g'][k],f['z'][k],min_cell)
            if ff:loo.append(dict(cluster=str(name),effect=ff['beta']))
            k=~k;ff=_fit(f['x'][k],f['y'][k],f['s'][k],f['g'][k],f['z'][k],min_cell)
            if ff:per.append(dict(cluster=str(name),effect=ff['beta'],n=ff['n']))
    if len(loo)==G and G>=2:
        b=np.array([r['effect'] for r in loo]);sj=float(np.sqrt((G-1)/G*sum((b-b.mean())**2)))
        pj=float(2*st.t.sf(abs(beta/sj),G-1)) if sj>1e-12 else 1.
        out.update(se_jackknife=sj,p_jackknife=pj,loo_min=float(min(b)),loo_max=float(max(b)))
    else:sj=f['se'];pj=1. if jackknife else pt
    se=max(float(f['se']),sj);crit=st.t.ppf(.975,max(1,G-1))
    supported=G>=5 and out['effective_clusters']>=4 and f['residual_df']>=8 and (not jackknife or len(loo)==G)
    out.update(low=float(beta-crit*se) if G>=2 else None,high=float(beta+crit*se) if G>=2 else None,p_cr1=pt,p_score=pf,p_ungated=max(pt,pf,pj),p=max(pt,pf,pj) if supported else 1.,inferential=supported,
               per_cluster=per,leave_one_out=loo,cluster_weights={str(k):float(v) for k,v in zip(f['names'],f['weights'])},
               positive_clusters=sum(r['effect']>0 for r in per),negative_clusters=sum(r['effect']<0 for r in per))
    if not supported:out['reason']='Sparse/concentrated support: need 5 clusters, effective support 4, residual df 8 and estimable deletion fits'
    return out
