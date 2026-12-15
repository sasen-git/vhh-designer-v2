"""Auditable, small-study-aware within-stratum association estimators."""
import os
os.environ.setdefault('OMP_NUM_THREADS','2')
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/vhh-batch1-mplconfig')
import itertools, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.preprocessing import SplineTransformer

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
D=ROOT/'data_library/derived/germline-batch1-v1'
R=HERE/'results'
for p in (D,R,R/'figures'): p.mkdir(parents=True,exist_ok=True)
AA='ACDEFGHIKLMNPQRSTVWY'
SITES=[42,52,55,62,66,80]
CONTRASTS=[(42,'F','Y'),(52,'G','L'),(52,'F','L'),(52,'W','L'),(55,'C','A'),(62,'D','G'),(66,'Y','N'),(80,'R','S')]
def dump(path,value):
    def enc(v):
        if isinstance(v,np.generic):return v.item()
        if isinstance(v,np.ndarray):return v.tolist()
        raise TypeError(type(v))
    Path(path).write_text(json.dumps(value,indent=2,default=enc,allow_nan=True)+'\n')
def bh24(ps,m=24):
    a=np.asarray(ps,float);o=np.argsort(a);q=np.minimum.accumulate((a[o]*m/np.arange(1,len(a)+1))[::-1])[::-1];out=np.empty_like(a);out[o]=np.minimum(q,1);return out
def codes(df,cols):
    return pd.MultiIndex.from_frame(df[cols].fillna('unknown').astype(str)).factorize(sort=False)[0]

def ancestry(raw,exclude=()):
    refs=np.load(ROOT/'data_library/derived/cdr3-prediction-v1/reference_arrays.npz')
    names=[x['name'] for x in json.load(open(ROOT/'analysis/association_atlas/references/translated.json'))['functional_references']]
    vp=np.array([int(p) for p in refs['v_positions'] if p not in exclude]);jp=refs['j_positions']
    vd=np.zeros((len(raw),len(names)),np.uint8);jd=np.zeros((len(raw),len(refs['j'])),np.uint8)
    for p in vp:vd+=((raw[:,p-1,None]!=refs['v'][None,:,p-1])&(raw[:,p-1,None]>0)).astype(np.uint8)
    for p in jp:jd+=((raw[:,p-1,None]!=refs['j'][None,:,p-118])&(raw[:,p-1,None]>0)).astype(np.uint8)
    vt=vd==vd.min(1)[:,None];jt=jd==jd.min(1)[:,None]
    # Encode tie patterns once, not with hundreds of thousands of Python loops.
    def labels(t,names):
        unique,inv=np.unique(np.packbits(t,axis=1),axis=0,return_inverse=True)
        bits=np.unpackbits(unique,axis=1)[:,:len(names)]
        strings=np.array(['|'.join(np.asarray(names)[b.astype(bool)]) for b in bits])
        return strings[inv]
    best=vd.min(1);nextdist=np.where(vd>best[:,None],vd,255).min(1)
    return pd.DataFrame({'V':labels(vt,names),'J':labels(jt,list(map(str,range(jd.shape[1])))),
        'V_ties':vt.sum(1),'J_ties':jt.sum(1),'V_mismatches':best,'J_mismatches':jd.min(1),
        'V_next_distinct_margin':nextdist.astype(int)-best,'V_coverage':(raw[:,vp-1]>0).mean(1)})

def score_flip(scores):
    scores=np.asarray(scores,float);scores=scores[np.abs(scores)>1e-12]
    g=len(scores)
    if not g:return 1.,'degenerate',0
    observed=abs(scores.sum())
    if g<=16:
        signs=1-2*((np.arange(2**g,dtype=np.uint64)[:,None]>>np.arange(g,dtype=np.uint64))&1).astype(np.int8)
        p=float(np.mean(abs(signs@scores)>=observed-1e-10));return p,'enumerated',2**g
    rng=np.random.default_rng(20261127);b=32768;hits=0
    for start in range(0,b,1024):
        z=rng.choice([-1,1],(min(1024,b-start),g));hits+=np.count_nonzero(abs(z@scores)>=observed-1e-10)
    return (hits+1)/(b+1),'monte_carlo',b

def fit(x,y,strata,clusters,z=None,*,inference=True,min_studies=5):
    """OLS with exact categorical stratum intercepts and numeric covariates.

    Retain overlap strata only. FWL; CR1 study covariance; conservative score/t p.
    No causal interpretation. `inference=False` supports deterministic LOO refits.
    """
    x=np.asarray(x,float);y=np.asarray(y,float);strata=np.asarray(strata);clusters=np.asarray(clusters)
    z=np.zeros((len(x),0)) if z is None else np.asarray(z,float)
    good=np.isfinite(x)&np.isfinite(y)&np.isfinite(z).all(1)
    x=x[good];y=y[good];z=z[good];strata=strata[good];clusters=clusters[good]
    if not len(x):return {'estimable':False,'reason':'no valid rows','n':0,'p':1.}
    _,si=np.unique(strata,return_inverse=True);n=np.bincount(si);sx=np.bincount(si,weights=x)
    overlap=(sx>0)&(sx<n);keep=overlap[si]
    x=x[keep];y=y[keep];z=z[keep];strata=strata[keep];clusters=clusters[keep]
    if len(x)<4:return {'estimable':False,'reason':'no adequate within-stratum overlap','n':len(x),'p':1.}
    _,si=np.unique(strata,return_inverse=True);n=np.bincount(si);H=len(n);N=len(x)
    def dm(a):
        if a.ndim==1:return a-np.bincount(si,weights=a)[si]/n[si]
        return np.column_stack([dm(a[:,k]) for k in range(a.shape[1])]) if a.shape[1] else a
    xr=dm(x);yr=dm(y);zd=dm(z);rank=0
    if zd.shape[1]:
        # Remove units before rank determination, then use rank-revealing SVD.
        scale=np.sqrt(np.sum(zd**2,axis=0));zd=zd[:,scale>1e-10]/scale[scale>1e-10]
        if zd.shape[1]:
            u,s,_=np.linalg.svd(zd,full_matrices=False);rank=int((s>max(zd.shape)*np.finfo(float).eps*s[0]).sum());q=u[:,:rank]
            xr-=q@(q.T@xr);yr-=q@(q.T@yr)
    den=xr@xr;df=N-H-rank-1
    if den<1e-8 or df<3:return {'estimable':False,'reason':'residual exposure/df exhausted','n':N,'strata':H,'residual_df':df,'p':1.}
    beta=float(xr@yr/den);names,ci=np.unique(clusters,return_inverse=True);G=len(names)
    exposure=np.bincount(ci,weights=xr*xr);active=exposure>max(1e-9,den*1e-10);g=int(active.sum())
    out={'estimable':True,'effect':beta,'n':N,'n_alt':int(x.sum()),'n_ref':int(N-x.sum()),'strata':H,'studies':g,'residual_df':df,'residual_exposure_ss':float(den),
         'effective_studies':float(den**2/(exposure@exposure)),'largest_study_weight':float(exposure.max()/den),'inferential':False}
    if not inference:return out
    residual=yr-beta*xr;scores=np.bincount(ci,weights=xr*residual);null_scores=np.bincount(ci,weights=xr*yr)
    if g<2:return {**out,'reason':'fewer than two contributing studies','p':1.}
    correction=g/(g-1)*(N-1)/df;se=float(np.sqrt(max(0,correction*(scores@scores)))/den);crit=stats.t.ppf(.975,g-1)
    pt=float(2*stats.t.sf(abs(beta/se),g-1)) if se>1e-12 else 1.
    pf,method,draws=score_flip(null_scores[active]);p=max(pt,pf)
    inferred=g>=min_studies and df>=8
    out.update(se=se,low=float(beta-crit*se),high=float(beta+crit*se),p_t=pt,p_flip=pf,p=p if inferred else 1.,flip_method=method,flip_draws=draws,inferential=inferred)
    if not inferred:out['reason']='sparse: fewer than five studies or eight residual degrees of freedom'
    out['study_weights']={str(k):float(v/den) for k,v in zip(names,exposure)}
    return out

def numeric(df,architecture=False):
    a=df[['V_mismatches','J_mismatches']].to_numpy(float)
    if architecture:
        a=np.column_stack([a,SplineTransformer(n_knots=4,degree=3,include_bias=False).fit_transform(df[['cdr3_length']])])
    return a
