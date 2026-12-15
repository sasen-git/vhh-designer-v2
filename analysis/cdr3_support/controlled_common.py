"""Shared ancestry proxies and publication-fixed-effect inference."""
import json,re
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.preprocessing import SplineTransformer
from common import ROOT,OUT,RESULTS,AA,FW

DEST=OUT/'controlled';RES=RESULTS/'controlled'
DEST.mkdir(exist_ok=True);RES.mkdir(exist_ok=True)
BIO={'K':'positive','R':'positive','D':'negative','E':'negative',**{a:'aromatic'for a in 'FWY'},**{a:'aliphatic'for a in 'AILMV'},**{a:'polar'for a in 'NQST'},'C':'cysteine','G':'glycine','P':'proline','H':'histidine','-':'missing'}
def charge(a):return'unknown'if a not in AA else'positive'if a in'KR'else'negative'if a in'DE'else'histidine'if a=='H'else'neutral'
REFS=np.load(OUT.parent/'cdr3-prediction-v1/reference_arrays.npz')
REFNAMES=[x['name']for x in json.loads((ROOT/'analysis/association_atlas/references/translated.json').read_text())['functional_references']]

def ancestry(raw,exclude=None):
    excluded=set(exclude or[]);vp=[p for p in REFS['v_positions']if p not in excluded];jp=[p for p in REFS['j_positions']if p not in excluded];v=REFS['v'];j=REFS['j'];vd=np.zeros((len(raw),len(v)),int);jd=np.zeros((len(raw),len(j)),int)
    for p in vp:vd+=(raw[:,p-1,None]!=v[None,:,p-1])&(raw[:,p-1,None]>0)
    for p in jp:jd+=(raw[:,p-1,None]!=j[None,:,p-118])&(raw[:,p-1,None]>0)
    vt=vd==vd.min(1)[:,None];jt=jd==jd.min(1)[:,None]
    return {'V_proxy':['|'.join(REFNAMES[k]for k in np.flatnonzero(t))for t in vt],'J_proxy':['|'.join(map(str,np.flatnonzero(t)))for t in jt],'V_mismatches':vd.min(1),'J_mismatches':jd.min(1),'V_ties':vt.sum(1),'V_coverage':(raw[:,np.array(vp)-1]>0).mean(1)}

def bh(p):
    p=np.asarray(p,float);q=np.full(len(p),np.nan);ok=np.isfinite(p);v=p[ok];order=np.argsort(v);sortedq=np.minimum.accumulate((v[order]*len(v)/np.arange(1,len(v)+1))[::-1])[::-1];z=np.empty(len(v));z[order]=np.minimum(1,sortedq);q[ok]=z;return q

def nuisance(df,length=False):
    categorical=pd.get_dummies(df[['species','V_proxy','J_proxy']],dtype=float).to_numpy();numeric=df[['V_mismatches','J_mismatches']].to_numpy(float)
    cols=[categorical,numeric]
    if length:cols.append(SplineTransformer(n_knots=4,degree=2,include_bias=False).fit_transform(df[['cdr3_length']]))
    return np.column_stack(cols)

def fixed_effect(x,y,z,groups):
    """Frisch-Waugh-Lovell coefficient with publication intercepts and clustered SE."""
    x=np.asarray(x,float);y=np.asarray(y,float);z=np.asarray(z,float);groups=np.asarray(groups);valid=np.isfinite(x)&np.isfinite(y)&np.isfinite(z).all(1);x=x[valid];y=y[valid];z=z[valid];groups=groups[valid]
    _,inv,n=np.unique(groups,return_inverse=True,return_counts=True);keep=n[inv]>=2;x=x[keep];y=y[keep];z=z[keep];groups=groups[keep]
    if len(x)<20:return {'estimable':False,'reason':'too few repeated-publication rows'}
    unique,inv,n=np.unique(groups,return_inverse=True,return_counts=True);G=len(unique);N=len(x)
    def demean(a):
        if a.ndim==1:return a-np.bincount(inv,weights=a,minlength=G)[inv]/n[inv]
        return np.column_stack([demean(a[:,k])for k in range(a.shape[1])])
    xd=demean(x);yd=demean(y);zd=demean(z);u,s,_=np.linalg.svd(zd,full_matrices=False);rank=int(np.sum(s>max(zd.shape)*np.finfo(float).eps*(s[0]if len(s)else 1)));Q=u[:,:rank];xr=xd-Q@(Q.T@xd);yr=yd-Q@(Q.T@yd);den=xr@xr;df=N-G-rank-1
    if den<1e-8 or df<8:return {'estimable':False,'reason':'insufficient within-publication overlap','n':N,'publication_groups':G,'residual_df':df}
    beta=float(xr@yr/den);res=yr-beta*xr;scores=np.bincount(inv,weights=xr*res,minlength=G);correction=G/(G-1)*(N-1)/df;se=float(np.sqrt(correction*(scores@scores))/den);active=np.bincount(inv,weights=xd*xd,minlength=G)>1e-6;active_count=int(active.sum());df_t=max(1,active_count-1);p=float(2*stats.t.sf(abs(beta/se),df_t))if se>1e-12 else (0. if abs(beta)>1e-10 else 1.);crit=stats.t.ppf(.975,df_t)
    return {'estimable':True,'effect':beta,'se':se,'low':float(beta-crit*se),'high':float(beta+crit*se),'p':p,'n':N,'publication_groups':G,'contributing_publications':active_count,'residual_df':df,'residual_exposure_ss':float(den)}

def marginal(x,y,groups):
    return clustered_slope(x,y,groups)

def clustered_slope(x,y,groups):
    x=np.asarray(x,float);y=np.asarray(y,float);X=np.column_stack([np.ones(len(x)),x]);beta=np.linalg.lstsq(X,y,rcond=None)[0];res=y-X@beta;unique,inv=np.unique(groups,return_inverse=True);G=len(unique);scores=np.zeros((G,2));np.add.at(scores,inv,X*res[:,None]);bread=np.linalg.pinv(X.T@X);cov=bread@scores.T@scores@bread*G/(G-1)*(len(y)-1)/(len(y)-2);se=float(np.sqrt(max(0,cov[1,1])));p=float(2*stats.t.sf(abs(beta[1]/se),G-1))if se>1e-12 else 1.;crit=stats.t.ppf(.975,G-1)
    return {'effect':float(beta[1]),'se':se,'low':float(beta[1]-crit*se),'high':float(beta[1]+crit*se),'p':p}

def strict_match(a,y,df):
    """Exact stratified test conditional on fixed study/ancestry/length-bin margins."""
    a=np.asarray(a,bool);y=np.asarray(y,bool);strata=pd.MultiIndex.from_arrays([df.citation,df.species,df.V_proxy,df.J_proxy,pd.cut(df.cdr3_length,[0,12,16,20,100],labels=False)]).factorize()[0];distribution=np.array([1.]);obs=0;expect=0.;numer=0.;denom=0.;used=[]
    for st in np.unique(strata):
        k=strata==st;n=int(k.sum());m=int(a[k].sum());v=int(y[k].sum());both=int((a[k]&y[k]).sum());lo=max(0,m+v-n);hi=min(m,v)
        if lo==hi:continue
        probs=stats.hypergeom.pmf(np.arange(lo,hi+1),n,m,v);distribution=np.convolve(distribution,np.r_[np.zeros(lo),probs]);obs+=both;expect+=m*v/n;b=m-both;c=v-both;d=n-m-v+both;numer+=both*d/n;denom+=b*c/n;used.append((str(df.citation.iloc[np.flatnonzero(k)[0]]),n))
    p=float(distribution[abs(np.arange(len(distribution))-expect)>=abs(obs-expect)-1e-10].sum())if used else None
    return {'informative_strata':len(used),'informative_publications':len(set(v[0]for v in used)),'informative_rows':sum(v[1]for v in used),'common_odds_ratio':numer/denom if denom>0 else None,'exact_p':p}
