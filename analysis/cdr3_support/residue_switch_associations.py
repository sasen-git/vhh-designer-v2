"""Exploratory within-study/ancestry/length-stratum association scan.

These estimates localize signals; they are not independent discovery validation.
"""
import json
import numpy as np
import pandas as pd
from scipy import stats
from threadpoolctl import threadpool_limits
import residue_switch_data as d
from common import AA,log
from controlled_common import bh

def feature_bank(q,x,names,cat,blocks):
    values=[];labels=[];kinds=[]
    for j,name in enumerate(names):
        if blocks[j]=='D' or name=='L':continue
        if cat[j]:
            for level in np.unique(x[:,j]):
                m=x[:,j]==level
                if m.sum()<25 or (~m).sum()<25 or q.group[m].nunique()<3 or q.group[~m].nunique()<3:continue
                values.append(m.astype(float));labels.append(f'{name}={AA[int(level)-1]if level else "-"}');kinds.append('identity')
        else:
            col=x[:,j].astype(float)
            if col.std()<1e-8:continue
            # Numeric effects are per observed standard deviation; raw columns retained in data.
            values.append((col-col.mean())/col.std());labels.append(str(name));kinds.append('numeric_per_SD')
    for name,col in [('CDR1_has_C',q.cdr1.str.contains('C').to_numpy(float)),('C3_has_C_binary',q.cdr3.str.contains('C').to_numpy(float))]:
        values.append(col);labels.append(name);kinds.append('binary')
    return np.column_stack(values),labels,kinds

def residual_matrix(q,a,x,y,keys,extra=None):
    strata=pd.MultiIndex.from_frame(keys).factorize()[0];_,iv,n=np.unique(strata,return_inverse=True,return_counts=True)
    groups,gi=np.unique(q.group,return_inverse=True);G=len(groups);N=len(q)
    def center(v):
        v=np.asarray(v,float);s=np.zeros((len(n),)+(v.shape[1:]));np.add.at(s,iv,v);return v-s[iv]/n[iv].reshape((-1,)+(1,)*(v.ndim-1))
    # Exact study x V/J x length strata. Avoid projecting mutation burden into
    # rare exposure groups that have no actual within-stratum outcome overlap.
    xx=center(x);yy=center(y);raw_xx=xx.copy();raw_yy=yy.copy();rank=0
    if extra is not None:
        z=center(np.asarray(extra,float).reshape(-1,1));u,s,_=np.linalg.svd(z,full_matrices=False);rank=int((s>max(z.shape)*np.finfo(float).eps*max(s[0],1)).sum());Q=u[:,:rank]
        xx-=Q@(Q.T@xx);yy-=Q@(Q.T@yy)
    den=(xx*xx).sum(0);ok=den>1e-6;beta=np.divide(xx.T@yy,den,out=np.zeros(x.shape[1]),where=ok)
    # For each univariate partial regression, cluster scores by programme.
    scores=np.zeros((G,x.shape[1]));np.add.at(scores,gi,xx*(yy[:,None]-xx*beta))
    df=max(1,N-len(n)-rank-1);se=np.sqrt((scores*scores).sum(0)*G/max(1,G-1)*(N-1)/df)/np.maximum(den,1e-16)
    informative=(abs(raw_xx)>1e-8)&(abs(raw_yy[:,None])>1e-8)
    exposure=np.zeros((G,x.shape[1]));np.add.at(exposure,gi,informative);active=(exposure>0).sum(0);tdf=np.maximum(1,active-1)
    pv=2*stats.t.sf(np.divide(abs(beta),se,out=np.zeros_like(beta),where=se>1e-12),tdf);pv[~ok]=np.nan;crit=stats.t.ppf(.975,tdf)
    info_n=informative.sum(0);supported=(active>=5)&(info_n>=100)&(den>=10)
    pv[~supported]=np.nan
    return beta,se,beta-crit*se,beta+crit*se,pv,den,active,len(n),info_n,supported

def main():
    c=pd.read_csv(d.R/'candidates.csv');genes=pd.read_parquet(d.D/'provider_gene_calls.parquet').set_index('id');rows=[];descriptive=[];matched=[]
    for case in c[c.model_eligible]['case']:
        rec,q,raw,y,classes,x,names,cat,blocks,a=d.load_case(case);X,labels,kinds=feature_bank(q,x,names,cat,blocks)
        gg=genes.reindex(q.id).reset_index();c1=q.cdr1.str.contains('C').to_numpy();c3=q.cdr3.str.contains('C').to_numpy()
        # Descriptive source-stratified two-cysteine table; percentages are not adjusted estimates.
        for group,ix in q.groupby('group').groups.items():
            for u in [False,True]:
                for v in [False,True]:
                    ii=np.array(ix);m=(c1[ii]==u)&(c3[ii]==v);yy=y[ii[m]]
                    for k,aa in enumerate(classes):descriptive.append(dict(case=case,group=group,CDR1_C=u,CDR3_C=v,outcome=aa,n=len(yy),count=int((yy==k).sum())))
        for quality in ['proxy','consistent_calls','species_match']:
            keep=np.ones(len(q),bool)if quality=='proxy'else gg.consistent_primary_VJ.fillna(False).to_numpy(bool)
            if quality=='species_match':keep &= gg.all_V_species_match.fillna(False).to_numpy(bool)
            qq=q[keep].reset_index(drop=True);aa=a[keep].reset_index(drop=True);gene=gg[keep].reset_index(drop=True)
            if len(qq)<100 or qq.group.nunique()<4:continue
            keys=pd.DataFrame({'study':qq.group,'length':qq.L.astype(int)})
            if quality=='proxy':keys['V']=aa.V_proxy;keys['J']=aa.J_proxy
            else:keys['V']=gene.V_call_reference_species+':'+gene.V_call;keys['J']=gene.J_call_reference_species+':'+gene.J_call;keys['species']=gene.species_call
            # Binary C vs A / T vs S, or each member of a three-way outcome.
            outcomes=range(len(classes))if len(classes)>2 else [1]
            for k in outcomes:
                yy=(y[keep]==k).astype(float);res=residual_matrix(qq,aa,X[keep],yy,keys)
                for j,label in enumerate(labels):
                    beta,se,lo,hi,p,ss,active,ns,info_n,supported=[v[j]if isinstance(v,np.ndarray)else v for v in res]
                    rows.append(dict(case=case,quality=quality,outcome=classes[k],feature=label,feature_kind=kinds[j],n=len(qq),groups=qq.group.nunique(),strata=ns,effect=beta,se=se,low=lo,high=hi,p=p,residual_ss=ss,active_groups=int(active),informative_rows=int(info_n),supported=bool(supported)))
                # Test cysteine features jointly: can CDR3 C add after CDR1 C, and vice versa?
                for name,target,other in [('C3_has_C_given_CDR1_C',c3,c1),('CDR1_has_C_given_C3_C',c1,c3)]:
                    res=residual_matrix(qq,aa,target[keep,None],yy,keys,other[keep])
                    beta,se,lo,hi,p,ss,active,ns,info_n,supported=[v[0]if isinstance(v,np.ndarray)else v for v in res]
                    rows.append(dict(case=case,quality=quality,outcome=classes[k],feature=name,feature_kind='binary_joint',n=len(qq),groups=qq.group.nunique(),strata=ns,effect=beta,se=se,low=lo,high=hi,p=p,residual_ss=ss,active_groups=int(active),informative_rows=int(info_n),supported=bool(supported)))
            if case in ['FERG_55','FARG_55','FQRL_57','FGRG_55','FQRG_55']:
                # Report exact-stratum exposure/outcome overlap and study-specific MH odds ratios.
                for label,ex in [('CDR1_has_C',c1[keep]),('C3_has_C',c3[keep])]:
                    target=(y[keep]==(classes.index('C')if 'C'in classes else 1));tab=keys.copy();tab['ex']=ex;tab['target']=target
                    for group,dd in tab.groupby('study'):
                        num=den=0.;nr=ns=0;ev=var=obs=0.
                        for _,ss in dd.groupby(list(keys.columns),dropna=False):
                            n=len(ss);m=ss.ex.sum();v=ss.target.sum();both=(ss.ex&ss.target).sum()
                            if min(m,n-m,v,n-v)==0:continue
                            b=m-both;cc=v-both;no=n-m-v+both;num+=both*no/n;den+=b*cc/n;nr+=n;ns+=1;obs+=both;ev+=m*v/n;var+=m*v*(n-m)*(n-v)/(n*n*(n-1))
                        matched.append(dict(case=case,quality=quality,group=group,exposure=label,informative_strata=ns,informative_rows=nr,MH_numerator=num,MH_denominator=den,MH_OR=num/den if den else np.inf,score=obs-ev,variance=var))
        log(f'{case}: conditional scan {len(labels)} features')
    out=pd.DataFrame(rows);out['q_exploratory']=bh(out.p);out.to_csv(d.R/'within_gene_associations.csv.gz',index=False)
    pd.DataFrame(descriptive).to_csv(d.R/'cysteine_states_by_study.csv',index=False);pd.DataFrame(matched).to_csv(d.R/'cysteine_matched_studies.csv',index=False)
    log(f'Completed {len(out):,} exploratory conditional associations')

if __name__=='__main__':
    with threadpool_limits(limits=2):main()
