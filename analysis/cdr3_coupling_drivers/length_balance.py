"""CDR1/2 length covariance and explicit pairwise compensation denominators."""
from common import *
p=pd.read_parquet(N/'domains.parquet');p['component']=np.load(N/'panel_components_r1.npy')[p.node.to_numpy()]
p=p[p.single_programme&p.cdr3_length.ge(8)].copy();rows=[]
for variant,cols in [('ancestry',['study','species','V','J','cdr3_length']),('exact_framework',['study','species','framework_aa','cdr3_length']),('without_cevica',['study','species','V','J','cdr3_length'])]:
    part=p[p.programme!='PRJNA756264']if variant=='without_cevica'else p
    for pg,g in part.groupby('programme'):
        w=1/g.groupby('component').component.transform('size').to_numpy();group=codes(g,cols);x=demean(g.cdr1_length.to_numpy(float),group,w);y=demean(g.cdr2_length.to_numpy(float),group,w);active=abs(x)>1e-9;blocks=g.loc[active,'component'].nunique()
        if blocks<20 or np.sum(w*x*x)<1e-8:continue
        beta=np.sum(w*x*y)/np.sum(w*x*x);corr=np.sum(w*x*y)/np.sqrt(np.sum(w*x*x)*np.sum(w*y*y))if np.sum(w*y*y)>0 else 0
        rows.append({'variant':variant,'programme':pg,'slope':beta,'correlation':corr,'informative_components':blocks,'domains':len(g)})
pg=pd.DataFrame(rows);pg.to_csv(R/'length_slopes_by_programme.csv',index=False);res=[]
for v,g in pg.groupby('variant'):
    for metric in ['slope','correlation']:res.append({'variant':v,'metric':metric,**programme_test(g[metric])})
for r,z in zip(res,bh([x['p']for x in res])):r['q_length_family']=float(z)
pd.DataFrame(res).to_csv(R/'length_compensation_tests.csv',index=False)
q=pd.read_parquet(N/'pair_features.parquet');q=q[q.relation.eq(0)&q.same_VJ&q.same_study&q['null'].ge(0)].copy();full=pd.read_parquet(N/'domains.parquet');a=q.a.to_numpy();summary=[];pgout=[];joint=[]
for label,column in [('near','b'),('control','null')]:
    b=q[column].to_numpy();d1=full.cdr1_length.to_numpy()[b]-full.cdr1_length.to_numpy()[a];d2=full.cdr2_length.to_numpy()[b]-full.cdr2_length.to_numpy()[a];anychange=(d1!=0)|(d2!=0);both=(d1!=0)&(d2!=0)
    vals=pd.DataFrame({'distance':q.distance.to_numpy(),'programme':q.anchor_programme.to_numpy(),'component':q.component.to_numpy(),'both_same':100*(~anychange),'one_changed':100*(anychange&~both),'opposing':100*(d1*d2<0),'same_direction':100*(d1*d2>0),'exact_compensation':100*(both&(d1+d2==0)),'total_abs_change':abs(d1+d2),'sum_abs_changes':abs(d1)+abs(d2),'d1':d1,'d2':d2})
    cols=['both_same','one_changed','opposing','same_direction','exact_compensation','total_abs_change','sum_abs_changes']
    block=vals.groupby(['distance','programme','component'])[cols].mean();pg=block.groupby(['distance','programme']).mean();n=block.groupby(['distance','programme']).size();pg=pg[n>=20];pg['components']=n;pg=pg.reset_index();pg['pair_type']=label;pgout.append(pg)
    for d,g in pg.groupby('distance'):
        for metric in cols:summary.append({'distance':int(d),'pair_type':label,'metric':metric,**programme_test(g[metric])})
    # Conditional denominators: among one/both loops changed, and both changed.
    for name,mask in [('any_length_change',anychange),('both_lengths_changed',both)]:
        v=vals[mask];bb=v.groupby(['distance','programme','component'])[['opposing','exact_compensation']].mean();pp=bb.groupby(['distance','programme']).mean();nn=bb.groupby(['distance','programme']).size();pp=pp[nn>=10].reset_index()
        for d,g in pp.groupby('distance'):
            for metric in ['opposing','exact_compensation']:summary.append({'distance':int(d),'pair_type':label,'metric':metric+'_given_'+name,**programme_test(g[metric])})
    if label=='near':
        j=vals.groupby(['distance','programme','component','d1','d2']).size().rename('n').reset_index();j['weight']=j.n/j.groupby(['distance','programme','component']).n.transform('sum');j=j.groupby(['distance','programme','d1','d2']).weight.sum().reset_index();j['frequency']=j.weight/j.groupby(['distance','programme']).weight.transform('sum');allowed=set(zip(pg.distance,pg.programme));j=j[[tuple(v)in allowed for v in j[['distance','programme']].to_numpy()]];den=j.groupby('distance').programme.nunique();joint=j.groupby(['distance','d1','d2']).frequency.sum().reset_index();joint.frequency/=joint.distance.map(den);assert np.allclose(joint.groupby('distance').frequency.sum(),1);joint.to_csv(R/'paired_length_change_heatmap.csv',index=False)
pd.DataFrame(summary).to_csv(R/'paired_length_summary.csv',index=False);pd.concat(pgout).to_csv(R/'paired_length_by_programme.csv',index=False)
# Equal component and programme summaries of total-loop length versus exact CDR3.
p['cdr12_total']=p.cdr1_length+p.cdr2_length;p['all_cdr_total']=p.cdr12_total+p.cdr3_length
b=p.groupby(['programme','cdr3_length','component'])[['cdr1_length','cdr2_length','cdr12_total','all_cdr_total']].mean();g=b.groupby(['programme','cdr3_length']).mean();n=b.groupby(['programme','cdr3_length']).size();g=g[n>=20].reset_index();g.groupby('cdr3_length').agg(cdr1=('cdr1_length','mean'),cdr2=('cdr2_length','mean'),cdr12=('cdr12_total','mean'),all_cdrs=('all_cdr_total','mean'),programmes=('programme','size')).to_csv(R/'total_lengths_by_cdr3_length.csv')
log(pd.DataFrame(res).to_string(index=False))
