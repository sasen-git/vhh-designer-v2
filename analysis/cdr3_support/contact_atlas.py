"""Conditional contact distributions and residue-by-residue chemistry atlas."""
import collections,json,re
import numpy as np
import pandas as pd
from sklearn.preprocessing import SplineTransformer
from sklearn.linear_model import QuantileRegressor
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import GroupKFold
from common import OUT,RESULTS,weights,log
from midpoint import getrows,window
from midpoint_models import grouping

def run():
    rows=[r for r in getrows()if r['cdr3_length']>=9];mids=pd.read_parquet(OUT/'midpoint_domains.parquet').set_index('instance');flat=[];summary=[]
    def binlabel(L):return'9–12'if L<=12 else'13–16'if L<=16 else'17–20'if L<=20 else'21–26'
    for r in rows:
        edges=[e for e in r['nonlocal_contact_edges']if e['distance']<=4.5];L=r['cdr3_length'];support={e['other_position']for e in edges};contacted={e['cdr3_index']for e in edges};q={k:r[k]for k in ['instance','citation','cdr3','cdr3_length','species','hallmark']};q['length_bin']=binlabel(L);q['framework_mid_class']=mids.loc[r['instance'],'framework_class'];q.update(supporting_sites=len(support),contacted_cdr3_residues=len(contacted),contact_edges=len(edges),cdr3_contact_fraction=len(contacted)/L)
        for label,regions in [('CDR1',['CDR1']),('CDR2',['CDR2']),('framework',['framework','FR2'])]:q[label+'_sites']=len({e['other_position']for e in edges if e['other_region']in regions})
        q['opposite_charge_edges']=sum(e['chemistry']=='opposite charge'for e in edges);q['ionic_edges']=sum(e['chemistry']=='opposite charge'and e['charged_atom_distance']is not None and e['charged_atom_distance']<=4 for e in edges)
        q['ionic_sites']=len({e['other_position']for e in edges if e['chemistry']=='opposite charge'and e['charged_atom_distance']is not None and e['charged_atom_distance']<=4})
        summary.append(q)
        for e in edges:flat.append(dict(instance=r['instance'],length=L,length_bin=binlabel(L),cdr3_relative=(e['cdr3_index']+.5)/L,**e))
    df=pd.DataFrame(summary);ed=pd.DataFrame(flat);df.to_parquet(OUT/'contact_counts.parquet',index=False);ed.to_parquet(OUT/'nonlocal_contacts.parquet',index=False);df.to_csv(RESULTS/'contact_counts.csv',index=False)
    stats=[]
    for label,gg in [('all',df)]+list(df.groupby('length_bin',sort=False)):
        q={'group':label,'n':len(gg)}
        for col in ['supporting_sites','contacted_cdr3_residues','contact_edges','cdr3_contact_fraction','CDR1_sites','CDR2_sites','framework_sites','opposite_charge_edges','ionic_edges']:
            q[col]={'mean':float(gg[col].mean()),'median':float(gg[col].median()),'p10':float(gg[col].quantile(.1)),'p90':float(gg[col].quantile(.9))}
        q['has_ionic_contact_fraction']=float((gg.ionic_edges>0).mean());ee=ed[ed.instance.isin(gg.instance)];q['chemistry_edge_counts']=ee.chemistry.value_counts().to_dict();q['atom_type_counts']=ee.atom_contact_type.value_counts().to_dict();q['ionic_contact_edge_fraction']=float(gg.ionic_edges.sum()/gg.contact_edges.sum());stats.append(q)
    # Probability of at least one contact per domain in each CDR3 bin × outside position.
    numerator=collections.Counter();denominator=collections.Counter();site_num=collections.Counter();site_den=collections.Counter()
    for r in rows:
        L=r['cdr3_length'];label=binlabel(L);occupied=set(np.minimum(9,((np.arange(L)+.5)*10/L).astype(int)));observed={q['position']for q in r['position_contacts']};edges=[e for e in r['nonlocal_contact_edges']if e['distance']<=4.5]
        for pos in observed:
            site_den[(label,pos)]+=1
            for b in occupied:denominator[(label,b,pos)]+=1
        for pos in {e['other_position']for e in edges}:site_num[(label,pos)]+=1
        for b,pos in {(min(9,int((e['cdr3_index']+.5)*10/L)),e['other_position'])for e in edges}:numerator[(label,b,pos)]+=1
    matrices=[{'length_bin':lab,'cdr3_bin':int(b),'cdr3_relative':(b+.5)/10,'other_position':pos,'contacting_domains':numerator[(lab,b,pos)],'observed_domains':n,'fraction':numerator[(lab,b,pos)]/n}for (lab,b,pos),n in denominator.items()]
    pd.DataFrame(matrices).to_csv(RESULTS/'contact_matrix.csv',index=False)
    sites=[{'length_bin':lab,'position':pos,'contacting_domains':site_num[(lab,pos)],'observed_domains':n,'fraction':site_num[(lab,pos)]/n}for(lab,pos),n in site_den.items()];pd.DataFrame(sites).to_csv(RESULTS/'support_positions.csv',index=False)
    # A length-only empirical distribution; this does not label viability.
    xx=df.cdr3_length.to_numpy().reshape(-1,1);yy=df.supporting_sites.to_numpy().astype(float);gg=grouping(df);pred=np.zeros(len(yy));base=np.zeros(len(yy));folds=np.zeros(len(yy),int);lower=np.zeros(len(yy));upper=np.zeros(len(yy))
    for f,(tr,te)in enumerate(GroupKFold(5,shuffle=True,random_state=20261123).split(xx,yy,gg)):
        model=make_pipeline(SplineTransformer(n_knots=4,degree=2,include_bias=False),QuantileRegressor(quantile=.5,alpha=.005,solver='highs'));w=weights(gg[tr]);model.fit(xx[tr],yy[tr],quantileregressor__sample_weight=w);pred[te]=model.predict(xx[te]);o=np.argsort(yy[tr]);base[te]=yy[tr][o][np.searchsorted(np.cumsum(w[o]),w.sum()/2)];folds[te]=f
        for quant,target in [(.1,lower),(.9,upper)]:
            mm=make_pipeline(SplineTransformer(n_knots=4,degree=2,include_bias=False),QuantileRegressor(quantile=quant,alpha=.005,solver='highs'));mm.fit(xx[tr],yy[tr],quantileregressor__sample_weight=w);target[te]=mm.predict(xx[te])
    curve={'length':list(range(9,27))};ww=weights(gg)
    for quant,key in [(.1,'p10'),(.5,'median'),(.9,'p90')]:
        model=make_pipeline(SplineTransformer(n_knots=4,degree=2,include_bias=False),QuantileRegressor(quantile=quant,alpha=.005,solver='highs'));model.fit(xx,yy,quantileregressor__sample_weight=ww);curve[key]=model.predict(np.arange(9,27).reshape(-1,1)).tolist()
    # Expose quantile crossing rather than silently sorting a fitted estimate.
    crossing=any(a>b or b>c for a,b,c in zip(curve['p10'],curve['median'],curve['p90']))
    validation={'n':len(yy),'publication_cdr3_groups':len(set(gg)),'median_predictor_mae':float(np.average(abs(pred-yy),weights=ww)),'no_length_baseline_mae':float(np.average(abs(base-yy),weights=ww)),'quantile_crossing':crossing,'held_out_interval_coverage':float(np.average((yy>=lower)&(yy<=upper),weights=ww)),'held_out_mean_interval_width':float(np.average(upper-lower,weights=ww))}
    np.savez_compressed(OUT/'contact_count_oof.npz',prediction=pred,baseline=base,y=yy,lower=lower,upper=upper,fold=folds,group=gg,instance=df.instance.to_numpy(dtype=str))
    chem=ed.groupby(['cdr3_aa','other_aa']).agg(edges=('distance','size'),domains=('instance','nunique')).reset_index();chem.to_csv(RESULTS/'contact_amino_acid_pairs.csv',index=False)
    charged=ed[(ed.chemistry=='opposite charge')&ed.charged_atom_distance.notna()&(ed.charged_atom_distance<=4)];iontop=charged.groupby(['other_position','other_aa','cdr3_aa']).agg(domains=('instance','nunique'),edges=('distance','size')).reset_index().sort_values('domains',ascending=False).head(20).to_dict('records')
    cutoffs=[]
    for cutoff in [4.,4.5,5.]:
        vals=[len({e['other_position']for e in r['nonlocal_contact_edges']if e['distance']<=cutoff})for r in rows];cutoffs.append({'cutoff':cutoff,'median_sites':float(np.median(vals)),'mean_sites':float(np.mean(vals))})
    result={'n':len(df),'summary':stats,'conditional_curve':curve,'validation':validation,'top_ionic_pairs':iontop,'cutoff_sensitivity':cutoffs,'qualification':'Observed, nonlocal residue contacts in selected solved structures. Not a required minimum, folding score, energy calculation or bond-strength estimate. Opposite residue charges alone do not establish ionic contact.'}
    (RESULTS/'contact_atlas.json').write_text(json.dumps(result,indent=2));log({'n':len(df),'validation':validation,'ionic_fraction':stats[0]['ionic_contact_edge_fraction'],'has_ionic_contact_fraction':stats[0]['has_ionic_contact_fraction']})

if __name__=='__main__':run()
