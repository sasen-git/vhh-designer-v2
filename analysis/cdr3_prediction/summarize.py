"""Reviewed tables, uncertainty, same-context variability, and small-study challenge."""
import collections,json,hashlib
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import joblib
from threadpoolctl import threadpool_limits
from model import data,features,evaluate,metrics
from prepare import HERE,OUT,AA,HALL,FW,POS,log

LABELS={'median':'No sequence information','tetrad__boost':'Tetrad · 4 positions','vernier__boost':'Vernier · 17 positions','tetrad_vernier__boost':'Tetrad + vernier · 20 positions',
 'framework__boost':'All frameworks · 93 positions','all_residues__boost':'Frameworks + CDR1/2 residues','all_features__boost':'Frameworks + CDR1/2 + loop properties',
 'cdr12__boost':'CDR1/2 only','sparse1__boost':'Selected 1 position','sparse2__boost':'Selected 2 positions','sparse4__boost':'Selected 4 positions','sparse8__boost':'Selected 8 positions',
 'pair__boost':'Selected residue pair','ancestry__boost':'V/J ancestry proxies','ancestry_all__boost':'All predictors + ancestry proxies','framework_no_fr4__boost':'Frameworks without FR4','all_no_fr4__boost':'All sequence predictors without FR4','cdr12_lengths__boost':'CDR1/2 lengths only'}
PG_LABELS={'Wang_Zhang':'Wang / Zhang','Hanke':'Hanke 2020 / 2022','PRJDB11899':'Matsuda · PRJDB11899','PRJDB13473':'Rafique · PRJDB13473','PRJEB25673':'PRJEB25673','PRJEB7678':'McCoy · PRJEB7678','PRJNA1066481':'Ma · PRJNA1066481','PRJNA321369':'Li · PRJNA321369','PRJNA642677':'Tu · PRJNA642677','PRJNA756264':'Chen · PRJNA756264','PRJNA830746':'Khilji · PRJNA830746','PRJNA984324':'Dizicheh · PRJNA984324','https://doi.org/10.5281/zenodo.18679417':'Kropivsek · Zenodo'}

def main():
    results=HERE/'results';d,ix=data();p=np.load(OUT/'oof_predictions.npz');r=json.loads((results/'benchmark.json').read_text());y=d['y'][ix];g=d['programme'][ix]
    rows=[];pgrows=[]
    for key,item in r.items():
        rows.append({'model':key,'label':LABELS.get(key,key),**{k:v for k,v in item['macro'].items() if not isinstance(v,list)},'mae_lower':item['macro']['mae_bootstrap_interval'][0],'mae_upper':item['macro']['mae_bootstrap_interval'][1]})
        for pg,v in item['programmes'].items():pgrows.append({'model':key,'programme':pg,'programme_label':PG_LABELS.get(pg,pg),**v})
    pd.DataFrame(rows).sort_values('mae').to_csv(results/'model_comparison.csv',index=False);pd.DataFrame(pgrows).to_csv(results/'performance_by_programme.csv',index=False)
    # Preserve actual indexed studies as well as conservative merged-programme metrics.
    studyrows=[]
    for study in sorted({s for ss in d['study'][ix] for s in ss.split('|')}):
        mask=np.array([study in ss.split('|') for ss in d['study'][ix]])
        for key in p.files:studyrows.append({'study':study,'model':key,**metrics(y[mask],p[key][mask])})
    pd.DataFrame(studyrows).to_csv(results/'performance_by_study.csv',index=False)
    pairs=[('median','all_features__boost'),('tetrad__boost','tetrad_vernier__boost'),('tetrad_vernier__boost','framework__boost'),('framework__boost','all_features__boost'),('all_residues__boost','all_features__boost'),('all_no_fr4__boost','all_features__boost'),('ancestry__boost','ancestry_all__boost'),('all_features__linear','all_features__boost'),('pair_additive','pair_joint'),('sparse8__boost','all_features__boost')]
    rng=np.random.default_rng(20261123);pgs=sorted(set(g));draw=rng.integers(len(pgs),size=(10000,len(pgs)));comparisons=[]
    for old,new in pairs:
        a=np.array([r[old]['programmes'][s]['mae']-r[new]['programmes'][s]['mae'] for s in pgs]);boot=a[draw].mean(1)
        comparisons.append({'from':old,'to':new,'mae_gain':float(a.mean()),'programme_bootstrap_interval':np.quantile(boot,[.025,.975]).tolist(),'programmes_improved':int((a>0).sum()),'programmes':len(a)})
    (results/'paired_comparisons.json').write_text(json.dumps(comparisons,indent=2))
    prov=pd.read_parquet(OUT/'provenance.parquet');sample=pq.read_table(OUT/'sample.parquet',columns=['framework_aa']).column(0).to_pylist()
    ctx=prov.iloc[ix][['cdr1','cdr2','y']].copy();ctx['framework']=[sample[i] for i in ix]
    ct=ctx.groupby(['framework','cdr1','cdr2']).y.agg(['size','nunique','mean','std','min','max']);big=ct[ct['size']>=10]
    context={'all_exact_context_groups':len(ct),'groups_at_least_10_distinct_cdr3s':len(big),'domains_in_these_groups':int(big['size'].sum()),
             'groups_with_multiple_lengths':int((big['nunique']>1).sum()),'median_within_context_length_sd':float(big['std'].median()),
             'median_observed_length_span':float((big['max']-big['min']).median()),
             'definition':'Identical full framework sequence and full CDR1/CDR2 strings, with distinct CDR3 sequences after primary collapse. Descriptive sample statistic, not an estimated irreducible prediction bound.'}
    (results/'same_context_variability.json').write_text(json.dumps(context,indent=2))
    # A common-residue pair matrix retains sequence counts and programme coverage.
    raw=d['raw_positions'][ix];matrix=[]
    for a in 'FYV':
        for b in 'GFLW':
            mask=(raw[:,41]==AA.index(a)+1)&(raw[:,51]==AA.index(b)+1);means=[];ns=[]
            for pg in pgs:
                z=mask&(g==pg)
                if z.sum()>=100:means.append(float(y[z].mean()));ns.append(int(z.sum()))
            matrix.append({'residue42':a,'residue52':b,'mean_length':float(np.mean(means)) if len(means)>=3 else None,'support_n':sum(ns),'programmes':len(means),'all_sample_n':int(mask.sum())})
    (results/'pair_length_matrix.json').write_text(json.dumps(matrix,indent=2))
    # Average models trained only on the main programmes for untouched small studies.
    small=np.flatnonzero(d['primary'] & ~np.isin(np.arange(len(d['y'])),ix));challenge={}
    sets=features(d['names'].tolist())
    for key in ['tetrad_vernier','all_features']:
        predictions=[]
        for f in range(5):
            m=joblib.load(OUT/'models'/f'fold{f}_{key}__boost.joblib')
            with threadpool_limits(limits=4):predictions.append(m.predict(d['X'][small][:,sets[key]]))
        prediction=np.mean(predictions,axis=0)
        challenge[key]=evaluate(d['y'][small],prediction,d['programme'][small])
    (results/'small_study_challenge.json').write_text(json.dumps(challenge,indent=2))
    # Only three comparisons were required to answer the main user question; retain all others transparently.
    summary={'labels':LABELS,'programme_labels':PG_LABELS,'main_n':len(ix),'main_programmes':len(pgs),'main_studies':len(set(x['study'] for x in studyrows)),
             'observed_tetrads_in_primary_sample':len(np.unique(raw[:,np.array(HALL)-1],axis=0)),
             'paired_comparisons':comparisons,'context':context,'target_quantiles':dict(zip(['min','p01','p05','p50','p95','p99','max'],np.quantile(y,[0,.01,.05,.5,.95,.99,1]).tolist())),
             'extreme_target_count_outside_5_35':int(((y<5)|(y>35)).sum()),'best_sequence_boost':min((k for k in r if k.endswith('__boost') and not k.startswith('ancestry')),key=lambda k:r[k]['macro']['mae'])}
    (results/'summary.json').write_text(json.dumps(summary,indent=2));log(json.dumps(summary))

if __name__=='__main__':main()
