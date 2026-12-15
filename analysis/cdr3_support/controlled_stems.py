"""Study-held-out prediction and supported motif inference, with ancestry proxies."""
import itertools,json,time
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder,StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score,brier_score_loss,log_loss
from threadpoolctl import threadpool_limits
from common import OUT,POS,AA,weights,log
from controlled_common import DEST,RES,nuisance,fixed_effect,bh,strict_match
from midpoint_models import grouping

STEMS=['N1','N2','N3','C3','C2','C1']

def groups_near(df):
    parent=list(range(len(df)))
    def root(i):
        while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
        return i
    by={}
    for i,(pub,s)in enumerate(zip(df.citation,df.cdr3)):
        keys=['p:'+pub]+[f'{len(s)}:{j}:'+s[:j]+'*'+s[j+1:]for j in range(len(s))]
        for key in keys:
            if key in by:parent[root(i)]=root(by[key])
            else:by[key]=i
    return np.array([root(i)for i in range(len(df))])

def prediction():
    d=pd.read_parquet(DEST/'domains.parquet');letters=np.load(DEST/'positions.npz')['letters'];allresults={}
    for outcome,near in [('framework_class',False),('internal_FR2_class',False),('framework_class',True)]:
        keep=d[outcome]!='mixed';df=d[keep].reset_index(drop=True);rr=letters[keep];y=(df[outcome]=='contacting').to_numpy().astype(int);g=groups_near(df)if near else grouping(df);label=outcome+('_near'if near else'');X=df.copy()
        for p in POS:X[f'IMGT{p}']=rr[:,p-1]
        X['length_squared']=X.cdr3_length**2
        pairs=[]
        for a,b in itertools.combinations(STEMS,2):name=a+'_'+b;X[name]=X[a]+'/'+X[b];pairs.append(name)
        numeric=['cdr3_length','length_squared','V_mismatches','J_mismatches'];ancestry=['species','V_proxy','J_proxy']
        base=numeric+ancestry;outside=[f'IMGT{p}'for p in POS]+['cdr1','cdr2'];outside=outside[:-2]
        sets={'length_species':['cdr3_length','length_squared','species'],'ancestry':base,'ancestry_N':base+STEMS[:3],'ancestry_C':base+STEMS[3:],'ancestry_both':base+STEMS,'ancestry_pairs':base+STEMS+pairs,'ancestry_triplets':base+['N_triplet','C_triplet','ends_joint'],'outside':base+outside,'outside_stems':base+outside+STEMS}
        if near:sets={k:sets[k]for k in ['ancestry','ancestry_both','ancestry_pairs','outside','outside_stems']}
        folds=list(GroupKFold(5,shuffle=True,random_state=20261123).split(X,y,g));preds={};scores={};ff=np.zeros(len(y),int)
        for name,cols in sets.items():
            pred=np.zeros(len(y));t=time.time()
            for f,(tr,te)in enumerate(folds):
                ff[te]=f;cat=[c for c in cols if c not in numeric];num=[c for c in cols if c in numeric];model=make_pipeline(ColumnTransformer([('cat',OneHotEncoder(handle_unknown='ignore'),cat),('num',StandardScaler(),num)],sparse_threshold=1),LogisticRegression(C=.1,max_iter=2500,solver='liblinear',random_state=20261123));model.fit(X.iloc[tr][cols],y[tr],logisticregression__sample_weight=weights(g[tr]));pred[te]=model.predict_proba(X.iloc[te][cols])[:,1]
            preds[name]=pred;w=weights(g);scores[name]={'auc':float(roc_auc_score(y,pred,sample_weight=w)),'brier':float(brier_score_loss(y,pred,sample_weight=w)),'log_loss':float(log_loss(y,pred,sample_weight=w))};log(f'{label} {name}: {scores[name]} {time.time()-t:.1f}s')
        comparisons=[];rng=np.random.default_rng(20261124)
        for first,last in [('ancestry','ancestry_both'),('ancestry_both','ancestry_pairs'),('outside','outside_stems')]:
            diff=np.array([np.mean((y[g==q]-preds[first][g==q])**2-(y[g==q]-preds[last][g==q])**2)for q in np.unique(g)]);boot=diff[rng.integers(len(diff),size=(10000,len(diff)))].mean(1);comparisons.append({'from':first,'to':last,'brier_gain':float(diff.mean()),'low':float(np.quantile(boot,.025)),'high':float(np.quantile(boot,.975))})
        allresults[label]={'n':len(y),'groups':len(set(g)),'scores':scores,'comparisons':comparisons};np.savez_compressed(DEST/(label+'_oof.npz'),y=y,groups=g,fold=ff,instance=df.instance.to_numpy(dtype=str),**preds)
    (RES/'stem_prediction.json').write_text(json.dumps(allresults,indent=2))

def motifs():
    d=pd.read_parquet(DEST/'domains.parquet');df=d[d.framework_class!='mixed'].reset_index(drop=True);y=(df.framework_class=='contacting').to_numpy().astype(float);z=nuisance(df,length=True);candidates={}
    def add(mask,label,kind):
        mask=np.asarray(mask,bool);n=int(mask.sum())
        if min(n,len(mask)-n)<20 or df.loc[mask,'citation'].nunique()<10:return
        key=np.packbits(mask).tobytes();rec=candidates.setdefault(key,{'mask':mask,'labels':[],'kind':kind});rec['labels'].append(label)
    for suffix in ['', '_bio']:
        for a in STEMS:
            for value in sorted(set(df[a+suffix])):add(df[a+suffix]==value,a+'='+value,'single'+suffix)
        for a,b in itertools.combinations(STEMS,2):
            for v,w in df[[a+suffix,b+suffix]].drop_duplicates().itertuples(index=False,name=None):add((df[a+suffix]==v)&(df[b+suffix]==w),a+'='+v+' & '+b+'='+w,'pair'+suffix)
    for key in ['N_triplet','C_triplet','ends_joint']:
        for value in sorted(set(df[key])):add(df[key]==value,key+'='+value,key)
    out=[]
    # Restrict BLAS thread use; repeated tiny fixed-effect problems parallelize poorly.
    with threadpool_limits(limits=1):
        for i,rec in enumerate(candidates.values()):
            a=rec['mask'];fit=fixed_effect(a,y,z,df.citation.to_numpy());match=strict_match(a,y,df);rate1=float(y[a].mean());rate0=float(y[~a].mean());out.append({'pattern':rec['labels'][0],'aliases':'; '.join(rec['labels'][1:]),'kind':rec['kind'],'present_n':int(a.sum()),'present_publications':int(df.loc[a,'citation'].nunique()),'contacting_rate_present':rate1,'contacting_rate_absent':rate0,'raw_risk_difference':rate1-rate0,**{'adjusted_'+k:v for k,v in fit.items()},**{'strict_'+k:v for k,v in match.items()}})
            if i%50==0:log(f'Controlled motifs {i}/{len(candidates)}')
    result=pd.DataFrame(out);result['adjusted_q']=bh(result.get('adjusted_p',pd.Series(np.nan,index=result.index)));result['strict_q']=bh(result.strict_exact_p.fillna(1));result['fixed_effect_supported']=(result.adjusted_q<.05)&(result.adjusted_contributing_publications>=8);result['strict_supported']=(result.strict_q<.05)&(result.strict_informative_publications>=8)
    result.sort_values('adjusted_q',na_position='last').to_csv(RES/'stem_motifs.csv',index=False)
    # Unfiltered descriptive end-triplet combinations retain sparse patterns explicitly.
    desc=[]
    for n,g in df.groupby(['N_triplet','C_triplet']):desc.append({'N_triplet':n[0],'C_triplet':n[1],'n':len(g),'publications':g.citation.nunique(),'contacting_n':int((g.framework_class=='contacting').sum()),'detached_n':int((g.framework_class=='detached').sum()),'mean_length':float(g.cdr3_length.mean())})
    pd.DataFrame(desc).sort_values('n',ascending=False).to_csv(RES/'end_triplet_combinations.csv',index=False)
    summary={'tested_unique_masks':len(result),'fixed_effect_supported':int(result.fixed_effect_supported.sum()),'strict_supported':int(result.strict_supported.sum()),'max_strict_informative_publications':int(result.strict_informative_publications.max()),'primary_n':len(df),'publication_groups':df.citation.nunique(),'note':'Midpoint contact/detached outcome. Fixed study effects, length spline, species and V/J amino-acid reference proxies. No validated germline calls. Sparse exact matched comparisons explicitly reported.'};(RES/'motif_summary.json').write_text(json.dumps(summary,indent=2));log(summary)

if __name__=='__main__':
    import sys
    {'prediction':prediction,'motifs':motifs}[sys.argv[1]]()
