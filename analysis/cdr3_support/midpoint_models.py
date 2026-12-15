"""Publication/identical-CDR3 grouped exploration of midpoint contact classes."""
import collections,json
import antpack
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder,StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score,average_precision_score,log_loss,balanced_accuracy_score,brier_score_loss
from common import OUT,RESULTS,AA,POS,FW,HALL,weights,log
from midpoint import getrows,window,fraction

def grouping(df):
    parent=list(range(len(df)))
    def root(i):
        while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
        return i
    for field in ['citation','cdr3']:
        first={}
        for i,v in enumerate(df[field]):
            if v in first:parent[root(i)]=root(first[v])
            else:first[v]=i
    return np.array([root(i)for i in range(len(df))])

def run():
    df=pd.read_parquet(OUT/'midpoint_domains.parquet');df=df[df.cdr3_length>=9].reset_index(drop=True);groups=grouping(df);df['group']=groups
    # Cluster bootstrap for the length-pattern contrast, preserving publication/CDR3 dependence.
    rng=np.random.default_rng(20261123);unique=np.unique(groups);draw=rng.integers(len(unique),size=(10000,len(unique)));effects={}
    for feature in ['framework_mid_fraction','nonCDR3_mid_fraction','self_nonlocal_mid_fraction']:
        for binary in [False,True]if feature!='self_nonlocal_mid_fraction'else[False]:
            yy=(df[feature]>=.5).to_numpy().astype(float)if binary else df[feature].to_numpy();arm=(df.cdr3_length>=21).to_numpy();keep=(df.cdr3_length>=17).to_numpy();stats=[]
            for u in unique:
                a=(groups==u)&keep&~arm;b=(groups==u)&keep&arm;stats.append([yy[a].sum(),a.sum(),yy[b].sum(),b.sum()])
            arr=np.array(stats);boot=arr[draw].sum(1);ok=(boot[:,1]>0)&(boot[:,3]>0);delta=boot[ok,2]/boot[ok,3]-boot[ok,0]/boot[ok,1];s=arr.sum(0);effects[feature+('_majority'if binary else'_mean')]={'difference_longest_minus_17to20':float(s[2]/s[3]-s[0]/s[1]),'cluster_interval':np.quantile(delta,[.025,.975]).tolist()}
    # Species + tetrad adjustment for the same contrast; descriptive, limited common support.
    matched=[]
    for feature in ['framework_mid_fraction','self_nonlocal_mid_fraction']:
        rr=[]
        for key,g in df[df.cdr3_length>=17].groupby(['species','hallmark']):
            a=g[g.cdr3_length<21][feature];b=g[g.cdr3_length>=21][feature]
            if min(len(a),len(b))>=3:rr.append({'stratum':' / '.join(key),'short_n':len(a),'long_n':len(b),'delta':float(b.mean()-a.mean())})
        matched.append({'feature':feature,'strata':rr,'weighted_difference':float(np.average([r['delta']for r in rr],weights=[r['short_n']*r['long_n']/(r['short_n']+r['long_n'])for r in rr]))if rr else None})
    raw=getrows();rawbyid={r['instance']:r for r in raw};sens=[]
    for wid in [1,2,3,'third']:
        for cutoff in [4.,4.5,5.]:
            v=np.array([fraction(rawbyid[i]['cdr3_residue_support'],'framework',window(L,wid),cutoff)for i,L in zip(df.instance,df.cdr3_length)]);a=df.cdr3_length.between(17,20).to_numpy();b=(df.cdr3_length>=21).to_numpy();sens.append({'window':wid,'cutoff':cutoff,'contacting_17to20':float(np.mean(v[a]>=.5)),'contacting_21plus':float(np.mean(v[b]>=.5))})
    # Shape classifier: no study/antigen/citation identifiers as features.
    take=df.framework_class!='mixed';dd=df[take].reset_index(drop=True);gg=groups[take];y=(dd.framework_class=='contacting').to_numpy().astype(int);ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
    encoded=[]
    for s in dd.sequence:
        domain,nums,_,_=ann.trim_alignment(s,ann.analyze_seq(s));lookup=dict(zip(nums,domain));encoded.append([lookup.get(str(p),'-')for p in POS])
    xx=pd.DataFrame(encoded,columns=[f'IMGT{p}'for p in POS]);xx['length']=dd.cdr3_length.to_numpy();xx['length_squared']=xx.length**2
    for prefix,ss in [('cdr1',dd.cdr1),('cdr2',dd.cdr2),('mid',dd.mid_sequence)]:
        xx[prefix+'_length']=ss.str.len().to_numpy()
        for a in AA:xx[prefix+'_'+a]=ss.map(lambda s:s.count(a)/len(s)).to_numpy()
    cats=[f'IMGT{p}'for p in POS];outside=[c for c in xx if c.startswith(('IMGT','cdr1_','cdr2_'))];mid=[c for c in xx if c.startswith('mid_')];length=['length','length_squared']
    midpos=[];stems=[]
    for side in ['left','right']:
        for offset in range(3):
            col=f'midpos_{side}_{offset}';xx[col]=[s[(len(s)-1)//2-offset]if side=='left'else s[len(s)//2+offset]for s in dd.cdr3];midpos.append(col)
            col=f'stem_{side}_{offset}';xx[col]=[s[offset]if side=='left'else s[-1-offset]for s in dd.cdr3];stems.append(col)
    cats+=midpos+stems
    sets={'length':length,'length_outside':length+outside,'length_midpoint':length+mid,'length_outside_midpoint':length+outside+mid,
          'length_midpoint_positions':length+mid+midpos,'length_stems':length+stems,'length_outside_midpoint_positions':length+outside+mid+midpos,
          'length_outside_stems_midpoint':length+outside+stems+mid+midpos}
    splits=list(GroupKFold(n_splits=5,shuffle=True,random_state=20261123).split(xx,y,gg));preds={};folds=np.zeros(len(y),int);scores={}
    ww=weights(gg)
    for name,cols in sets.items():
        p=np.zeros(len(y))
        for f,(tr,te)in enumerate(splits):
            folds[te]=f;cat=[c for c in cols if c in cats];num=[c for c in cols if c not in cats];transform=ColumnTransformer([('categorical',OneHotEncoder(handle_unknown='ignore'),cat),('numeric',StandardScaler(),num)],sparse_threshold=1)
            model=make_pipeline(transform,LogisticRegression(C=.1,max_iter=2000,solver='liblinear',random_state=20261123));model.fit(xx.iloc[tr][cols],y[tr],logisticregression__sample_weight=weights(gg[tr]));p[te]=model.predict_proba(xx.iloc[te][cols])[:,1]
        preds[name]=p;scores[name]={'auc':float(roc_auc_score(y,p,sample_weight=ww)),'average_precision':float(average_precision_score(y,p,sample_weight=ww)),'balanced_accuracy':float(balanced_accuracy_score(y,p>=.5,sample_weight=ww)),'brier':float(brier_score_loss(y,p,sample_weight=ww)),'log_loss':float(log_loss(y,p,sample_weight=ww))}
    comparisons=[]
    for a,b in [('length','length_outside'),('length','length_midpoint'),('length_outside','length_outside_midpoint'),('length','length_midpoint_positions'),('length','length_stems'),('length_outside','length_stems'),('length_midpoint_positions','length_stems'),('length_outside','length_outside_midpoint_positions'),('length_outside_midpoint_positions','length_outside_stems_midpoint')]:
        diffs=np.array([np.mean((y[gg==u]-preds[a][gg==u])**2-(y[gg==u]-preds[b][gg==u])**2)for u in np.unique(gg)]);boot=diffs[rng.integers(len(diffs),size=(10000,len(diffs)))].mean(1);comparisons.append({'from':a,'to':b,'brier_improvement':float(diffs.mean()),'interval':np.quantile(boot,[.025,.975]).tolist()})
    np.savez_compressed(OUT/'midpoint_oof.npz',y=y,group=gg,fold=folds,instance=dd.instance.to_numpy(dtype=str),**preds)
    out={'n':len(dd),'contacting_n':int(y.sum()),'groups':len(set(gg)),'original_publications':int(dd.citation.nunique()),'group_weighted_positive_prevalence':float(np.average(y,weights=ww)),'scores':scores,'comparisons':comparisons,'long_loop_effects':effects,'species_tetrad_long_loop_contrasts':matched,'window_sensitivity':sens,'qualification':'Exploratory midpoint contact classifier; CDR3 composition permitted because target is geometry, not length. Groups join publication or identical CDR3. No true germline adjustment; exclusions and antibody relatives limit generalization. Accuracy is not folding probability.'}
    (RESULTS/'midpoint_models.json').write_text(json.dumps(out,indent=2));log({'n':len(dd),'scores':scores,'long_loop_effects':effects})

if __name__=='__main__':run()
