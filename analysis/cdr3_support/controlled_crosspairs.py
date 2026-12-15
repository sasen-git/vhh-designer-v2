"""Exploratory sequence-only pairs between each end and every outside position."""
import json
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder,StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score,brier_score_loss
from threadpoolctl import threadpool_limits
from common import POS,weights,log
from controlled_stems import STEMS
from controlled_common import DEST,RES,ancestry,nuisance,fixed_effect,bh
from midpoint_models import grouping

def run():
    d=pd.read_parquet(DEST/'domains.parquet');a=np.load(DEST/'positions.npz');keep=(d.framework_class!='mixed').to_numpy();df=d[keep].reset_index(drop=True);letters=a['letters'][keep];raw=a['raw'][keep];y=(df.framework_class=='contacting').to_numpy(int);g=grouping(df);numeric=['cdr3_length','length_squared','V_mismatches','J_mismatches'];X=df.copy();X['length_squared']=X.cdr3_length**2;outside={f'IMGT{p}':letters[:,p-1]for p in POS};X=pd.concat([X,pd.DataFrame(outside)],axis=1);base=numeric+['species','V_proxy','J_proxy']+STEMS+list(outside);pairs={f'{st}_IMGT{p}':df[st]+'/'+letters[:,p-1]for p in POS for st in STEMS};X=pd.concat([X,pd.DataFrame(pairs)],axis=1);cols=base+list(pairs);pred=np.zeros(len(y))
    for tr,te in GroupKFold(5,shuffle=True,random_state=20261123).split(X,y,g):
        m=make_pipeline(ColumnTransformer([('cat',OneHotEncoder(handle_unknown='ignore'),[c for c in cols if c not in numeric]),('num',StandardScaler(),numeric)],sparse_threshold=1),LogisticRegression(C=.1,max_iter=2500,solver='liblinear',random_state=20261123));m.fit(X.iloc[tr][cols],y[tr],logisticregression__sample_weight=weights(g[tr]));pred[te]=m.predict_proba(X.iloc[te][cols])[:,1]
    baseline=np.load(DEST/'framework_class_oof.npz')['outside_stems'];diff=np.array([np.mean((y[g==v]-baseline[g==v])**2-(y[g==v]-pred[g==v])**2)for v in np.unique(g)]);rng=np.random.default_rng(20261123);boot=diff[rng.integers(len(diff),size=(10000,len(diff)))].mean(1);score={'auc':roc_auc_score(y,pred,sample_weight=weights(g)),'brier':brier_score_loss(y,pred,sample_weight=weights(g)),'brier_gain_over_outside_and_stems':diff.mean(),'gain_low':np.quantile(boot,.025),'gain_high':np.quantile(boot,.975),'interaction_feature_columns':len(pairs)}
    (RES/'crosspair_prediction.json').write_text(json.dumps(score,indent=2));np.savez_compressed(DEST/'crosspair_oof.npz',prediction=pred,groups=g,y=y,instance=df.instance.to_numpy(str));log(score)
    out=[]
    with threadpool_limits(limits=1):
        for p in POS:
            q=df.copy()
            for key,v in ancestry(raw,exclude=[p]).items():q[key]=v
            z=nuisance(q,length=True);candidates={};outside_values=pd.Series(letters[:,p-1]).value_counts();outside_values=outside_values[(outside_values>=20)&(outside_values<=len(q)-20)]
            for aa in outside_values.index:
                if aa not in'ACDEFGHIKLMNPQRSTVWY':continue
                for st in STEMS:
                    for v in df[st].unique():
                        mask=(letters[:,p-1]==aa)&(df[st].to_numpy()==v)
                        if min(mask.sum(),(~mask).sum())<20 or df.loc[mask,'citation'].nunique()<10:continue
                        key=np.packbits(mask).tobytes();c=candidates.setdefault(key,{'mask':mask,'labels':[]});c['labels'].append(f'{aa}{p} & {st}={v}')
            for c in candidates.values():
                mask=c['mask'];out.append({'position':str(p),'pattern':c['labels'][0],'aliases':'; '.join(c['labels'][1:]),'present_n':int(mask.sum()),'publications':df.loc[mask,'citation'].nunique(),'raw_rate_present':y[mask].mean(),'raw_rate_absent':y[~mask].mean(),**fixed_effect(mask,y,z,q.citation.to_numpy())})
    r=pd.DataFrame(out);r['q']=bh(r.p);r['supported']=(r.q<.05)&(r.contributing_publications>=8);r.sort_values('p').to_csv(RES/'outside_end_motifs.csv',index=False);log({'candidate_tests':len(r),'supported':int(r.supported.sum()),'min_q':float(r.q.min())})

if __name__=='__main__':run()
