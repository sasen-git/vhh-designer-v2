"""Predictive stability, end-position ablation, geometry and chemical neighbourhoods."""
import json
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder,StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression,Ridge
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score,brier_score_loss,mean_absolute_error,r2_score
from common import weights,log
from controlled_common import DEST,RES
from controlled_stems import STEMS
from midpoint_models import grouping

def run():
    all_d=pd.read_parquet(DEST/'domains.parquet');d=all_d[all_d.framework_class!='mixed'].reset_index(drop=True);X=d.copy();X['length_squared']=X.cdr3_length**2;numeric=['cdr3_length','length_squared','V_mismatches','J_mismatches'];base=numeric+['species','V_proxy','J_proxy'];y=(X.framework_class=='contacting').to_numpy(int);g=grouping(X);w=weights(g);repeat=[]
    def model(cols,regression=False):
        return make_pipeline(ColumnTransformer([('cat',OneHotEncoder(handle_unknown='ignore'),[c for c in cols if c not in numeric]),('num',StandardScaler(),[c for c in cols if c in numeric])],sparse_threshold=1),Ridge(alpha=10,solver='lsqr')if regression else LogisticRegression(C=.1,max_iter=2500,solver='liblinear',random_state=20261123))
    for seed in range(20261123,20261133):
        preds={}
        for label,cols in [('ancestry',base),('all_ends',base+STEMS)]:
            pred=np.zeros(len(y))
            for tr,te in GroupKFold(5,shuffle=True,random_state=seed).split(X,y,g):
                m=model(cols);m.fit(X.iloc[tr][cols],y[tr],logisticregression__sample_weight=weights(g[tr]));pred[te]=m.predict_proba(X.iloc[te][cols])[:,1]
            preds[label]=pred;repeat.append({'seed':seed,'features':label,'auc':roc_auc_score(y,pred,sample_weight=w),'brier':brier_score_loss(y,pred,sample_weight=w)})
    pd.DataFrame(repeat).to_csv(RES/'repeated_stem_prediction.csv',index=False)
    full=np.load(DEST/'framework_class_oof.npz');ablation=[]
    for omit in STEMS:
        cols=base+[v for v in STEMS if v!=omit];pred=np.zeros(len(y))
        for tr,te in GroupKFold(5,shuffle=True,random_state=20261123).split(X,y,g):
            m=model(cols);m.fit(X.iloc[tr][cols],y[tr],logisticregression__sample_weight=weights(g[tr]));pred[te]=m.predict_proba(X.iloc[te][cols])[:,1]
        ablation.append({'omitted_end_position':omit,'brier':brier_score_loss(y,pred,sample_weight=w),'brier_increase_when_removed':brier_score_loss(y,pred,sample_weight=w)-brier_score_loss(y,full['ancestry_both'],sample_weight=w),'auc':roc_auc_score(y,pred,sample_weight=w)})
    pd.DataFrame(ablation).to_csv(RES/'end_position_ablation.csv',index=False)
    # Exclude PDB-only provenance to test bona fide publication holdouts.
    X=df_known=d[d.citation.str.startswith(('pmid:','doi:'))].copy().reset_index(drop=True);X['length_squared']=X.cdr3_length**2;y=(X.framework_class=='contacting').to_numpy(int);g=grouping(X);w=weights(g);known=[]
    for label,cols in [('ancestry',base),('all_ends',base+STEMS)]:
        pred=np.zeros(len(y))
        for tr,te in GroupKFold(5,shuffle=True,random_state=20261123).split(X,y,g):
            m=model(cols);m.fit(X.iloc[tr][cols],y[tr],logisticregression__sample_weight=weights(g[tr]));pred[te]=m.predict_proba(X.iloc[te][cols])[:,1]
        known.append({'features':label,'n':len(y),'groups':len(set(g)),'auc':roc_auc_score(y,pred,sample_weight=w),'brier':brier_score_loss(y,pred,sample_weight=w)})
    pd.DataFrame(known).to_csv(RES/'known_publication_prediction.csv',index=False)
    # Geometric extent is a sensitivity outcome, not a contact-derived shape label.
    geometry=[]
    for outcome in ['compactness','reach']:
        X=all_d[all_d[outcome].notna()].copy().reset_index(drop=True);X['length_squared']=X.cdr3_length**2;y=X[outcome].to_numpy();g=grouping(X);w=weights(g)
        for label,cols in [('ancestry',base),('all_ends',base+STEMS)]:
            pred=np.zeros(len(y))
            for tr,te in GroupKFold(5,shuffle=True,random_state=20261123).split(X,y,g):
                m=model(cols,True);m.fit(X.iloc[tr][cols],y[tr],ridge__sample_weight=weights(g[tr]));pred[te]=m.predict(X.iloc[te][cols])
            geometry.append({'outcome':outcome,'features':label,'n':len(y),'mae':mean_absolute_error(y,pred,sample_weight=w),'r2':r2_score(y,pred,sample_weight=w)})
    pd.DataFrame(geometry).to_csv(RES/'geometric_extent_prediction.csv',index=False)
    e=pd.read_parquet(DEST/'partner_edges.parquet');bond=e[(e.other_position=='55')&(e.other_aa=='C')&(e.cdr3_aa=='C')];bb=set(zip(bond.instance,bond.cdr3_index));bondonly=bond[bond.disulfide];bd=set(zip(bondonly.instance,bondonly.cdr3_index));neighbourhood=[]
    for pos,a,b in [('57','S','C'),('66','Y','C'),('52','G','L'),('55','C','C'),('66','D','R')]:
        sub=e[(e.other_position==pos)&(e.other_aa==a)&(e.cdr3_aa==b)];pp=set(zip(sub.instance,sub.cdr3_index));neighbourhood.append({'position':pos,'outside_aa':a,'cdr3_aa':b,'domains':sub.instance.nunique(),'residue_pairs':len(sub),'publications':sub.citation.nunique(),'same_partner_contacts_C55':len(pp&bb),'same_partner_disulfide_C55':len(pp&bd),'atom_types':sub.atom_contact_type.value_counts().to_dict(),'putative_ionic_domains':sub[(sub.chemistry=='opposite charge')&(sub.charged_atom_distance<=4)].instance.nunique()})
    (RES/'partner_neighbourhoods.json').write_text(json.dumps(neighbourhood,indent=2));log({'ablation':ablation,'geometry':geometry,'neighbourhoods':neighbourhood})

if __name__=='__main__':run()
