"""Held-out-programme prediction with shared near-CDR3 components purged."""
from common import *
from sklearn.preprocessing import OneHotEncoder,StandardScaler
from sklearn.linear_model import Ridge
from sklearn.ensemble import HistGradientBoostingRegressor
from scipy import sparse
from sklearn.metrics import mean_absolute_error,mean_squared_error,r2_score
q=pd.read_parquet(D/'substitutions.parquet');support=q.groupby('programme').agg(n=('a','size'),components=('component','nunique'));names=support.query('n>=150 and components>=40').index
catbase=['species','V','J'];base=['length','V_mismatch_mean','V_mismatch_difference'];fw=['framework_difference','framework_gaps'];chem=['severity','abs_charge','abs_cysteine','abs_proline','abs_glycine','abs_aromatic','abs_hydrophobic','cdr3_charge_mean','cdr3_cys_mean'];position=['relative_position','N_offset','C_offset'];target='loop_mean_difference';records=[];predictions=[]
models=[('ancestry_length',catbase,base),('plus_framework',catbase,base+fw),('plus_position_chemistry',catbase+['zone'],base+fw+position+chem),('plus_exact_exchange',catbase+['zone','exchange_id'],base+fw+position+chem)]
for pg in names:
    test=q[q.programme==pg];train=q[(q.programme!=pg)&(~q.component.isin(test.component))];w=1/train.groupby(['programme','component']).component.transform('size');w=w/train.programme.map(w.groupby(train.programme).sum());w=w/w.mean();vt=1/test.groupby('component').component.transform('size').to_numpy();yt=test[target].to_numpy();y=train[target].to_numpy()
    for name,cats,nums in models:
        enc=OneHotEncoder(handle_unknown='infrequent_if_exist',min_frequency=80,sparse_output=True);A=enc.fit_transform(train[cats]);B=enc.transform(test[cats]);sc=StandardScaler();an=sc.fit_transform(train[nums]);bn=sc.transform(test[nums]);X=sparse.hstack([A,an],format='csr');T=sparse.hstack([B,bn],format='csr')
        fit=Ridge(alpha=100,solver='lsqr').fit(X,y,sample_weight=w);pred=fit.predict(T)
        variants=[(name,pred)]
        if name in ['plus_framework','plus_exact_exchange']:
            h=HistGradientBoostingRegressor(max_iter=100,max_leaf_nodes=15,max_depth=4,min_samples_leaf=80,l2_regularization=10,learning_rate=.07,early_stopping=False,random_state=2811).fit(X.toarray(),y,sample_weight=w)
            variants.append(('nonlinear_'+name,h.predict(T.toarray())))
        for model,pr in variants:
            r={'programme':pg,'model':model,'train_pairs':len(train),'test_pairs':len(test),'test_components':test.component.nunique(),'purged_training_pairs':int(((q.programme!=pg)&q.component.isin(test.component)).sum()),'mae':mean_absolute_error(yt,pr,sample_weight=vt),'rmse':np.sqrt(mean_squared_error(yt,pr,sample_weight=vt)),'r2':r2_score(yt,pr,sample_weight=vt)};records.append(r)
            predictions.append(pd.DataFrame({'pair_row':test.index,'component':test.component.to_numpy(),'programme':pg,'model':model,'actual':yt,'prediction':pr,'weight':vt}))
    log('Held-out '+str(pg))
    pd.DataFrame(records).to_csv(R/'prediction_by_programme.csv',index=False)
g=pd.DataFrame(records);g.groupby('model').agg(mae=('mae','mean'),rmse=('rmse','mean'),r2=('r2','mean'),programmes=('programme','size')).to_csv(R/'prediction_summary.csv')
pd.concat(predictions,ignore_index=True).to_parquet(D/'held_out_predictions.parquet',index=False,compression='zstd')
comparisons=[('plus_framework','ancestry_length'),('plus_position_chemistry','plus_framework'),('plus_exact_exchange','plus_position_chemistry'),('nonlinear_plus_exact_exchange','nonlinear_plus_framework')];rows=[]
for new,old in comparisons:
    m=g.pivot(index='programme',columns='model',values='mae');delta=m[old]-m[new];rows.append({'new_model':new,'baseline_model':old,'interpretation':'positive = reduction in held-out MAE (percentage points)',**programme_test(delta)})
for r,v in zip(rows,bh([x['p']for x in rows])):r['q_prediction_4']=float(v)
pd.DataFrame(rows).to_csv(R/'prediction_improvements.csv',index=False);log(pd.DataFrame(rows).to_string(index=False))
