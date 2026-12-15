"""Run the frozen eight substitutions × three endpoint association batch."""
import time
from common import *

def log(s):print(time.strftime('%H:%M:%S'),s,flush=True)
ALL=[];STUDY=[];LOO=[]

def test(df,outcome,p,a,b,stage,architecture=False,details=False):
    d=df[df[f'aa{p}'].isin([a,b])].copy()
    d['study_block']=d['study'] if 'study' in d else d['citation']
    label=f'{a}{p} − {b}{p}'
    x=d[f'aa{p}'].eq(a).to_numpy(float)
    y=d[outcome].to_numpy(float)*(100 if outcome=='framework_mid_fraction' else 1)
    if stage=='marginal':
        st=np.zeros(len(d),int);z=None
    elif stage=='study_only':
        st=codes(d,['study_block']);z=None
    else:
        provider_stages={'provider','provider_donor','provider_agreement','provider_common_overlap'}
        vc,jc=('V_call','J_call') if stage in provider_stages else ('V','J')
        if stage=='unmasked_proxy':vc,jc='unmasked_V','unmasked_J'
        cols=['study_block',vc,jc,'species']
        if stage=='provider_donor':cols.append('subjects')
        st=codes(d,cols);z=numeric(d,architecture) if len(d) else np.zeros((0,2))
        if stage=='joint_sites' and len(d):
            extra=pd.get_dummies(d[[f'aa{k}' for k in SITES if k!=p]],dtype=float).to_numpy()
            z=np.column_stack([z,extra])
    clusters=d.cluster.to_numpy()
    r=fit(x,y,st,clusters,z)
    base={'outcome':outcome,'site':p,'alt':a,'ref':b,'contrast':label,'stage':stage,'cohort_n':len(d),'cohort_alt':int(x.sum()),'cohort_ref':int(len(x)-x.sum())}
    r={**base,**r}
    r['overlap_fraction']=r.get('n',0)/len(d) if len(d) else 0
    ALL.append(r)
    if details:
        for group in sorted(set(clusters)):
            k=clusters==group
            rr=fit(x[k],y[k],st[k],clusters[k],None if z is None else z[k],inference=False)
            STUDY.append({**base,'programme':group,**rr})
            kr=~k
            rr=fit(x[kr],y[kr],st[kr],clusters[kr],None if z is None else z[kr],inference=False)
            LOO.append({**base,'excluded':group,**rr})
        local=[q for q in STUDY if q['contrast']==label and q['outcome']==outcome and q['stage']==stage and q.get('estimable')]
        if r.get('estimable'):
            r['same_direction_studies']=sum(q['effect']*r['effect']>0 for q in local);r['individually_estimable_studies']=len(local)
        loo=[q['effect'] for q in LOO if q['contrast']==label and q['outcome']==outcome and q['stage']==stage and q.get('estimable')]
        if loo:r['loo_min']=min(loo);r['loo_max']=max(loo);r['loo_sign_stable']=min(loo)*max(loo)>0
    return r

if __name__=='__main__':
    seq=pd.read_parquet(D/'sequences.parquet');struct=pd.read_parquet(D/'structures.parquet')
    counts=[]
    for cohort,frame in [('sequence',seq),('structure',struct)]:
        for p in SITES:
            for aa,d in frame[frame.near_keep].groupby(f'aa{p}'):
                counts.append({'cohort':cohort,'position':p,'amino_acid':aa,'n':len(d),'studies':d.cluster.nunique(),'length_mean':float(d.cdr3_length.mean())})
    pd.DataFrame(counts).to_csv(R/'site_state_counts.csv',index=False)
    for endpoint,frame in [('cdr3_length',seq),('framework_mid_fraction',struct),('reach',struct)]:
        architecture=endpoint!='cdr3_length';near=frame[frame.near_keep].copy()
        for p,a,b in CONTRASTS:
            log(f'{endpoint}: {a}{p} vs {b}{p}')
            for stage in ['marginal','study_only','primary']:
                test(near,endpoint,p,a,b,stage,architecture,details=stage=='primary')
            test(frame,endpoint,p,a,b,'all_exact',architecture)
            test(near,endpoint,p,a,b,'unmasked_proxy',architecture)
            test(near,endpoint,p,a,b,'joint_sites',architecture)
            if not architecture:
                test(near[near.programme!='PRJNA756264'],endpoint,p,a,b,'without_cevica')
                strict=near[near.strict_provider.fillna(False)]
                test(strict,endpoint,p,a,b,'provider')
                test(strict[strict.donor_available.fillna(False)],endpoint,p,a,b,'provider_donor')
                test(near[near.species=='alpaca'],endpoint,p,a,b,'alpaca')
                test(near[(near.V_ties==1)&(near.V_coverage==1)],endpoint,p,a,b,'unique_masked_V')
            else:
                test(near[near.known_publication],endpoint,p,a,b,'known_publication',True)
                test(near[near.species.isin(['vicugna pacos','vicugna pacos huacaya'])],endpoint,p,a,b,'alpaca',True)
                test(near[near.n_extra_bonds.eq(0)],endpoint,p,a,b,'no_extra_bond_observed',True)
    primary=[r for r in ALL if r['stage']=='primary'];assert len(primary)==24
    for r,q in zip(primary,bh24([r.get('p',1.) for r in primary])):
        r['q_primary_24']=float(q)
        r['q_BY_24']=float(min(1,q*np.sum(1/np.arange(1,25))))
    for rows,path in [(ALL,'associations'),(STUDY,'per_study'),(LOO,'leave_one_study_out')]:
        dump(R/(path+'.json'),rows)
        pd.DataFrame([{k:v for k,v in x.items() if not isinstance(v,dict)} for x in rows]).to_csv(R/(path+'.csv'),index=False)
    pd.DataFrame(primary).drop(columns=['study_weights'],errors='ignore').to_csv(R/'primary_results.csv',index=False)
    log(pd.DataFrame(primary)[['outcome','contrast','estimable','effect','n','studies','q_primary_24']].to_string(index=False))
