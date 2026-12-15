"""Retrospective chemistry decomposition, preserving E22 noncontacts and controls."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2'); os.environ.setdefault('OMP_NUM_THREADS','2')
import sys,json,hashlib,gzip,tarfile,re,time
from pathlib import Path
import numpy as np,pandas as pd,gemmi
from scipy import stats as st
ROOT=Path(__file__).resolve().parents[2]; H=Path(__file__).resolve().parent; R=H/'results'; R.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT/'analysis/compatibility_followup_20261130'))
from stats import _fit,fit,codes,score_flip,adjust_p
D=ROOT/'data_library/derived/compatibility-followup-20261130'
CHEM=['neither charged','one charged','histidine involved','opposite charge','like charge']
ATOM=['site BB / loop BB','site BB / loop SC','site SC / loop BB','site SC / loop SC']
BB={'N','CA','C','O','OXT'}; ION={'R':{'NE','NH1','NH2'},'K':{'NZ'},'D':{'OD1','OD2'},'E':{'OE1','OE2'}}
SIDE={'A':'CB','R':'CB CG CD NE CZ NH1 NH2','N':'CB CG OD1 ND2','D':'CB CG OD1 OD2','C':'CB SG','Q':'CB CG CD OE1 NE2','E':'CB CG CD OE1 OE2','G':'','H':'CB CG ND1 CD2 CE1 NE2','I':'CB CG1 CG2 CD1','L':'CB CG CD1 CD2','K':'CB CG CD CE NZ','M':'CB CG SD CE','F':'CB CG CD1 CD2 CE1 CE2 CZ','P':'CB CG CD','S':'CB OG','T':'CB OG1 CG2','W':'CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2','Y':'CB CG CD1 CD2 CE1 CE2 CZ OH','V':'CB CG1 CG2'}
AA3=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV')); AA3['MSE']='M'
def chem(a,b):
    qa=1 if a in 'KR' else -1 if a in 'DE' else 0; qb=1 if b in 'KR' else -1 if b in 'DE' else 0
    return 'opposite charge' if qa*qb==-1 else 'like charge' if qa*qb==1 else 'histidine involved' if 'H' in (a,b) else 'one charged' if qa or qb else 'neither charged'
def log(s): print(time.strftime('%H:%M:%S'),s,flush=True)
def enc(v):
    if isinstance(v,np.generic):return v.item()
    if isinstance(v,np.ndarray):return v.tolist()
    raise TypeError(type(v))
def dump(p,x):p.write_text(json.dumps(x,default=enc,indent=2,allow_nan=False)+'\n')

def coordinate_audit(s,raw):
    dest=R/'coordinate_audit.parquet'
    if dest.exists():return pd.read_parquet(dest)
    out=[]; needed={k:list(v.itertuples()) for k,v in s.groupby('pdb')}
    archive=ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_structures.tar'
    with tarfile.open(archive) as tar:
        for m in tar:
            pdb=Path(m.name).name.replace('_sabdab.cif.gz','')
            if pdb not in needed:continue
            block=gemmi.cif.read_string(gzip.decompress(tar.extractfile(m).read())).sole_block()
            tags=['auth_asym_id','label_entity_id','label_seq_id','auth_seq_id','pdbx_PDB_ins_code','label_comp_id','label_atom_id','type_symbol','label_alt_id','occupancy','Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_model_num']
            atoms=[list(r) for r in block.find('_atom_site.',tags)]
            poly={r[0]:re.sub(r'\s+','',gemmi.cif.as_string(r[1])) for r in block.find('_entity_poly.',['entity_id','pdbx_seq_one_letter_code_can'])}
            for row in needed[pdb]:
                labels=list(row.numbered_labels); bynum={p:i for i,p in enumerate(labels)}; coords={}; occ={}
                aa=[r for r in atoms if r[0]==row.chain and r[13]=='1' and r[7] not in ['H','D'] and float(r[9])>0]
                offset=poly.get(aa[0][1],'').find(row.sequence)
                for r in aa:
                    idx=int(r[2])-1-offset if offset>=0 and r[2] not in ['.','?'] else bynum.get(r[3]+('' if r[4] in ['.','?'] else r[4]),-1)
                    if not 0<=idx<len(labels):continue
                    assert AA3.get(r[5],'X')==row.sequence[idx], (row.instance,idx)
                    key=(idx,r[6]); o=float(r[9])
                    if key not in occ or o>occ[key]:coords[key]=np.array(list(map(float,r[10:13])));occ[key]=o
                c3=[i for i,p in enumerate(labels) if 105<=int(re.match(r'\d+',p)[0])<=117]
                assert ''.join(row.sequence[i] for i in c3)==row.cdr3
                observed={i:{a for j,a in coords if j==i} for i in range(len(labels))}
                def complete(i):return row.sequence[i] in SIDE and ({'N','CA','C','O'}|set(SIDE.get(row.sequence[i],'').split()))<=observed[i]
                for site in [57,66]:
                    i=bynum[str(site)]; a=row.sequence[i]; eligible=[j for j in c3 if chem(a,row.sequence[j])=='opposite charge']
                    ionic_observed=(not eligible or ION.get(a,set())<=observed[i]) and all(ION.get(row.sequence[j],set())<=observed[j] for j in eligible)
                    d=dict(instance=row.instance,site=site,site_observed=bool(observed[i]),site_complete=complete(i),loop_complete=all(complete(j) for j in c3),loop_CA_complete=all('CA' in observed[j] for j in c3),missing_loop_residues=sum(not observed[j] for j in c3),missing_loop_heavy_residues=sum(not complete(j) for j in c3),ionic_observed=ionic_observed)
                    for c in CHEM:
                        for zone in ['first3','interior','last3']:
                            inds=[j for k,j in enumerate(c3) if ('first3' if k<3 else 'last3' if k>=len(c3)-3 else 'interior')==zone]
                            d[f'opp:{c}:{zone}']=sum(bool(observed[j]) and chem(a,row.sequence[j])==c for j in inds)
                    out.append(d)
    q=pd.DataFrame(out); assert len(q)==2*len(s)
    q.to_parquet(dest,index=False);q.to_csv(R/'coordinate_audit.csv',index=False);return q

def build():
    s=pd.read_parquet(D/'structures.parquet'); raw={r['instance']:r for r in map(json.loads,open(ROOT/'data_library/derived/cdr3-support-v1/experimental_structures.jsonl'))}
    obs=pd.read_parquet(D/'contact_observations.parquet'); obs=obs[obs.site.isin([57,66])].copy()
    audit=coordinate_audit(s,raw); obs=obs.merge(audit,on=['instance','site'],validate='many_to_one')
    for r in obs.itertuples():
        rr=raw[r.instance]; edges=[e for e in rr['nonlocal_contact_edges'] if e['other_position']==str(r.site) and e['distance']<=r.cutoff]
        assert len(edges)==len({e['cdr3_index'] for e in edges})
        classes={c:[e for e in edges if e['chemistry']==c] for c in CHEM}
        for a in ATOM:classes[a]=[e for e in edges if ('site '+('BB' if e['other_atom'] in BB else 'SC')+' / loop '+('BB' if e['cdr3_atom'] in BB else 'SC'))==a]
        classes['all']=edges
        for threshold in [3.,3.5,4.]:classes[f'ionic {threshold:g}']=[e for e in edges if e['chemistry']=='opposite charge' and e['charged_atom_distance'] is not None and e['charged_atom_distance']<=threshold]
        for zone in ['first3','interior','last3']:classes[zone]=[e for e in edges if ('first3' if e['cdr3_index']<3 else 'last3' if e['cdr3_index']>=r.cdr3_length-3 else 'interior')==zone]
        for c,ee in classes.items():
            n=len(ee)
            for metric,value in [('any',100.*bool(n)),('count',float(n)),('fraction',100*n/r.cdr3_length)]:
                obs.loc[r.Index,f'{c}|{metric}']=value if not c.startswith('ionic') or r.ionic_observed else np.nan
        for metric in ['any','count','fraction']:obs.loc[r.Index,f'neither minus opposite|{metric}']=obs.loc[r.Index,f'neither charged|{metric}']-obs.loc[r.Index,f'opposite charge|{metric}']
    assert np.allclose(obs['all|count'],obs.partner_count)
    assert np.allclose(obs[[f'{c}|count' for c in CHEM]].sum(axis=1),obs.partner_count)
    assert np.allclose(obs[[f'{c}|count' for c in ATOM]].sum(axis=1),obs.partner_count)
    assert not obs.instance.str.lower().str.contains('9g13').any()
    obs.to_parquet(R/'domain_outcomes.parquet',index=False)
    obs[obs.cutoff.eq(4.5)].drop(columns=['numbered_labels']).to_csv(R/'domain_outcomes.csv',index=False)
    return obs,s,raw

def core(x,Y,s,g,z,keep_constant=False):
    """Matrix equivalent of old _fit; reuse nuisance projection over outcomes."""
    good=np.isfinite(x)&np.isfinite(Y).all(axis=1)&np.isfinite(z).all(axis=1)
    idx=np.flatnonzero(good);x,Y,s,g,z=x[good],Y[good],s[good],g[good],z[good]
    if len(x)<4:return None
    _,si=np.unique(s,return_inverse=True);n=np.bincount(si);mu=np.bincount(si,weights=x)/n
    keep=np.ones(len(x),dtype=bool) if keep_constant else np.bincount(si,weights=(x-mu[si])**2)[si]>1e-10
    x,Y,s,g,z,idx=x[keep],Y[keep],s[keep],g[keep],z[keep],idx[keep]
    if len(x)<4:return None
    _,si=np.unique(s,return_inverse=True);n=np.bincount(si);N=len(x);H=len(n)
    def dm(a):
        if a.ndim==1:return a-np.bincount(si,weights=a)[si]/n[si]
        return np.column_stack([dm(a[:,j]) for j in range(a.shape[1])]) if a.shape[1] else a
    xr=dm(x);yr=dm(Y);zd=dm(z);rank=0
    scale=np.linalg.norm(zd,axis=0);zz=zd[:,scale>1e-10]/scale[scale>1e-10]
    if zz.shape[1]:
        u,ss,_=np.linalg.svd(zz,full_matrices=False);rank=int((ss>max(zz.shape)*np.finfo(float).eps*ss[0]).sum());Q=u[:,:rank];xr-=Q@(Q.T@xr);yr-=Q@(Q.T@yr)
    den=xr@xr;df=N-H-rank-1
    if den<1e-8 or df<3:return None
    beta=xr@yr/den; names,gi=np.unique(g,return_inverse=True);weights=np.bincount(gi,weights=xr*xr)/den;active=weights>1e-10;G=sum(active)
    residual=yr-xr[:,None]*beta
    scores=np.vstack([np.bincount(gi,weights=xr*residual[:,j]) for j in range(Y.shape[1])]).T
    null=np.vstack([np.bincount(gi,weights=xr*yr[:,j]) for j in range(Y.shape[1])]).T
    se=np.sqrt((scores*scores).sum(axis=0)*G/max(1,G-1)*(N-1)/df)/den
    return dict(x=x,Y=Y,s=s,g=g,z=z,idx=idx,beta=beta,weights=weights,names=names,active=active,se=se,scores=null,n=N,strata=H,residual_df=df)

ALL=[]; CHECKS=[]
def batch(q,cols,*,site,stage,family,extra=(),strict=False,gate=True,x_override=None,z_extra=None):
    q=q.reset_index(drop=True); cats=['species','V_surface','J_surface','aa'] if not strict else ['aa']
    keys=['citation'] if not strict else ['citation','species','V_surface','J_surface']
    z=np.column_stack([q[['mismatch_surface','J_mismatches',*extra]].to_numpy(float),pd.get_dummies(q[cats].fillna('unknown').astype(str),dtype=float).to_numpy()])
    if z_extra is not None:z=np.column_stack([z,z_extra])
    x=q.length4.to_numpy(float) if x_override is None else x_override
    y=q[cols].to_numpy(float);s=codes(q,keys);g=q.citation.to_numpy();f=core(x,y,s,g,z,keep_constant=x_override is not None)
    if f is None:
        eligible=q[q.groupby(keys).length4.transform('nunique')>1]
        for c in cols:ALL.append(dict(site=site,stage=stage,family=family,outcome=c,estimable=False,inferential=False,p=1.,reason='No adequate residual length variation/degrees of freedom',cohort_n=len(q),n=len(eligible),strata=len(eligible.groupby(keys))))
        return
    # Independent old implementation equality for every batched design.
    if x_override is None:
        old=_fit(x,y[:,0],s,g,z);assert abs(old['beta']-f['beta'][0])<1e-8
        CHECKS.append(dict(site=site,stage=stage,first_outcome=cols[0],old_effect=old['beta'],batch_effect=float(f['beta'][0])))
    # Direct full-dummy least squares, independent of the within-projection implementation.
    design=np.column_stack([f['x'],f['z'],pd.get_dummies(f['s'],dtype=float).to_numpy()])
    direct=np.linalg.lstsq(design,f['Y'],rcond=None)[0][0]
    assert np.allclose(direct,f['beta'],rtol=1e-7,atol=1e-7),(stage,direct,f['beta'])
    names=f['names'][f['active']];G=len(names);loob=[]
    for name in names:
        k=f['g']!=name;ff=core(f['x'][k],f['Y'][k],f['s'][k],f['g'][k],f['z'][k],keep_constant=x_override is not None)
        if ff is not None:loob.append(ff['beta'])
    loo=np.array(loob);sj=np.sqrt((G-1)/G*((loo-loo.mean(axis=0))**2).sum(axis=0)) if len(loo)==G else f['se']
    effective=float(1/sum(f['weights']**2));supported=G>=5 and effective>=4 and f['residual_df']>=8 and len(loo)==G
    for j,c in enumerate(cols):
        b=float(f['beta'][j]);se=float(f['se'][j]);pj=float(2*st.t.sf(abs(b/sj[j]),max(1,G-1))) if sj[j]>1e-12 and len(loo)==G else 1.
        pt=float(2*st.t.sf(abs(b/se),max(1,G-1))) if se>1e-12 else 1.;pf=score_flip(f['scores'][f['active'],j]);p=max(pt,pj,pf)
        tab=pd.DataFrame({'g':f['g'],'s':f['s'],'y':f['Y'][:,j]});tab=tab[tab.g.isin(names)]
        events=tab[abs(tab.y)>1e-12];eventpub=events.g.nunique();vary=tab.groupby('s').y.transform(lambda a: a.max()-a.min())>1e-10;varypub=tab[vary].g.nunique()
        supported_outcome=eventpub>=5 and varypub>=5
        inferential=supported and (supported_outcome or not gate);crit=st.t.ppf(.975,max(1,G-1));cs=max(se,float(sj[j]))
        rec=dict(site=site,stage=stage,family=family,outcome=c,cohort_n=len(q),n=f['n'],strata=f['strata'],clusters=G,residual_df=f['residual_df'],effective_clusters=effective,largest_cluster_weight=float(max(f['weights'])),effect=b,low=float(b-crit*cs),high=float(b+crit*cs),se_cr1=se,se_jackknife=float(sj[j]),p_cr1=pt,p_jackknife=pj,p_score=pf,p_ungated=p,p=p if inferential else 1.,estimable=True,inferential=inferential,exposure_supported=supported,outcome_supported=supported_outcome,event_domains=int((abs(f['Y'][:,j])>1e-12).sum()),event_publications_active=eventpub,varying_outcome_publications_active=varypub,zero_domains=int((abs(f['Y'][:,j])<=1e-12).sum()),loo_min=float(loo[:,j].min()) if len(loo) else None,loo_max=float(loo[:,j].max()) if len(loo) else None,reason='' if inferential else 'Insufficient exposure support' if not supported else 'Fewer than 5 event or outcome-varying active publications')
        ALL.append(rec)
    log(f'{site} {stage}: {len(cols)} outcomes; N={f["n"]}, active publications={G}')

def main():
    obs,s,raw=build();log('Outcomes and coordinate audit complete')
    for site in [57,66]:
        q=obs[obs.site.eq(site)&obs.cutoff.eq(4.5)&obs.known_publication&obs.near_clean].copy()
        cols=[f'{c}|{m}' for c in CHEM+['neither minus opposite'] for m in ['any','count','fraction']]
        batch(q,cols,site=site,stage='primary',family='primary_36')
        batch(q,[f'all|{m}' for m in ['any','count','fraction']],site=site,stage='baseline',family='baseline',gate=False)
        batch(q,[f'{c}|{m}' for c in ATOM for m in ['any','count','fraction']],site=site,stage='atom',family='atom_24')
        for t in [4.,3.,3.5]:batch(q,[f'ionic {t:g}|{m}' for m in ['any','count','fraction']],site=site,stage=f'ionic_{t:g}',family='ionic_6' if t==4 else 'ionic_threshold_sensitivity_12')
        for c in CHEM:batch(q,[f'{c}|count'],site=site,stage='opportunity',family='opportunity_10',extra=[f'opp:{c}:{z}' for z in ['first3','interior','last3']]+['missing_loop_residues'])
        for aa in (['S','R'] if site==57 else ['Y','N']):batch(q[q.aa.eq(aa)],['all|count','neither charged|count'],site=site,stage=f'identity_{aa}',family='identity_12')
        pair=['S','R'] if site==57 else ['Y','N']; qq=q[q.aa.isin(pair)].copy();qq=qq[qq.groupby('citation').cdr3_length.transform('nunique')>1].reset_index(drop=True)
        # Interaction coefficient = length slope in first selected identity minus second.
        xx=qq.length4.to_numpy(float)*qq.aa.eq(pair[0]).to_numpy(float)
        batch(qq,['all|count','neither charged|count'],site=site,stage=f'interaction_{pair[0]}_minus_{pair[1]}',family='identity_12',x_override=xx,z_extra=qq[['length4']].to_numpy(float))
        for stage in ['cutoff4','cutoff5','no_extra','complete_heavy','strict_ancestry']:
            qq=obs[obs.site.eq(site)&obs.cutoff.eq(4. if stage=='cutoff4' else 5. if stage=='cutoff5' else 4.5)&obs.known_publication&obs.near_clean].copy()
            if stage=='no_extra':qq=qq[qq.n_extra_bonds.eq(0)]
            if stage=='complete_heavy':qq=qq[qq.site_complete&qq.loop_complete]
            batch(qq,[f'{c}|count' for c in CHEM],site=site,stage=stage,family='sensitivity_50',strict=stage=='strict_ancestry')
        # Location is descriptive; no additional inferential significance claims.
        informative=q[q.groupby('citation').cdr3_length.transform('nunique')>1]
        informative[['instance','citation','site','aa','cdr3_length','any_contact','partner_count','site_complete','loop_complete','ionic_observed']].to_csv(R/f'cohort_{site}.csv',index=False)
    out=pd.DataFrame(ALL)
    for fam,ii in out.groupby('family').groups.items():
        if fam=='baseline':continue
        out.loc[ii,'q_BH']=adjust_p(out.loc[ii,'p']);out.loc[ii,'q_BY']=adjust_p(out.loc[ii,'p'],by=True)
    out.to_csv(R/'estimates.csv',index=False);dump(R/'estimates.json',json.loads(out.to_json(orient='records')))
    baseline=out[out.stage.eq('baseline')];old=pd.read_csv(ROOT/'analysis/compatibility_followup_20261130/results/primary_results.csv')
    for row in baseline.itertuples():
        name={'any':'any_contact','count':'partner_count','fraction':'partner_fraction'}[row.outcome.split('|')[1]];prev=old[old.label.eq(f'{row.site}:{name}')].iloc[0]
        for a,b in [('effect','effect'),('low','low'),('high','high'),('p_ungated','p_ungated')]:assert abs(getattr(row,a)-prev[b])<1e-7,(row.site,a,getattr(row,a),prev[b])
    for site in [57,66]:
        for metric in ['count','fraction']:
            part=out[out.site.eq(site)&out.stage.eq('primary')&out.outcome.isin([f'{c}|{metric}' for c in CHEM])].effect.sum()
            total=out[out.site.eq(site)&out.stage.eq('baseline')&out.outcome.eq(f'all|{metric}')].effect.iloc[0]
            assert abs(part-total)<1e-9
    inputs=[D/'structures.parquet',D/'contact_observations.parquet',ROOT/'data_library/derived/cdr3-support-v1/experimental_structures.jsonl',H/'PROTOCOL.md']
    dump(R/'verification.json',dict(original_six_E22_fits_reproduced=True,partition_sums_verified=True,no_9G13=True,coordinate_identity_verified=True,batched_vs_original_checks=CHECKS,test_families=out.groupby('family').size().to_dict(),inputs={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}))
    log('Finished: '+str(out.groupby('family').size().to_dict()))
if __name__=='__main__':main()
