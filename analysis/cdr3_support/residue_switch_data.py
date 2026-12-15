"""Data and target-free features for the residue-switch benchmark."""
import argparse,json
import numpy as np
import pandas as pd
from scipy.special import xlogy
from threadpoolctl import threadpool_limits
import site_identity as old
from controlled_common import ancestry
from common import ROOT,OUT,RESULTS,AA,HALL,FW,log
from prepare import CDR12,POS

R=RESULTS/'residue_switches';D=OUT/'residue_switches'
R.mkdir(exist_ok=True);D.mkdir(exist_ok=True)
SEEDS={'FQRL_57':'ST','FERG_55':'AC','FARG_55':'AC'}
_CACHE=None
BIO={'positive':'KR','negative':'DE','histidine':'H','aromatic':'FWY','hydrophobic':'AVILMFWY',
     'polar':'STNQ','gly_pro':'GP','cysteine':'C'}


def candidates():
    f=pd.read_csv(RESULTS/'tetrad_site_identity/tetrad_length_amino_acids.csv.gz')
    f=f[(f.cohort=='repertoire')&(f.bin_index>=0)];rows=[]
    for (t,pos),d in f.groupby(['tetrad','position']):
        meta=d.groupby('bin_index').agg(n=('denominator','first'),studies=('studies','first'))
        bins=meta.index[(meta.n>=100)&(meta.studies>=5)];key=f'{t}_{pos}'
        rec=dict(case=key,tetrad=t,position=int(pos),supported_bins=len(bins),selected=False,states='',selection='insufficient concentration/support')
        if len(bins):
            z=d[d.bin_index.isin(bins)].pivot(index='bin_index',columns='aa',values='equal_study_frequency').fillna(0)
            ranked=z.mean().sort_values(ascending=False)
            for k,mean_cut,peak_cut in [(2,.75,.80),(3,.80,.85)]:
                if len(ranked)<k:continue
                states=ranked.index[:k];mass=z[states].sum(axis=1)
                if ranked.iloc[k-1]>=.05 and ((len(bins)>=3 and mass.mean()>=mean_cut)or mass.max()>=peak_cut):
                    rec.update(selected=True,states=''.join(sorted(states)),selection='across_bins'if len(bins)>=3 and mass.mean()>=mean_cut else'local_extreme',
                               mean_mass=float(mass.mean()),max_mass=float(mass.max()));break
        if key in SEEDS:rec.update(selected=True,states=SEEDS[key],selection='user_seed')
        rows.append(rec)
    df=pd.DataFrame(rows);df.to_csv(R/'candidate_screen.csv',index=False)
    log(f'Selected {df.selected.sum()} candidates from {len(df)} tetrad/site combinations')


def cdr3_features(seqs):
    """Only CDR3-derived features; fixed definitions, no outcome-dependent motifs."""
    names=['L'];cat=[False];blocks=['L']
    for region in ['all','N3','middle','C3','center5']:
        for a in AA:names.append(f'C3_{region}_{a}_fraction');cat.append(False);blocks.append('C')
        for prop in list(BIO)+['charge','charge_density','entropy']:
            names.append(f'C3_{region}_{prop}');cat.append(False);blocks.append('C')
    for k in range(1,6):
        for side in ['N','C']:names.append(f'C3_{side}{k}');cat.append(True);blocks.append('C')
    extra=['C_count','has_C','first_C_fraction','last_C_fraction','C_in_middle','C_in_ends','positive_count','negative_count','G_count','P_count','max_same_aa_run']
    names+=['C3_'+s for s in extra];cat += [False]*len(extra);blocks+=['C']*len(extra)
    names += ['C3_di_'+a+b for a in AA for b in AA];cat += [False]*400;blocks+=['D']*400
    x=np.zeros((len(seqs),len(names)),np.float32);enc={a:i+1 for i,a in enumerate(AA)}
    for i,s in enumerate(seqs):
        length=len(s);idx=(length-5)//2;regions=[s,s[:3],s[3:-3],s[-3:],s[idx:idx+5]];row=[length]
        for region in regions:
            counts=np.array([region.count(a) for a in AA]);n=max(1,len(region));freq=counts/n;row.extend(freq)
            row.extend(sum(region.count(a)for a in aas)/n for aas in BIO.values())
            charge=sum(region.count(a) for a in 'KR')-sum(region.count(a)for a in'DE')
            row.extend([charge,charge/n,float(-xlogy(freq,freq).sum())])
        for k in range(1,6):row.extend([enc.get(s[k-1],0),enc.get(s[-k],0)])
        cc=s.count('C');run=1;best=1
        for a,b in zip(s[:-1],s[1:]):run=run+1 if a==b else 1;best=max(best,run)
        row.extend([cc,int(cc>0),s.find('C')/(length-1)if cc else -1,s.rfind('C')/(length-1)if cc else -1,
                    s[3:-3].count('C'),(s[:3]+s[-3:]).count('C'),sum(s.count(a)for a in'KR'),sum(s.count(a)for a in'DE'),s.count('G'),s.count('P'),best])
        x[i,:len(row)]=row
        di=np.zeros(400)
        for a,b in zip(s[:-1],s[1:]):
            if a in enc and b in enc:di[(enc[a]-1)*20+enc[b]-1]+=1/(length-1)
        x[i,len(row):]=di
    return x,np.array(names),np.array(cat),np.array(blocks)


def prepare():
    selected=pd.read_csv(R/'candidate_screen.csv');selected=selected[selected.selected].copy()
    root=ROOT/'data_library/derived/cdr3-prediction-v1';oldix=np.load(old.D/'repertoire_frequency_rows.npz')['source_index']
    keep=np.load(root/'near_representatives.npz')['keep'];ix=oldix[keep[oldix]]
    q=pd.read_parquet(root/'provenance.parquet').iloc[ix].reset_index(drop=True);raw=np.load(root/'features.npz')['raw_positions'][ix]
    tetrad=np.array([''.join(AA[int(v)-1]if v else'-'for v in r)for r in raw[:,np.array(HALL)-1]])
    relevant=np.isin(tetrad,selected.tetrad);q=q[relevant].reset_index(drop=True);raw=raw[relevant];ix=ix[relevant];tetrad=tetrad[relevant]
    q['tetrad']=tetrad;q['id']=q.sequence_id;q['group']=q.programme;q['L']=q.y;q['species']='unreported';q['source_index']=ix
    oldq=pd.read_parquet(old.D/'repertoire.parquet');mapping=oldq.groupby('programme').fold.first().to_dict();q['fold']=q.programme.map(mapping)
    assert q.fold.notna().all();q['fold']=q.fold.astype(int)
    q['model_sample']=False
    chosen=q.sort_values('sequence_id').groupby(['programme','tetrad'],sort=False).head(5000).index;q.loc[chosen,'model_sample']=True
    q.to_parquet(D/'cohort.parquet',index=False);np.savez_compressed(D/'raw.npz',raw=raw)
    log(f'Building CDR3 features for {len(q):,} near representatives')
    x,names,cat,blocks=cdr3_features(q.cdr3.tolist());np.savez_compressed(D/'cdr3_features.npz',X=x,names=names,categorical=cat,blocks=blocks)
    records=[];perstudy=[]
    for rec in selected.to_dict('records'):
        t=rec['tetrad'];p=rec['position'];states=rec['states'];m=(q.tetrad==t).to_numpy();valid=raw[:,p-1]>0
        target=np.array([AA[int(v)-1]if v else'-'for v in raw[:,p-1]])
        use=m&valid&q.model_sample.to_numpy()&np.isin(target,list(states));dd=q[use].copy();dd['target']=target[use]
        counts=dd.target.value_counts();groups=dd.groupby('target').programme.nunique()
        eligible=len(dd)>=150 and counts.reindex(list(states),fill_value=0).min()>=25 and groups.reindex(list(states),fill_value=0).min()>=3 and dd.programme.nunique()>=5
        overlap=dd.groupby('programme').target.nunique();strong=dd.groupby(['programme','target']).size().unstack(fill_value=0).reindex(columns=list(states),fill_value=0)
        rec.update(n_all=int(m.sum()),n_model_all=int((m&valid&q.model_sample.to_numpy()).sum()),n=int(use.sum()),groups=dd.programme.nunique(),
            selected_state_coverage=float(use.sum()/max(1,(m&valid&q.model_sample.to_numpy()).sum())),class_counts=json.dumps(counts.to_dict()),class_groups=json.dumps(groups.to_dict()),
            varying_programmes=int((overlap>=2).sum()),programmes_with_5_per_state=int((strong.min(axis=1)>=5).sum()),model_eligible=bool(eligible))
        records.append(rec)
        for (g,a),n in dd.groupby(['programme','target']).size().items():perstudy.append(dict(case=rec['case'],study=g,aa=a,n=int(n)))
    cases=pd.DataFrame(records);cases.to_csv(R/'candidates.csv',index=False);pd.DataFrame(perstudy).to_csv(R/'candidate_study_states.csv',index=False)
    meta={'source_near_representatives':int(len(oldix[keep[oldix]])),'candidate_union_rows':len(q),'selected_candidates':len(cases),'model_eligible':int(cases.model_eligible.sum()),
       'cdr3_features':len(names),'programme_folds':{k:int(v)for k,v in mapping.items()},'cap':'5000 minimum-SHA per programme/tetrad, before target filtering',
       'germline':'Target-masked nearest-alpaca amino-acid ancestry proxies; true germline calls not available in the analysis tables.'}
    (R/'cohorts.json').write_text(json.dumps(meta,indent=2)+'\n');log(meta)


def load_case(key,other=False):
    global _CACHE
    cases=pd.read_csv(R/'candidates.csv');rec=cases[cases.case==key].iloc[0].to_dict();pos=int(rec['position']);states=rec['states']
    if _CACHE is None:
        z=np.load(D/'cdr3_features.npz');_CACHE=(pd.read_parquet(D/'cohort.parquet'),np.load(D/'raw.npz')['raw'],{k:z[k]for k in z.files})
    q,raw,c=_CACHE
    target=raw[:,pos-1];m=(q.tetrad==rec['tetrad']).to_numpy()&q.model_sample.to_numpy()&(target>0)
    if not other:m &= np.isin(target,[AA.index(a)+1 for a in states])
    q=q[m].reset_index(drop=True);raw=raw[m];target=target[m];classes=list(states)+(['OTHER']if other else[])
    y=np.array([states.index(AA[int(v)-1])if AA[int(v)-1]in states else len(states)for v in target])
    x=c['X'][m].copy();names=c['names'].tolist();cat=c['categorical'].tolist();blocks=c['blocks'].tolist()
    # Only target-free numeric base positions; insertions are not silently inferred.
    extra_positions=[]
    for p in POS:
        if p==pos or p in HALL:continue
        extra_positions.append(p);names.append(f'IMGT{p}');cat.append(True);blocks.append('F'if p in FW else'O')
    x=np.column_stack([x,raw[:,np.array(extra_positions)-1]])
    loop_features=[];loop_names=[]
    for label,positions,seqs in [('CDR1',list(range(27,39)),q.cdr1),('CDR2',list(range(56,66)),q.cdr2)]:
        pp=[p for p in positions if p!=pos];rr=raw[:,np.array(pp)-1];den=np.maximum(1,(rr>0).sum(1))
        loop_names.append(label+'_length');loop_features.append(seqs.str.len().to_numpy())
        for prop,aas in BIO.items():loop_names.append(label+'_masked_'+prop);loop_features.append(np.isin(rr,[AA.index(a)+1 for a in aas]).sum(1)/den)
    x=np.column_stack([x,*loop_features]).astype(np.float32);names+=loop_names;cat += [False]*len(loop_names);blocks+=['O']*len(loop_names)
    anc=pd.DataFrame(ancestry(raw,exclude=[pos]));anc['species']='unreported'
    return rec,q,raw,y,classes,x,np.array(names),np.array(cat),np.array(blocks),anc


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['candidates','prepare']);args=ap.parse_args()
    with threadpool_limits(limits=2):{'candidates':candidates,'prepare':prepare}[args.mode]()
