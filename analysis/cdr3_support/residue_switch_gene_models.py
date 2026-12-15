"""Sensitivity to recovered nucleotide-derived V/J calls, using held-out studies."""
import argparse,json,time
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import balanced_accuracy_score,roc_auc_score
from threadpoolctl import threadpool_limits
import residue_switch_data as d
from residue_switch_models import boost_predict,probabilities
from common import weights,log,AA,ROOT
from controlled_common import bh

DEST=d.D/'gene_models';DEST.mkdir(exist_ok=True)
FOCUS=['FQRL_57','FERG_55','FARG_55','FGRG_55','FQRG_55']

def mutation_features(raw,anc,target):
    """Target-free local divergence from available alpaca reference sequences.

    Other reference species stay missing rather than being matched by name alone.
    """
    refs=json.loads((ROOT/'analysis/association_atlas/references/translated.json').read_text())['functional_references']
    refs={'alpaca:'+r['name']:np.array([AA.index(a)+1 if a in AA else 0 for a in r['aa'][:104]],int)for r in refs}
    reference=np.zeros((len(raw),104),int);valid=np.zeros(len(raw),bool)
    for i,gene in enumerate(anc.V_gene):
        if gene in refs:reference[i]=refs[gene];valid[i]=True
    values=[]
    for region in [range(27,39),range(56,66),[p for p in d.FW if p<=104]]:
        pos=np.array([p-1 for p in region if p!=target]);observed=raw[:,pos];expected=reference[:,pos];use=(observed>0)&(expected>0);den=np.maximum(1,use.sum(1));mismatch=use&(observed!=expected)
        values.extend([mismatch.sum(1).astype(float),mismatch.sum(1)/den])
        for aas in ['C','KR','DE','FWY','STNQ']:
            code=[AA.index(s)+1 for s in aas];change=((np.isin(observed,code).astype(float)-np.isin(expected,code))*use).sum(1)/den;values.append(change)
    result=np.column_stack(values);result[~valid]=np.nan
    return result

def case_data(key,quality):
    rec,q,raw,y,classes,x,names,cat,blocks,a=d.load_case(key)
    genes=pd.read_parquet(d.D/'provider_gene_calls.parquet').set_index('id').reindex(q.id).reset_index()
    keep=genes.consistent_primary_VJ.fillna(False).to_numpy(bool)
    if quality=='species_match':keep &= genes.all_V_species_match.fillna(False).to_numpy(bool)
    q=q[keep].reset_index(drop=True);genes=genes[keep].reset_index(drop=True);a=a[keep].reset_index(drop=True)
    for out,ref,call in [('V_gene','V_call_reference_species','V_call'),('J_gene','J_call_reference_species','J_call')]:a[out]=genes[ref]+':'+genes[call]
    a['organism']=genes.species_call
    y=y[keep];counts=np.bincount(y,minlength=len(classes))
    groups=[q.group[y==i].nunique() for i in range(len(classes))]
    eligible=len(q)>=150 and min(counts)>=25 and min(groups)>=3 and q.group.nunique()>=5
    meta=dict(case=key,quality=quality,n=len(q),groups=q.group.nunique(),counts=json.dumps(dict(zip(classes,map(int,counts)))),state_groups=json.dumps(dict(zip(classes,groups))),eligible=bool(eligible))
    return rec,q,raw[keep],y,classes,x[keep],names,cat,blocks,a,meta

def run(key):
    for quality in ['consistent_calls','species_match']:
        rec,q,raw,y,classes,x,names,cat,blocks,a,meta=case_data(key,quality)
        (DEST/f'{key}_{quality}_cohort.json').write_text(json.dumps(meta,indent=2)+'\n')
        if not meta['eligible']:continue
        group=q.group.to_numpy();fold=q.fold.to_numpy();K=len(classes)
        # Full CDR1 string is target-free at all current outcome positions.
        x=np.column_stack([x,q.cdr1.str.contains('C').to_numpy(float)]);names=np.append(names,'CDR1_has_C');cat=np.r_[cat,False];blocks=np.append(blocks,'O')
        mut=mutation_features(raw,a,int(rec['position']));x=np.column_stack([x,mut]);names=np.append(names,[f'mutation_{j}'for j in range(mut.shape[1])]);cat=np.r_[cat,np.zeros(mut.shape[1],bool)];blocks=np.append(blocks,['M']*mut.shape[1])
        model_cols={name:np.isin(blocks,list(letters)) for name,letters in [('proxy_AL','L'),('gene_A',''),('gene_AL','L'),('gene_AC','LC'),('gene_AF','LF'),('gene_AO','LO'),('gene_AFO','LFO'),('gene_full','LCFO')]}
        model_cols.update(mutation_only=np.isin(blocks,list('LM')),full_with_mutation=np.isin(blocks,list('LCFOM')))
        if len(classes) in (2,3):
            for name,extra in {
                'c3_cysteine':np.array([str(n).startswith('C3_') and ('cysteine' in str(n) or str(n) in ['C3_C_count','C3_has_C','C3_first_C_fraction','C3_last_C_fraction','C3_C_in_middle','C3_C_in_ends']) for n in names]),
                'cdr1_cysteine':names=='CDR1_has_C',
                'two_cysteines':np.isin(names,['CDR1_has_C','C3_has_C']),
                'c3_charge':np.array([str(n).startswith('C3_') and any(s in str(n) for s in ['charge','positive','negative','histidine']) for n in names]),
                'c3_endpoints':np.array([str(n).startswith(('C3_N','C3_C3_')) or str(n) in ['C3_C1','C3_C2','C3_C3','C3_C4','C3_C5'] for n in names]),
            }.items():model_cols[name]=(blocks=='L')|extra
        for f in sorted(set(fold)):
            path=DEST/f'{key}_{quality}_fold{f}.npz'
            old=np.load(path)if path.exists()else None
            if old is not None and all(m in old.files for m in model_cols):continue
            started=time.time();tr=fold!=f;te=~tr;pred={m:old[m]for m in model_cols if old is not None and m in old.files}
            assert not set(group[tr])&set(group[te])
            prior=np.bincount(y[tr],weights=weights(group[tr]),minlength=K);prior/=prior.sum();pred['prior']=probabilities(np.tile(prior,(te.sum(),1)))
            for name,ix in model_cols.items():
                if name in pred:continue
                anc=a.drop(columns=['V_gene','J_gene','organism'])if name=='proxy_AL'else a
                pred[name]=boost_predict(anc,x[:,ix],cat[ix],tr,te,y,group,K)
            np.savez_compressed(path,id=q.id.to_numpy(dtype=str)[te],y=y[te],group=group[te].astype(str),classes=np.array(classes),**{k:v.astype(np.float32)for k,v in pred.items()})
            log(f'{key} {quality} fold {f}: {time.time()-started:.1f}s')

def collect():
    cohorts=[json.loads(p.read_text()) for p in DEST.glob('*_cohort.json')];pd.DataFrame(cohorts).to_csv(d.R/'gene_model_cohorts.csv',index=False)
    per=[];scores=[];comparisons=[];rng=np.random.default_rng(20261125)
    for rec in cohorts:
        if not rec['eligible']:continue
        key=rec['case'];quality=rec['quality'];files=sorted(DEST.glob(f'{key}_{quality}_fold*.npz'));z=[np.load(p)for p in files]
        if not z or sum(len(p['y'])for p in z)!=rec['n']:continue
        y=np.concatenate([p['y']for p in z]);g=np.concatenate([p['group']for p in z]);K=len(z[0]['classes']);groups,iv=np.unique(g,return_inverse=True);nn=np.bincount(iv);by={}
        mods=[m for m in z[0].files if m not in ['id','y','group','classes']]
        for model in mods:
            p=np.concatenate([p[model]for p in z]).astype(float);loss=-np.log(p[np.arange(len(y)),y]);acc=p.argmax(1)==y;brier=(p*p).sum(1)-2*p[np.arange(len(y)),y]+1
            by[model]=np.bincount(iv,weights=loss)/nn;bs=[];au=[]
            for i,gg in enumerate(groups):
                m=g==gg;valid=len(set(y[m]))==K;ba=balanced_accuracy_score(y[m],p[m].argmax(1))if valid else np.nan;auc=roc_auc_score(y[m],p[m,1])if valid and K==2 else np.nan;bs.append(ba);au.append(auc)
                per.append(dict(case=key,quality=quality,model=model,group=gg,n=int(m.sum()),log_loss=by[model][i],accuracy=acc[m].mean(),balanced_accuracy=ba,auc=auc))
            scores.append(dict(case=key,quality=quality,model=model,n=len(y),groups=len(groups),log_loss=by[model].mean(),accuracy=(np.bincount(iv,weights=acc)/nn).mean(),brier=(np.bincount(iv,weights=brier)/nn).mean(),balanced_accuracy=np.nanmean(bs)if np.isfinite(bs).any()else np.nan,auc=np.nanmean(au)if np.isfinite(au).any()else np.nan,groups_with_all_states=int(np.isfinite(bs).sum())))
        pairs={m:('gene_AL',m)for m in mods if m not in ['gene_A','gene_AL','prior','proxy_AL','full_with_mutation']}
        pairs.update(gene_after_proxy=('proxy_AL','gene_AL'),cdr3_after_outside=('gene_AFO','gene_full'),full_after_prior=('prior','gene_full'))
        if 'gene_A'in mods:pairs['length_after_gene']=('gene_A','gene_AL')
        if 'full_with_mutation'in mods:pairs['mutation_after_full']=('gene_full','full_with_mutation')
        if 'two_cysteines'in mods:pairs.update(c3_after_cdr1_cysteine=('cdr1_cysteine','two_cysteines'),full_after_two_cysteines=('two_cysteines','gene_full'))
        for name,(before,after)in pairs.items():
            delta=by[before]-by[after];G=len(groups);boot=delta[rng.integers(G,size=(4000,G))].mean(1);se=delta.std(ddof=1)/np.sqrt(G);pv=2*stats.t.sf(abs(delta.mean()/se),G-1)if se>1e-12 else 1.
            comparisons.append(dict(case=key,quality=quality,comparison=name,before=before,after=after,groups=G,gain_nats=delta.mean(),relative_gain=delta.mean()/by[before].mean(),low=np.quantile(boot,.025),high=np.quantile(boot,.975),positive_groups=int((delta>0).sum()),p=pv))
    pd.DataFrame(scores).to_csv(d.R/'gene_prediction_scores.csv',index=False);pd.DataFrame(per).to_csv(d.R/'gene_prediction_per_study.csv',index=False)
    cc=pd.DataFrame(comparisons);cc['q_joint']=bh(cc.p);cc.to_csv(d.R/'gene_prediction_comparisons.csv',index=False);log(f'Gene sensitivity: {len(scores)} scores, {len(cc)} comparisons')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['run','all','collect']);p.add_argument('--case');p.add_argument('--partition',type=int);a=p.parse_args()
    with threadpool_limits(limits=2):
        if a.mode=='run':run(a.case)
        elif a.mode=='collect':collect()
        else:
            c=pd.read_csv(d.R/'candidates.csv');keys=c[c.model_eligible]['case'].tolist();keys=FOCUS+[k for k in keys if k not in FOCUS]
            for i,key in enumerate(keys):
                if a.partition is None or i%2==a.partition:run(key)
