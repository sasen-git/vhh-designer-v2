"""Audit scientific invariants, stored predictions and target-masking."""
import json,hashlib
import numpy as np
import pandas as pd
from scipy import stats
from threadpoolctl import threadpool_limits
import residue_switch_data as d
import residue_switch_gene_models as gm
from controlled_common import bh
from common import log

def main():
    c=pd.read_csv(d.R/'candidates.csv');main_scores=pd.read_csv(d.R/'prediction_scores.csv');gene_scores=pd.read_csv(d.R/'gene_prediction_scores.csv');checks=[];baselines=[]
    count_files=0;count_predictions=0
    for key in c[c.model_eligible]['case']:
        rec,q,raw,y,classes,x,names,cat,blocks,a=d.load_case(key)
        assert q.id.is_unique and q.cdr3.str.len().eq(q.L).all() and q.L.between(9,26).all()
        pos=int(rec['position']);assert f'IMGT{pos}'not in names
        original=d._CACHE;oq,orr,oc=original;modified=orr.copy();mask=oq.tetrad.eq(rec['tetrad']).to_numpy()
        n1,n2=[d.AA.index(s)+1 for s in classes[:2]];m1=mask&(modified[:,pos-1]==n1);m2=mask&(modified[:,pos-1]==n2)
        modified[m1,pos-1]=n2;modified[m2,pos-1]=n1
        # Same-length arbitrary CDR2 identities cannot influence its masked summary.
        mq=oq.copy()
        if pos==57:mq.loc[mask,'cdr2']=mq.loc[mask,'cdr2'].map(lambda s:'A'*len(s))
        d._CACHE=(mq,modified,oc)
        _,q2,_,y2,cl2,x2,nn2,cat2,blocks2,a2=d.load_case(key)
        assert np.array_equal(q.id,q2.id) and not np.array_equal(y,y2)
        assert np.array_equal(x,x2) and a.equals(a2) and np.array_equal(names,nn2)
        d._CACHE=original
        for other in ([False,True]if key in d.SEEDS else[False]):
            label=key+('_OTHER'if other else'');expected=d.load_case(key,other=other);qq=expected[1];yy=expected[3]
            files=sorted((d.D/'models').glob(f'{label}_fold*.npz'));pieces=[np.load(p)for p in files];ids=np.concatenate([p['id']for p in pieces]);actual_y=np.concatenate([p['y']for p in pieces]);assert len(set(ids))==len(qq) and set(ids)==set(qq.id)
            order=qq.set_index('id').index.get_indexer(ids);assert np.array_equal(yy[order],actual_y)
            model_names=[n for n in pieces[0].files if n not in ['id','y','group','classes']]
            group=np.concatenate([p['group']for p in pieces]);by={}
            for model in model_names:
                pred=np.concatenate([p[model]for p in pieces]);assert np.isfinite(pred).all() and (pred>0).all() and np.allclose(pred.sum(1),1,atol=1e-6)
                loss=-np.log(pred[np.arange(len(ids)),actual_y].astype(float));v=pd.Series(loss).groupby(group).mean();by[model]=v
                saved=main_scores[(main_scores.case==label)&(main_scores.model==model)].log_loss.iloc[0];assert abs(saved-v.mean())<1e-7
                count_predictions+=len(pred)
            if not other:
                for model in ['A','AL','full']:
                    delta=by['prior']-by[model];G=len(delta);se=delta.std(ddof=1)/np.sqrt(G);pv=2*stats.t.sf(abs(delta.mean()/se),G-1)if se>1e-12 else 1.
                    baselines.append(dict(case=key,model=model,gain_over_prior=delta.mean(),relative_gain=delta.mean()/by['prior'].mean(),positive_groups=int((delta>0).sum()),groups=G,p=pv))
                for p in files:
                    note=json.loads(p.with_suffix('.json').read_text());assert not set(note['train_programmes'])&set(note['test_programmes'])
                    if 'template_seed'in note:
                        seed=json.loads((d.D/'models'/f"{note['template_seed']}_fold{note['fold']}.json").read_text());assert not set(seed['train_programmes'])&set(note['test_programmes']);assert set(note['template_features'])==set(seed['selected_features'])
            count_files+=len(files)
        for quality in ['consistent_calls','species_match']:
            rr=gm.case_data(key,quality);meta=rr[-1]
            if not meta['eligible']:continue
            changed=rr[2].copy();changed[:,pos-1]=(changed[:,pos-1]%20)+1
            assert np.array_equal(gm.mutation_features(rr[2],rr[9],pos),gm.mutation_features(changed,rr[9],pos),equal_nan=True)
            qq=rr[1];yy=rr[3];files=sorted(gm.DEST.glob(f'{key}_{quality}_fold*.npz'));pieces=[np.load(p)for p in files];ids=np.concatenate([p['id']for p in pieces]);actual_y=np.concatenate([p['y']for p in pieces]);assert len(set(ids))==len(qq)and set(ids)==set(qq.id)
            order=qq.set_index('id').index.get_indexer(ids);assert np.array_equal(yy[order],actual_y)
            for path,piece in zip(files,pieces):
                f=int(path.stem.rsplit('fold',1)[1]);assert set(piece['group'])==set(qq.loc[qq.fold==f,'group']);assert not set(piece['group'])&set(qq.loc[qq.fold!=f,'group'])
            group=np.concatenate([p['group']for p in pieces])
            for model in [n for n in pieces[0].files if n not in ['id','y','group','classes']]:
                pred=np.concatenate([p[model]for p in pieces]);assert np.isfinite(pred).all()and(pred>0).all()and np.allclose(pred.sum(1),1,atol=1e-6)
                loss=-np.log(pred[np.arange(len(ids)),actual_y].astype(float));mean=pd.Series(loss).groupby(group).mean().mean();saved=gene_scores[(gene_scores.case==key)&(gene_scores.quality==quality)&(gene_scores.model==model)].log_loss.iloc[0];assert abs(mean-saved)<1e-7
                count_predictions+=len(pred)
            count_files+=len(files)
        checks.append(dict(case=key,rows=len(q),target_mask_invariant=True,OOF_complete=True,score_recomputed=True))
    b=pd.DataFrame(baselines);b['q_sanity']=bh(b.p);b.to_csv(d.R/'prior_baseline_sanity.csv',index=False)
    seq='ACDEKRGHC';xx,nn,_,_=d.cdr3_features([seq]);v=dict(zip(nn,xx[0]));assert v['L']==9 and v['C3_has_C']==1 and v['C3_C_count']==2 and v['C3_all_charge']==0
    assert v['C3_C_in_middle']==0 and v['C3_C_in_ends']==2
    report=dict(passed=True,cases=len(checks),fold_files=count_files,prediction_rows_checked=count_predictions,checks=checks,
      scope='Target perturbation covers target-masked features only. Provider nucleotide gene calls include the target and are explicitly a conditioning sensitivity.',
      remaining_limits=['No experimentally verified germline genotypes or clone identities.','Stored models use programme-held-out folds, not an untouched external discovery cohort.'])
    (d.R/'verification.json').write_text(json.dumps(report,indent=2)+'\n');log(report|{'checks':f'{len(checks)} cases passed'})

if __name__=='__main__':
    with threadpool_limits(limits=2):main()
