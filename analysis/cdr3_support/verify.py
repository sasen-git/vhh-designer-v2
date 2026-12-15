"""Independent checks of identities, geometry, grouping and reported metrics."""
import collections,json
import numpy as np
import pandas as pd
import joblib
from common import OUT,OLD,RESULTS,evaluate,AA,FW
from predict import getsets
from midpoint import getrows,window

def main():
    passed=[]
    def check(ok,name):
        assert bool(ok),name
        passed.append(name)
    d=np.load(OUT/'support_features.npz');old=np.load(OLD/'evaluation_rows.npz');names=d['names'].tolist();sets,a,b=getsets(names)
    check(np.array_equal(d['row_index'],old['row_index'])and np.array_equal(d['y'],old['y']),'Primary identities and targets match the original held-out-study cohort')
    check(all('CDR3'not in n for n in names)and not any(f'IMGT{i}'in names for i in range(105,118)),'Every length feature excludes CDR3')
    pr=pd.read_parquet(OLD/'provenance.parquet').iloc[d['row_index']];check(np.array_equal(pr.cdr3.str.len(),d['y']),'Targets independently equal corrected full CDR3 lengths')
    check(not set(a)&set(b),'CDR1 and CDR2 feature sets are disjoint')
    for f in range(5):
        m=joblib.load(OUT/'models'/f'fold{f}_cdr12_additive.joblib');check(m.interaction_cst==[list(range(len(a))),list(range(len(a),len(a)+len(b)))],f'Fold {f} additive model cannot mix CDR1/CDR2 within a tree')
    prediction=np.load(OUT/'oof_predictions.npz');report=json.loads((RESULTS/'benchmark.json').read_text());g=d['programme'];y=d['y'].astype(float)
    for key in prediction.files:
        p=prediction[key];check(len(p)==len(y)and np.isfinite(p).all(),f'{key}: complete finite predictions')
        got=evaluate(y,p,g)['macro']['mae'];check(abs(got-report[key]['macro']['mae'])<1e-6,f'{key}: reported study-balanced error recalculates')
    folds=old['fold']
    for f in range(5):
        check(not set(g[folds==f])&set(g[folds!=f]),f'Fold {f} holds out entire research programmes')
        r=json.loads((RESULTS/f'cross_pair_fold{f}.json').read_text());check(len(r['ranking'])==120 and r['selected']==min(r['ranking'],key=lambda v:v['inner_mse']),f'Fold {f} pair selection uses its 120 inner-validation scores')
    rows=getrows();st=json.loads((RESULTS/'structural_summary.json').read_text());check(len(rows)==st['complete_unique_domains']==len(set(r['sequence']for r in rows)),'Complete structural cohort has unique full-domain sequences')
    ids=json.loads((RESULTS/'one_two_structure_ids.json').read_text());lookup={r['instance']:r for r in rows}
    for key,nc,nb in [('one',2,1),('two',4,2)]:
        for id in ids[key]:
            r=lookup[id];usage=collections.Counter(p for v in r['bonds']for p in [v['a'],v['b']]);assert r['cysteines']==nc and r['n_bonds']==nb and r['canonical_bond']and r['all_cys_sg_observed']and max(usage.values())==1
            assert all(1.8<=v['distance']<=2.3 for v in r['bonds'])
        check(len(ids[key])==st['one_bond'if key=='one'else'two_bonds']['n'],f'{key}: disjoint observed cysteines and SG distances establish the reported geometric bond class')
    mid=pd.read_parquet(OUT/'midpoint_domains.parquet');check(set(mid.instance)==set(lookup),'Midpoint and structural cohorts contain identical domains')
    for r in rows:
        L=r['cdr3_length'];assert len(r['cdr3_residue_support'])==L;assert sum(window(L))==min(L,5 if L%2 else 4)
        assert ''.join(q['aa']for q in r['cdr3_residue_support'])==r['cdr3'];assert sum(v['region']=='CDR3'for v in r['ca_trace'])==L
    check(True,'Every midpoint window is symmetric and every experimental CDR3 has complete C-alpha coverage')
    z=np.load(OUT/'midpoint_oof.npz')
    for group in np.unique(z['group']):assert len(set(z['fold'][z['group']==group]))==1
    by=mid.set_index('instance').loc[z['instance']]
    for field in ['citation','cdr3']:
        for value in by[field].unique():assert len(set(z['fold'][(by[field]==value).to_numpy()]))==1
    check(True,'Shape prediction holds publications and identical CDR3 strings wholly within single test folds')
    check(np.array_equal(z['y'],(by.framework_class=='contacting').to_numpy()),'Shape-model target is measured midpoint contact class, not sequence length')
    selected=['pdb_00007on5-A','pdb_00004jvp-A'];ex=mid.set_index('instance').loc[selected];check((ex.cdr3_length==20).all()and(ex.hallmark=='FERG').all()and ex.framework_mid_fraction.tolist()==[0,.5],'Visual examples have the stated identical length/hallmark and different measured midpoint contacts')
    output={'passed':len(passed),'checks':passed};(RESULTS/'verification.json').write_text(json.dumps(output,indent=2));print(f'{len(passed)} checks passed')

if __name__=='__main__':main()
