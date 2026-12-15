"""Independent guards against leakage, split errors, and incorrect statistical arithmetic."""
import json,hashlib
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from model import data,features,weights
from prepare import HERE,OUT,POS,FW,HALL,VERNIER
from signals import pair_fit

def main():
    checks=[]
    d,ix=data();names=d['names'].tolist();sets=features(names)
    assert len(FW)==93 and len(POS)==115 and len(set(HALL+VERNIER))==20
    assert not any(105<=int(n[4:])<=117 for n in names if n.startswith('IMGT'))
    assert not np.any(d['raw_positions'][:,104:117])
    assert not any('cdr3' in n.lower() or 'total_length' in n.lower() for n in names)
    assert all(d['categorical'][names.index(f'IMGT{p}')] for p in POS)
    checks.append('CDR3 positions erased; no CDR3 or total-length feature; amino acids categorical; 4/17/20 position sets exact')
    prov=pd.read_parquet(OUT/'provenance.parquet');primary=prov[d['primary']]
    assert primary.cdr3.nunique()==len(primary)
    assert np.array_equal(prov.cdr3.str.len().to_numpy(),d['y'])
    assert np.isfinite(d['X']).all()
    checks.append('Every primary representative has a unique exact CDR3; insertion-preserving target equals stored string length')
    ev=np.load(OUT/'evaluation_rows.npz');assert np.array_equal(ev['row_index'],ix)
    for g in np.unique(ev['programme']):assert len(set(ev['fold'][ev['programme']==g]))==1
    for joined in ['Wang_Zhang','Hanke']:assert joined in set(ev['programme'])
    checks.append('Each programme appears in exactly one evaluation fold; related study pairs remain together')
    near=np.load(OUT/'near_representatives.npz');loc=near['primary_row_index'];groups=near['component'];keep=near['keep'][loc]
    f=pd.DataFrame({'component':groups,'programme':d['programme'][loc],'keep':keep})
    assert not f[f.keep].component.duplicated().any()
    pgcount=f.groupby('component').programme.nunique();assert (pgcount.loc[f[f.keep].component]==1).all()
    checks.append('Stricter representatives are unique by near-CDR3 component, with no retained cross-programme component')
    # Synthetic interaction: balanced XOR has no additive main effect but a known joint effect.
    n=np.zeros(441);sy=np.zeros(441)
    for a,b,val in [(1,1,10),(1,2,20),(2,1,20),(2,2,10)]:n[a*21+b]=10000;sy[a*21+b]=10000*val
    with threadpool_limits(limits=1):add,joint=pair_fit(n,sy)
    k=np.array([22,23,43,44]);assert np.max(abs(add[k]-15))<1e-8
    assert np.max(abs(joint[k]-[10,20,20,10]))<.051
    checks.append('Pair estimator recovers a known interaction while its additive model correctly has no signal')
    report=json.loads((HERE/'results/benchmark.json').read_text());pred=np.load(OUT/'oof_predictions.npz')
    assert set(pred.files)==set(report)
    for key in pred.files:
        values=pred[key];assert len(values)==len(ix) and np.isfinite(values).all()
        pgmae=[float(np.mean(abs(d['y'][ix][ev['programme']==g]-values[ev['programme']==g]))) for g in np.unique(ev['programme'])]
        assert abs(np.mean(pgmae)-report[key]['macro']['mae'])<1e-5
    checks.append(f'All {len(pred.files)} complete out-of-fold prediction sets have correct coverage and independently recalculated programme MAE')
    for f in range(5):
        search=json.loads((HERE/f'results/search_fold{f}.json').read_text());assert len(search['selected'])==len(set(search['selected']))==8
        assert all(p in POS for p in search['selected'])
        pair=json.loads((HERE/f'results/pair_fold{f}.json').read_text());assert pair['candidate_count']==120
    checks.append('Five nested searches retained valid distinct positions and evaluated 120 screened pairs each')
    audit=json.loads((HERE/'results/data_audit.json').read_text())
    assert audit['protocol_sha256']==hashlib.sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest()
    checks.append('Original protocol checksum unchanged since data preparation')
    result={'passed':len(checks),'checks':checks,'main_n':len(ix),'primary_n':int(d['primary'].sum())}
    (HERE/'results/checks.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))

if __name__=='__main__':main()
