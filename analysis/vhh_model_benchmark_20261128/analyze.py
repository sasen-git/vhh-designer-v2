from pathlib import Path
import json,hashlib,re,traceback
import numpy as np
import pandas as pd
from metrics import *

H=Path(__file__).resolve().parent;R=H/'results';N=R/'normalized';N.mkdir(exist_ok=True)
CS=json.loads((H/'inputs/run_cases.json').read_text())

def available(case,model):
    short=case['instance'].replace('pdb_0000','')
    if model=='nbforge':
        folder=H/'predictions/nbforge';csv=folder/'nbforge_summary.csv'
        if not csv.exists():return []
        t=pd.read_csv(csv);t=t[t.pdb_id==short]
        return [dict(path=folder/f'{short}.pdb',score=float(r.plddt_mean),native=r.to_dict()) for _,r in t.iterrows()]
    job=f'vhh-20261128-{model}-screened5-{model}-{short}';folder=H/'predictions/cloud'/job
    csv=folder/'metrics.csv'
    if not csv.exists():return []
    table=pd.read_csv(csv);col='ranking_score' if model=='protenix' else 'confidence_score'
    assert col in table.columns,(model,table.columns)
    # Rank before loading any reference coordinates. Stable tie break by relative path.
    table=table.sort_values([col,'pdb_filepath'],ascending=[False,True],kind='stable')
    return [dict(path=folder/r.pdb_filepath,score=float(r[col]),native=r.to_dict()) for _,r in table.iterrows()]

def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,(np.bool_,)):return bool(x)
    if isinstance(x,(np.integer,)):return int(x)
    if isinstance(x,(float,np.floating)):return float(x) if math.isfinite(x) else None
    return x

def main():
    allscores=[];errors=[];groups=[];refqa=[]
    for c in CS:
        ref=load_npz(H/'inputs/references'/f'{c["id"]}.npz')
        reference_self,_=score(ref,ref,c);assert reference_self['cdr3_backbone_rmsd']<1e-8
        refqa.append(dict(id=c['id'],instance=c['instance'],quality=geometry(ref,c),native_disulfides=reference_self['disulfides']))
        # Round-trip normalized PDB sequence and atom-position mapping.
        ra,rm,_=parse_prediction(H/'inputs/references'/f'{c["id"]}.pdb',c)
        assert rm['mismatches']==0 and set(ra)==set(ref),(c['instance'],'reference roundtrip')
        for model in ['nbforge','boltz','protenix']:
            outputs=available(c,model);case_scores=[]
            for rank,output in enumerate(outputs,1):
                base=dict(id=c['id'],instance=c['instance'],model=model,rank=rank,confidence=output['score'],path=str(output['path'].relative_to(H)),native_metrics=output['native'])
                try:
                    pred,mapping,b= parse_prediction(output['path'],c)
                    metrics,aligned=score(pred,ref,c)
                    metrics.update(base);metrics['mapping']=mapping
                    h3ca=[k for k in b if k[1]=='CA' and region(c['imgt_labels'][k[0]])=='CDR3']
                    metrics['cdr3_bfactor_mean']=float(np.mean([b[k] for k in h3ca]))
                    metrics['file_sha256']=hashlib.sha256(output['path'].read_bytes()).hexdigest()
                    if rank==1:
                        write_pdb(N/f'{c["id"]}_{model}.pdb',aligned,c,b)
                        save_npz(N/f'{c["id"]}_{model}.npz',aligned)
                    allscores.append(metrics);case_scores.append(metrics)
                except Exception as exc:
                    errors.append({**base,'error':str(exc),'traceback':traceback.format_exc()})
            top=next((s for s in case_scores if s['rank']==1),None)
            best=min(case_scores,key=lambda s:s['cdr3_backbone_rmsd']) if case_scores else None
            groups.append(dict(id=c['id'],instance=c['instance'],model=model,requested=1 if model=='nbforge' else 25,
                listed=len(outputs),scored=len(case_scores),top=top,best_oracle_rank=best['rank'] if best else None,
                best_oracle_rmsd=best['cdr3_backbone_rmsd'] if best else None,
                unique_coordinate_files=len(set(s['file_sha256'] for s in case_scores))))
    (R/'scores.json').write_text(json.dumps(clean(allscores),indent=2,allow_nan=False))
    (R/'groups.json').write_text(json.dumps(clean(groups),indent=2,allow_nan=False))
    (R/'failures.json').write_text(json.dumps(clean(errors),indent=2,allow_nan=False))
    (R/'reference_quality.json').write_text(json.dumps(clean(refqa),indent=2,allow_nan=False))
    rows=[]
    for s in allscores:
        row={k:s[k] for k in ['id','instance','model','rank','confidence','cdr3_backbone_rmsd','cdr3_ca_rmsd','cdr3_internal_rmsd','framework_rmsd','atom_coverage','cdr3_bfactor_mean','native_disulfides','recovered_disulfides','nonnative_disulfides']}
        row.update({f'contact_{k}':s['contacts']['4.5'][k] for k in ['precision','recall','f1','jaccard']})
        row.update({k:s['quality'][k] for k in ['peptide_outlier_count','severe_clash_count','complete_h3_backbone']})
        rows.append(row)
    table=pd.DataFrame(rows);table.to_csv(R/'all_sample_metrics.csv',index=False)
    if len(table):
        top=table[table['rank']==1];top.to_csv(R/'top_ranked_metrics.csv',index=False)
        print(top[['instance','model','cdr3_backbone_rmsd','contact_f1','recovered_disulfides','native_disulfides','atom_coverage']].to_string(index=False))
    print('scored',len(allscores),'failures',len(errors),'listed',sum(g['listed'] for g in groups))

if __name__=='__main__':main()
