"""Retest the locked 160 candidates on expanded groups without retuning."""
import json,math
import numpy as np
from regenerate import ROOT,HERE,Counts
from deep_math import contrast,information,conditional_loge,ebh,table
from matrices import discretize
def main():
 old=json.loads((HERE/'higher_order_results.json').read_text());lock=json.loads((HERE/'interaction_search_locked.json').read_text());mf=json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text());variables=lock['variables'];output=[{**r,'by_study':{}} for r in old['results']]
 for study in mf['known_studies']:
  with np.load(ROOT/'.cache/rule_regeneration/studies'/f'{study}.npz') as f:d={k:f[k] for k in f.files}
  mask=d['hallmark']==b'FERG';d={k:v[mask] for k,v in d.items()};cdr=discretize(d,mf['features'])
  binary=np.column_stack([(d['X'][:,v['position']-1]==v['code']).astype(np.uint8) if v['kind']=='framework' else (cdr[v['feature']]==v['code']).astype(np.uint8) for v in variables]);valid=np.column_stack([d['X'][:,v['position']-1]>0 if v['kind']=='framework' else d['features'][:,mf['features'].index(v['feature'].split('_')[0]+'_len')]>0 for v in variables])
  for r in output:
   combo=r['indices'];rows=np.flatnonzero(np.all(valid[:,combo],axis=1));ct=table(binary,combo,rows);theta,se=contrast(ct)
   r['by_study'][study]={'n':len(rows),'min_cell':int(ct.min()),'counts':ct.tolist(),'theta':theta,'contrast_se_proxy':se,'connected_information_bits':information(ct),'log_e_proxy_units':conditional_loge(ct,r['fixed_alternative_theta'])}
  print('Retested',study,len(d['X']),flush=True)
 for r in output:
  held=[r['by_study'][s] for s in mf['heldout_studies']];theta=r['fixed_alternative_theta'];r['replication_log_e']=min(x['log_e_proxy_units'] for x in held);r['same_direction_validation']=all(x['theta']*theta>0 for x in held);r['same_direction_studies']=sum(x['theta']*theta>0 for x in r['by_study'].values());r['adequate_validation_support']=all(x['n']>=1000 and x['min_cell']>=10 for x in held);r['nontrivial_validation_effect']=all(abs(x['theta'])>=math.log(2) and x['connected_information_bits']>=.001 for x in held)
 for r,flag in zip(output,ebh([r['replication_log_e'] for r in output])):r['ebh_screen_proxy_units']=bool(flag);r['robust_screen_pass']=bool(flag and r['same_direction_validation'] and r['adequate_validation_support'] and r['nontrivial_validation_effect'] and r['same_direction_studies']>=5)
 result={**old,'results':output,'seconds':None,'status':'Retrospective uncapped sensitivity; hypotheses and fixed alternatives inherited unchanged from capped discovery. Expanded evaluation also excludes records with an empty CDR when that CDR supplies a tested feature. No fresh independent validation.','passed':sum(r['robust_screen_pass'] for r in output)}
 (HERE/'higher_order_expanded.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print('Expanded higher-order passes',result['passed'],flush=True)
if __name__=='__main__':main()
