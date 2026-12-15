"""Discovery-only within-context permutation controls for selected MI screens."""
import json
from pathlib import Path
import numpy as np
from matrices import context_groups,discretize,pair_table,mi
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]

def main():
 m=json.loads((HERE/'data_manifest.json').read_text());choices=json.loads((HERE/'locked_state_choices.json').read_text())
 with np.load(ROOT/'.cache/pattern_mining/study_sample.npz') as f:d={k:f[k] for k in f.files}
 train=np.isin(d['study'],m['discovery_studies']);groups=context_groups(d,train);sg=context_groups(d,train,False);features=discretize(d,m['features']);rng=np.random.default_rng(20261121);results=[]
 for ci,c in enumerate(choices):
  x=d['X'][:,c['p']-1].astype(int);y=d['X'][:,c['q']-1].astype(int) if c['kind']=='framework_pair' else features[c['feature']];ny=21 if c['kind']=='framework_pair' else 4
  pieces=[]
  for _,_,idx in (sg if c.get('conditioning')=='study_only' else groups):
   ix=idx[(x[idx]>0)&(y[idx]>0)]
   if len(ix):pieces.append((x[ix],y[ix]))
  n=sum(len(a) for a,b in pieces);observed=sum(len(a)*mi(pair_table(a,b,21,ny)) for a,b in pieces)/n;null=[]
  for _ in range(49):null.append(sum(len(a)*mi(pair_table(a,rng.permutation(b),21,ny)) for a,b in pieces)/n)
  results.append({'hypothesis':ci,'observed_mi_bits':observed,'null_mean_bits':float(np.mean(null)),'null_95pct_bits':float(np.quantile(null,.95)),'excess_over_null_mean':observed-float(np.mean(null)),'coarse_permutation_p':float((1+np.sum(np.asarray(null)>=observed))/50)})
 (HERE/'null_controls.json').write_text(json.dumps({'permutations':49,'seed':20261121,'results':results,'warning':'Discovery diagnostic only. Within study/tetrad shuffling preserves marginal counts but not real ancestry. Selected hypotheses, coarse resolution and no multiplicity correction: these are not confirmation p-values.'},indent=2)+'\n');print('Completed',len(results),'null controls')
if __name__=='__main__':main()
