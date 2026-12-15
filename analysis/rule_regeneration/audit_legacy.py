"""Account for small historical replay differences without changing source data."""
import collections,json
from pathlib import Path
import numpy as np,pandas as pd
from regenerate import ROOT,HERE,AA,ENC,truncation

def main():
 result=collections.Counter();tokens=collections.Counter();files={};core=list(range(4,27))+list(range(118,126))
 for path in sorted((ROOT/'.cache/pattern_mining/input').glob('*.csv')):
  count=0
  for df in pd.read_csv(path,usecols=['cdr3']+[f'imgt_{p}' for p in core],dtype=str,keep_default_na=False,chunksize=100000):
   cells=df[[f'imgt_{p}' for p in core]].to_numpy(dtype=str);norm=np.char.strip(cells);filled=~np.isin(np.char.lower(norm),['','na','nan','none','-','x','*']);strict=np.isin(cells,list(AA));cdr=df.cdr3.to_numpy(dtype=str);valid=np.asarray([bool(s) and set(s)<=set(AA) for s in cdr]);old=valid&(filled[:,:23].sum(1)>=20)&(filled[:,23:].sum(1)>=6);new=valid&(strict[:,:23].sum(1)>=20)&(strict[:,23:].sum(1)>=6);diff=old&~new
   result['legacy_normalized_filter_rows']+=int(old.sum());result['canonical_filter_rows']+=int(new.sum());result['legacy_only_rows']+=int(diff.sum());result['canonical_only_rows']+=int(np.sum(new&~old));count+=int(diff.sum())
   vals,nums=np.unique(cells[diff][filled[diff]&~strict[diff]],return_counts=True);tokens.update({str(k):int(v) for k,v in zip(vals,nums)})
  files[path.name]=count;print(path.name,count,flush=True)
 (HERE/'legacy_filter_audit.json').write_text(json.dumps({'counts':dict(result),'noncanonical_nonempty_tokens_in_discrepant_rows':dict(tokens),'legacy_only_by_shard':files},indent=2)+'\n');print(result,flush=True)
if __name__=='__main__':main()
