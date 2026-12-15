"""Follow the seven-study three-way signal into finer scaffold contexts."""
import collections,json,math
import numpy as np
from regenerate import ROOT,HERE,FEATURES,AA,ENC
from deep_math import table,contrast
def main():
 mf=json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text());out={}
 for study in mf['known_studies']:
  with np.load(ROOT/'.cache/rule_regeneration/studies'/f'{study}.npz') as f:d={k:f[k] for k in ['X','features','hallmark']}
  keep=(d['hallmark']==b'FERG')&np.all(d['X'][:,[14,38,52,53,54]]>0,axis=1)&(d['features'][:,FEATURES.index('cdr1_len')]>0);x=d['X'][keep];f=d['features'][keep];charge=f[:,FEATURES.index('cdr1_charge')];length=f[:,FEATURES.index('cdr1_len')];neutral=(charge>=-1)&(charge<=1);binary=np.column_stack([x[:,14]==ENC['P'],x[:,38]==ENC['I'],neutral]).astype(np.uint8);motif=np.asarray([''.join(AA[c-1] for c in row) for row in x[:,52:55]]);contexts={'FR2 motif':motif,'FR2 motif + CDR1 length':np.char.add(np.char.add(motif,'|'),length.astype(int).astype(str))};out[study]={}
  for label,context in contexts.items():
   names,inv=np.unique(context,return_inverse=True);rows=[]
   for i,name in enumerate(names):
    ct=table(binary,[0,1,2],np.flatnonzero(inv==i))
    if ct.min()<10:continue
    theta,se=contrast(ct);rows.append({'context':name,'n':int(ct.sum()),'min_cell':int(ct.min()),'theta':theta,'se_proxy':se,'counts':ct.tolist()})
   if rows:
    weights=np.asarray([1/r['se_proxy']**2 for r in rows]);theta=float(np.average([r['theta'] for r in rows],weights=weights));se=float(1/np.sqrt(weights.sum()))
   else:theta=se=None
   out[study][label]={'eligible_strata':len(rows),'covered_n':sum(r['n'] for r in rows),'available_n':len(x),'weighted_theta':theta,'se_proxy':se,'strata':rows}
 (HERE/'higher_signal_followup.json').write_text(json.dumps({'signal':'IMGT15=P × IMGT39=I × CDR1 charge −1..1, within FERG. Charge KR−DE; histidine separate.','status':'Exploratory follow-up selected after expanded validation. Contexts chosen to test nearby scaffold and loop-length explanations. Conditional associations do not establish a causal adjustment set. Inverse-variance summaries assume a common contrast only as a descriptive summary.','by_study':out},indent=2)+'\n')
 print({s:{k:(v['eligible_strata'],round(v['weighted_theta'],3) if v['weighted_theta'] is not None else None) for k,v in by.items()} for s,by in out.items()},flush=True)
if __name__=='__main__':main()
