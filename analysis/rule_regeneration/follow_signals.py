"""Exploratory contextual follow-up of newly eligible, study-supported rules."""
import argparse,json,math
import numpy as np
from regenerate import ROOT,HERE,FEATURES,AA,ENC,family,truncation,corrected_complete,conditions
from compare_validate import effect

def mh(tables):
 a,b,c,d=np.asarray(tables,dtype=float).T;n=a+b+c+d
 numerator=np.sum(a*d/n);denominator=np.sum(b*c/n)
 return float(numerator/denominator) if denominator else None

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--expanded',action='store_true');args=parser.parse_args();suffix='_expanded' if args.expanded else ''
 validation=json.loads((HERE/('study_validation'+suffix+'.json')).read_text());manifest=json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text())
 candidates=[r for r in validation['rules'] if r['corrected_candidate'] and not r['historical_strict_candidate'] and r['summary']['tier']=='cross-study supported']
 if args.expanded:
  pieces=[]
  for study in manifest['known_studies']:
   with np.load(ROOT/'.cache/rule_regeneration/studies'/f'{study}.npz') as f:part={k:f[k] for k in f.files}
   part['study']=np.full(len(part['X']),study);pieces.append(part)
  d={k:np.concatenate([p[k] for p in pieces]) for k in pieces[0]};del pieces
 else:
  with np.load(ROOT/'.cache/pattern_mining/study_sample.npz') as f:d={k:f[k] for k in f.files}
 x=d['X'];f=d['features'];length=f[:,FEATURES.index('cdr3_len')].astype(int);charge=np.rint(f[:,FEATURES.index('cdr3_charge')]+f[:,FEATURES.index('cdr3_his_frac')]*length).astype(int);cys=f[:,FEATURES.index('cdr3_cys')].astype(int);fam=family(x,f[:,[i for i,k in enumerate(FEATURES) if k.endswith('_cys')]].sum(1));hall=d['hallmark'].astype(str);tokens=conditions(fam,hall,length,charge,cys,np.asarray([e.decode()[-1:] for e in d['cdr3_end']]));good=truncation(x);output=[]
 good=corrected_complete(x,length)
 for r in candidates:
  p=r['position_num']
  if r['rule_type']=='triplet':
   codes=[ENC[a] for a in r['suggested_aa']];target=np.all(x[:,117:120]==codes,axis=1);cond=d['cdr3_end'].astype(str)==r['condition'].split('cdr3_end=')[-1];allmask=good&(fam==r['family'])&np.all(x[:,117:120]>0,axis=1)
  else:
   aa=ENC[r['suggested_aa']];target=x[:,p-1]==aa;cond=np.any(tokens==r['condition'],axis=1);allmask=good&(fam==r['family'])&(x[:,p-1]>0)
  by={}
  for study in manifest['known_studies']:
   sub=allmask&(d['study']==study);tables=[];strata=[]
   for h in np.unique(hall[sub]):
    mask=sub&(hall==h);a=int(np.sum(mask&cond&target));b=int(np.sum(mask&cond&~target));c=int(np.sum(mask&~cond&target));e=int(np.sum(mask&~cond&~target))
    if a+b<50 or c+e<50:continue
    table=[a,b,c,e];tables.append(table);strata.append({'hallmark':h,'table':table,'odds_ratio_proxy':(a+.5)*(e+.5)/((b+.5)*(c+.5))})
   by[study]={'n_family':int(sub.sum()),'eligible_strata':len(tables),'covered_n':sum(sum(t) for t in tables),'mantel_haenszel_OR':mh(tables) if tables else None,'strata':strata}
  eligible=[v for v in by.values() if v['mantel_haenszel_OR'] is not None];pos=sum(v['mantel_haenszel_OR']>1 for v in eligible)
  output.append({**{k:r[k] for k in ['family','condition','position','suggested_aa','summary']},'by_study':by,'eligible_studies':len(eligible),'positive_adjusted_studies':pos,'interpretation':'Exploratory within-hallmark adjustment; controls these four scaffold residues only, not germline, donor, clone, J gene or study protocols.'})
 (HERE/('new_rule_followup'+suffix+'.json')).write_text(json.dumps({'status':'Follow-up chosen after observing rule validation; descriptive and retrospective. Within each study require >=50 condition and >=50 complement representatives per hallmark stratum.','results':output},indent=2)+'\n')
 for r in output:print(r['family'],r['condition'],r['position'],r['suggested_aa'],r['positive_adjusted_studies'],'/',r['eligible_studies'],{k:round(v['mantel_haenszel_OR'],3) if v['mantel_haenszel_OR'] is not None else None for k,v in r['by_study'].items()},flush=True)
if __name__=='__main__':main()
