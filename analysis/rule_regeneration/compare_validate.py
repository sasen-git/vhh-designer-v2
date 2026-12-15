"""Compare matched rule arms and audit source-specific support (review only)."""
import collections,csv,json,math,pickle,sys
from pathlib import Path
import numpy as np
from regenerate import Counts,ARMS,AA,ENC,FEATURES,POSITIONS,VERNIER,family,truncation,corrected_complete
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]

def key(r):return (r['family'],r['condition'],r['position'],r['suggested_aa'])
def rule_map(rules):return {key(r):r for r in rules}
def metrics(c,r):
 fam=r['family'];cond=r['condition']
 if r['rule_type']=='triplet':
  lhs=cond.split('cdr3_end=')[-1];prefix=fam+'|';target=r['suggested_aa']
  # Precomputed indexes avoid rescanning the large sparse junction dictionary.
  if not hasattr(c,'junction_index'):
   c.junction_index=collections.defaultdict(collections.Counter);c.junction_baseline=collections.defaultdict(collections.Counter)
   for token,n in c.triplets.items():
    f,l,rhs=token.split('|');c.junction_index[(f,l)][rhs]+=n;c.junction_baseline[f][rhs]+=n
  row=c.junction_index[(fam,lhs)];base=c.junction_baseline[fam];n=sum(row.values());b=sum(base.values());k=row[target];bk=base[target]
 else:
  i=POSITIONS.index(r['position_num']);code=ENC[r['suggested_aa']];zero=np.zeros((len(POSITIONS),21),np.int64)
  row=c.rows.get(fam+'|'+cond,zero)[i];base=c.rows.get(fam+'|family='+fam,zero)[i]
  n=int(row[1:].sum());b=int(base[1:].sum());k=int(row[code]);bk=int(base[code])
 return {'n':n,'support':k,'frequency':k/n if n else None,'baseline_n':b,'baseline_support':bk,'baseline_frequency':bk/b if b else None,'lift':(k/n)/(bk/b) if n and bk and b else None}

def wilson(k,n):
 if not n:return None
 z=1.95996398454;p=k/n;den=1+z*z/n;center=(p+z*z/(2*n))/den;half=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
 return [center-half,center+half]

def effect(m):
 # Compare condition to its disjoint complement, not to an overlapping family total.
 a=m['support'];b=m['n']-a;c=m['baseline_support']-a;d=m['baseline_n']-m['n']-c
 assert min(a,b,c,d)>=0,(a,b,c,d)
 aa,bb,cc,dd=np.asarray([a,b,c,d],float)+.5
 logor=float(math.log(aa*dd/(bb*cc)));se=float(math.sqrt(1/aa+1/bb+1/cc+1/dd))
 return {**m,'complement_n':c+d,'complement_support':c,'frequency_interval_proxy':wilson(a,a+b),'odds_ratio':math.exp(logor),'log_odds_ratio':logor,'log_odds_se_proxy':se,'or_interval_proxy':[math.exp(logor-1.96*se),math.exp(logor+1.96*se)],'eligible':a+b>=100 and c+d>=100 and a>=20}

def classify_rule(r,by,held):
 eligible=[v for v in by.values() if v['eligible']];pos=sum(v['odds_ratio']>1 for v in eligible);neg=len(eligible)-pos;strong=sum(v['or_interval_proxy'][0]>1 for v in eligible)
 flags=[]
 if r['position_num'] in {42,49,50,52}:flags.append('family-defining site')
 if r['condition'].startswith('cdr3_cys=') and r['family'] in {'F_C2','F_C4','Y_C2','Y_C4'}:flags.append('family selected using total cysteine count')
 adequate=len(eligible)>=4
 replicated=adequate and pos/len(eligible)>=.8 and strong>=3 and all(by[s]['eligible'] and by[s]['odds_ratio']>1 for s in held)
 medfreq=float(np.median([v['frequency'] for v in eligible])) if eligible else None
 medlift=float(np.median([v['lift'] for v in eligible])) if eligible else None
 if replicated and medfreq>=.7 and medlift>=1.1:tier='cross-study supported' if not flags else 'definition-sensitive'
 elif neg>=2:tier='study-dependent'
 else:tier='limited or weak evidence'
 return {'tier':tier,'eligible_studies':len(eligible),'positive_studies':pos,'positive_interval_studies':strong,'median_frequency':medfreq,'median_lift':medlift,'flags':flags}

def main():
 with (ROOT/'.cache/rule_regeneration/combined.pkl').open('rb') as f:counts=pickle.load(f)
 bundles={a:json.loads((HERE/'bundles'/f'{a}_all_strict_support.json').read_text()) for a in ARMS};maps={a:rule_map(v) for a,v in bundles.items()}
 historical=json.loads((ROOT/'analysis/analysis_rules_v7.json').read_text());replay=json.loads((HERE/'bundles/legacy_full_vernier_legacy_triplet_threshold.json').read_text());hm=rule_map(historical);rm=rule_map(replay)
 historical_check={'historical':len(hm),'replay':len(rm),'shared':len(hm.keys()&rm.keys()),'historical_only':len(hm.keys()-rm.keys()),'replay_only':len(rm.keys()-hm.keys()),'field_mismatches':{f:sum(hm[k][f]!=rm[k][f] for k in hm.keys()&rm.keys() if f in hm[k] and f in rm[k]) for f in ['support','confidence','lift','n_valid_for_condition_at_position','n_total_for_condition']},'note':'Rule identities reproduce exactly. The original summary reports 272 more accepted records. An independent scan found identical acceptance under normalized legacy and canonical completeness filters, so this small historical snapshot discrepancy is unresolved. Counts are not claimed to be an exact reproduction; matched comparisons use identical current records.'}
 comparisons={}
 for name,a,b in [('CDR3_only','matched_old','matched_cdr3_corrected'),('full_pipeline','legacy_full','corrected_full')]:
  x,y=maps[a],maps[b];same=x.keys()&y.keys();changed=[]
  for k in sorted(x.keys()|y.keys()):
   r=x.get(k,y.get(k));before=metrics(counts[a],r);after=metrics(counts[b],r)
   changed.append({'family':r['family'],'condition':r['condition'],'position':r['position'],'position_num':r['position_num'],'suggested_aa':r['suggested_aa'],'rule_type':r['rule_type'],'status':'retained' if k in same else ('gained' if k in y else 'lost'),'before':before,'after':after,'frequency_delta':after['frequency']-before['frequency'] if after['frequency'] is not None and before['frequency'] is not None else None})
  comparisons[name]={'before':len(x),'after':len(y),'retained':len(same),'gained':len(y.keys()-x.keys()),'lost':len(x.keys()-y.keys()),'by_type':{t:{'before':sum(r['rule_type']==t for r in x.values()),'after':sum(r['rule_type']==t for r in y.values()),'retained':sum(y[k]['rule_type']==t for k in same)} for t in ['cdr_to_imgt','triplet']},'rules':changed}
  with (HERE/f'{name}_changes.csv').open('w',newline='') as f:
   w=csv.writer(f);w.writerow(['family','condition','position','AA','status','old_n','old_frequency','new_n','new_frequency','delta','old_lift','new_lift'])
   for r in changed:w.writerow([r['family'],r['condition'],r['position'],r['suggested_aa'],r['status'],r['before']['n'],r['before']['frequency'],r['after']['n'],r['after']['frequency'],r['frequency_delta'],r['before']['lift'],r['after']['lift']])
 print('Comparisons',historical_check,{k:{x:v[x] for x in ['before','after','gained','lost','retained']} for k,v in comparisons.items()},flush=True)
 mf=json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text())
 with np.load(ROOT/'.cache/pattern_mining/study_sample.npz') as f:d={k:f[k] for k in f.files}
 x=d['X'];features=d['features'];nl=features[:,FEATURES.index('cdr3_len')].astype(int);nq=np.rint(features[:,FEATURES.index('cdr3_charge')]+features[:,FEATURES.index('cdr3_his_frac')]*nl).astype(int);nc=features[:,FEATURES.index('cdr3_cys')].astype(int);fam=family(x,features[:,[j for j,s in enumerate(FEATURES) if s.endswith('_cys')]].sum(1));hall=d['hallmark'].astype(str);end=d['cdr3_end'].astype(str);good=truncation(x);by_study={};sample_n={}
 good=corrected_complete(x,nl)
 for study in mf['known_studies']:
  mask=good&(d['study']==study);c=Counts();c.add(x[mask],fam[mask],hall[mask],nl[mask],nq[mask],nc[mask],end[mask]);by_study[study]=c;sample_n[study]=int(mask.sum())
 print('Study counters complete',sample_n,flush=True)
 # Include disappeared historical candidates, evaluating their stated condition on corrected data.
 allrules={**maps['legacy_full'],**maps['corrected_full']};validation=[]
 for k,r in sorted(allrules.items()):
  by={s:effect(metrics(c,r)) for s,c in by_study.items()};summary=classify_rule(r,by,mf['heldout_studies']);validation.append({**{f:r[f] for f in ['family','condition','position','position_num','suggested_aa','rule_type']},'corrected_candidate':k in maps['corrected_full'],'historical_strict_candidate':k in maps['legacy_full'],'summary':summary,'by_study':by})
 summary=collections.Counter(v['summary']['tier'] for v in validation if v['corrected_candidate']);(HERE/'study_validation.json').write_text(json.dumps({'sampling':'One exact CDR3/tetrad/CDR1-length/CDR2-length proxy representative per study, capped at 50,000 before additional truncation filter. Biological lineages unknown.','status':'Retrospective source replication; all seven studies already contribute to full-dataset candidate regeneration. No independent confirmation or biological FDR claim.','heldout_labels_reused_from_previous_analysis':mf['heldout_studies'],'sample_n':sample_n,'corrected_candidate_tiers':dict(summary),'rules':validation},indent=2,allow_nan=False)+'\n')
 with (HERE/'study_validation.csv').open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['family','condition','position','AA','corrected_candidate','tier','eligible_studies','positive_studies','interval_positive_studies','median_frequency','median_lift','flags'])
  for r in validation:
   s=r['summary'];w.writerow([r['family'],r['condition'],r['position'],r['suggested_aa'],r['corrected_candidate'],s['tier'],s['eligible_studies'],s['positive_studies'],s['positive_interval_studies'],s['median_frequency'],s['median_lift'],'; '.join(s['flags'])])
 # Consensus is descriptive: never fabricate fixed .95 confidence or interpret it as compatibility.
 archetypes=[]
 for f in sorted(set(k.split('|')[0] for k in counts['corrected_full'].rows)):
  t=counts['corrected_full'].rows[f+'|family='+f];positions={}
  for i,p in enumerate(POSITIONS):
   valid=int(t[i,1:].sum());aa=int(np.argmax(t[i,1:])+1);support=int(t[i,aa]);positions[f'IMGT{p}']={'consensus':AA[aa-1],'support':support,'n_valid':valid,'frequency':support/valid if valid else None,'counts':{a:int(t[i,j+1]) for j,a in enumerate(AA) if t[i,j+1]}}
  archetypes.append({'family':f,'count':int(t[0].sum()),'positions':positions,'interpretation':'Marginal consensus, not a demonstrated co-occurring scaffold or folding estimate.'})
 (HERE/'bundles/corrected_family_archetypes.json').write_text(json.dumps(archetypes,indent=2)+'\n')
 (HERE/'comparison.json').write_text(json.dumps({'historical_replay':historical_check,'comparisons':comparisons,'study_summary':dict(summary)},indent=2,allow_nan=False)+'\n');print('VALIDATION COMPLETE',dict(summary),flush=True)
if __name__=='__main__':main()
