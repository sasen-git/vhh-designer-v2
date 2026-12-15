"""Apply unchanged descriptive rule criteria to the uncapped source groups."""
import collections,csv,json,pickle
from regenerate import ROOT,HERE,Counts
from compare_validate import metrics,effect,classify_rule
def main():
 old=json.loads((HERE/'study_validation.json').read_text());mf=json.loads((HERE/'expanded_study_manifest.json').read_text());counts={}
 for s in mf['studies']:
  with (ROOT/'.cache/rule_regeneration/studies'/f'{s}_counts.pkl').open('rb') as f:counts[s]=pickle.load(f)
 result=[]
 for r in old['rules']:
  by={s:effect(metrics(c,r)) for s,c in counts.items()};summary=classify_rule(r,by,old['heldout_labels_reused_from_previous_analysis']);result.append({**r,'capped_sample_tier':r['summary']['tier'],'summary':summary,'by_study':by})
 tiers=collections.Counter(r['summary']['tier'] for r in result if r['corrected_candidate']);out={**old,'sampling':mf['sampling'],'sample_n':{s:m['retained_groups'] for s,m in mf['studies'].items()},'corrected_candidate_tiers':dict(tiers),'rules':result,'status':'Expanded retrospective validation. Criteria unchanged after capped analysis. Sources contributed to candidate regeneration; not independent confirmation.'}
 (HERE/'study_validation_expanded.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 with (HERE/'study_validation_expanded.csv').open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['family','condition','position','AA','corrected_candidate','capped_tier','expanded_tier','eligible_studies','positive_studies','median_frequency','median_lift'])
  for r in result:
   s=r['summary'];w.writerow([r['family'],r['condition'],r['position'],r['suggested_aa'],r['corrected_candidate'],r['capped_sample_tier'],s['tier'],s['eligible_studies'],s['positive_studies'],s['median_frequency'],s['median_lift']])
 print('Expanded validation',dict(tiers),flush=True)
if __name__=='__main__':main()
