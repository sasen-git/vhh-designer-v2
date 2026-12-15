"""Counts, study consistency and structural support for all locked hypotheses."""
import csv,json,math
from pathlib import Path
import numpy as np
from matrices import FW,context_groups,discretize
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent

def wilson(k,n):
 if not n:return None
 z=1.959963984540054;p=k/n;den=1+z*z/n;mid=(p+z*z/(2*n))/den;half=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
 return [mid-half,mid+half]

def main():
 m=json.loads((HERE/'data_manifest.json').read_text());v=json.loads((HERE/'validation_results.json').read_text())
 with np.load(ROOT/'.cache/pattern_mining/study_sample.npz') as f:d={k:f[k] for k in f.files}
 with np.load(HERE/'experimental_contacts.npz') as f:contacts={k:f[k] for k in f.files}
 features=discretize(d,m['features']);rows=[];summaries=[]
 for ci,c in enumerate(v['choices']):
  label=f"IMGT{c['p']}{m['aa_encoding'][c['a']-1]} × "+(f"IMGT{c['q']}{m['aa_encoding'][c['b']-1]}" if c['kind']=='framework_pair' else c['feature']+' bin '+str(c['b']))
  bx=d['X'][:,c['p']-1]==c['a'];valid=d['X'][:,c['p']-1]>0
  if c['kind']=='framework_pair':by=d['X'][:,c['q']-1]==c['b'];valid&=d['X'][:,c['q']-1]>0
  else:by=features[c['feature']]==c['b']
  counts=[]
  for study in m['known_studies']:
   smask=valid&(d['study']==study)
   for context in ['all','FERG']:
    idx=smask if context=='all' else smask&(d['hallmark']==b'FERG')
    k1=int(np.sum(idx&bx&by));n1=int(np.sum(idx&by));k0=int(np.sum(idx&bx&~by));n0=int(np.sum(idx&~by))
    row={'hypothesis':ci,'label':label,'study':study,'partition':'validation' if study in m['heldout_studies'] else 'discovery','context':context,'condition_true_support':k1,'condition_true_denominator':n1,'condition_false_support':k0,'condition_false_denominator':n0,'p_true':k1/n1 if n1 else None,'p_false':k0/n0 if n0 else None,'true_wilson95_proxy_units':wilson(k1,n1),'false_wilson95_proxy_units':wilson(k0,n0)};rows.append(row);counts.append(row)
  ors=[r['odds_ratio'] for r in c['by_study'].values()];sign=c['discovery']['odds_ratio']>1
  consistent=all(o is not None and (o>1)==sign for o in ors)
  structural={}
  if c['kind']=='framework_pair':
   i,j=FW.index(c['p']),FW.index(c['q']);structural={'framework_contact_fraction':float(contacts['contact_fraction_4p5A'][i,j]),'observed_structures':int(contacts['coverage'][i,j]),'sequence_separation':abs(c['p']-c['q'])}
  else:
   dist=contacts['cdr3_min_heavyatom_distance'][:,FW.index(c['p'])];good=np.isfinite(dist);structural={'cdr3_contact_fraction':float(np.mean(dist[good]<=4.5)) if good.any() else None,'observed_structures':int(good.sum()),'note':'CDR3 contact is not evidence of contact with CDR1 or CDR2.'}
  summaries.append({'hypothesis':ci,'label':label,'screen_pass':c['screen_pass'],'all_seven_studies_same_direction':consistent,'conditioning':c.get('conditioning','study_and_hallmark'),'odds_ratios':{s:r['odds_ratio'] for s,r in c['by_study'].items()},'validation_q_proxy_units':c['validation_bh_q_proxy_units'],'structure':structural,'counts':counts})
 with (HERE/'pattern_proportions.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 out={'patterns':summaries,'screen_pass_count':sum(x['screen_pass'] for x in summaries),'screen_pass_and_all_studies_consistent':sum(x['screen_pass'] and x['all_seven_studies_same_direction'] for x in summaries),'warnings':['Wilson intervals condition on the sampled proxy groups. They are not biological confidence intervals and omit lineage and study uncertainty.','All-context proportions are unadjusted; compare within FERG and the adjusted odds ratios.','Validation screen plus all-study consistency is descriptive and does not prove novelty, causality or folding benefit.']}
 (HERE/'evidence_summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('Screen passes',out['screen_pass_count'],'all-study consistent',out['screen_pass_and_all_studies_consistent'])
if __name__=='__main__':main()
