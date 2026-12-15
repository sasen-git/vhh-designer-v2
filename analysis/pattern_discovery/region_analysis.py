"""Continuous regional associations, with length and study/hallmark controls."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from matrices import FW,context_groups
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent
REGIONS=['fr1','cdr1','fr2','cdr2','fr3','cdr3','fr4']

def corr(x,y):
 if len(x)<20 or np.std(x)<1e-8 or np.std(y)<1e-8:return None
 return float(np.corrcoef(x,y)[0,1])

def residual(x,length):
 # No whole-protein charge is a covariate: it contains the response itself.
 return x-np.column_stack([np.ones(len(x)),length])@np.linalg.lstsq(np.column_stack([np.ones(len(x)),length]),x,rcond=None)[0]

def main():
 m=json.loads((HERE/'data_manifest.json').read_text())
 with np.load(ROOT/'.cache/pattern_mining/study_sample.npz') as f:d={k:f[k] for k in f.files}
 features=m['features'];rows=[];frequency=[]
 for study in m['known_studies']:
  mask=d['study']==study;groups=context_groups(d,mask)
  for _,h,idx in groups:
   for p in FW:
    counts=np.bincount(d['X'][idx,p-1],minlength=21);n=int(counts[1:].sum());prob=counts[1:]/max(1,n)
    ent=float(-np.sum(prob[prob>0]*np.log2(prob[prob>0])))
    for aa,count in zip(m['aa_encoding'],counts[1:]):
     if count:frequency.append({'study':study,'hallmark':h,'position':p,'aa':aa,'count':int(count),'valid_n':n,'frequency':float(count/max(1,n)),'entropy_bits':ent})
  for kind in ['charge','hydrophobic_frac']:
   for i,r in enumerate(REGIONS):
    for s in REGIONS[i+1:]:
     x=d['features'][:,features.index(r+'_'+kind)];y=d['features'][:,features.index(s+'_'+kind)]
     lengths=d['features'][:,[features.index(r+'_len'),features.index(s+'_len')]]
     rx=[];ry=[];ranks_x=[];ranks_y=[]
     for _,_,idx in groups:
      rx.extend(residual(x[idx],lengths[idx]));ry.extend(residual(y[idx],lengths[idx]))
      ranks_x.extend(rankdata(x[idx])/len(idx)-.5);ranks_y.extend(rankdata(y[idx])/len(idx)-.5)
     rows.append({'study':study,'partition':'validation' if study in m['heldout_studies'] else 'discovery','feature':kind,'region_a':r,'region_b':s,'n':int(mask.sum()),'conditional_n':len(rx),'raw_spearman':corr(rankdata(x[mask]),rankdata(y[mask])),'hallmark_rank_correlation':corr(ranks_x,ranks_y),'hallmark_and_lengths_residual_correlation':corr(rx,ry)})
 for file,data in [('regional_associations.csv',rows),('position_frequencies.csv',frequency)]:
  with (HERE/file).open('w') as f:w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
 # All 42 predeclared regional combinations are descriptive; no selection on validation.
 report=[]
 for kind in ['charge','hydrophobic_frac']:
  for i,r in enumerate(REGIONS):
   for s in REGIONS[i+1:]:
    match=[x for x in rows if x['feature']==kind and x['region_a']==r and x['region_b']==s]
    vals={x['study']:x['hallmark_and_lengths_residual_correlation'] for x in match}
    usable=[v for v in vals.values() if v is not None]
    report.append({'feature':kind,'region_a':r,'region_b':s,'adjusted_by_study':vals,'same_sign_all_studies':len(usable)==len(m['known_studies']) and (all(v>0 for v in usable) or all(v<0 for v in usable))})
 (HERE/'regional_summary.json').write_text(json.dumps({'associations':report,'warning':'Descriptive rank/Pearson associations; no inference of charge compensation or folding. Length adjustment is linear and within hallmark/study. Study-level effect replication is more informative than row-level p-values.'},indent=2)+'\n')
 print('Frequency rows',len(frequency),'regional comparisons',len(rows))
if __name__=='__main__':main()
