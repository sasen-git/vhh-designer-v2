"""Independent Biopython metric check, paired statistics, homology sensitivity."""
import csv, hashlib, json
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser, Superimposer
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from scipy.stats import spearmanr
HERE=Path(__file__).resolve().parent

def main():
 cases=json.loads((HERE/'cases.json').read_text())['cases']; bycase={x['pdb_id']:x for x in cases}
 results={}; sources={}
 for model in ['nbb2','igfold']:
  paths=[HERE/'runs'/f'2026-11-21-{model}{suffix}'/'results.json' for suffix in ['', '-fusions']]
  records=[r for p in paths for r in json.loads(p.read_text())['cases']]
  assert len(records)==33 and len({r['pdb_id'] for r in records})==33
  results[model]={r['pdb_id']:r for r in records};sources[model]=[{'path':str(p.relative_to(HERE)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in paths]
 parser=PDBParser(QUIET=True);cifparser=MMCIFParser(QUIET=True,auth_chains=True,auth_residues=False)
 rows=[];max_error=0
 for case in cases:
  cid=case['pdb_id']; domain=case['domain_sequence'];labels=case['imgt_labels'];offset=case['sequence'].index(domain)
  reference=cifparser.get_structure(cid,str(HERE/'references'/f'{cid}.cif'))[0][case['auth_chain']]
  ref={r.id[1]-1-offset:r for r in reference if r.id[0]==' ' and 'CA' in r and 0<=r.id[1]-1-offset<len(domain)}
  assert all(seq1(r.resname)==domain[i] for i,r in ref.items())
  base=[int(''.join(c for c in label if c.isdigit())) for label in labels]
  framework=[i for i in ref if base[i]<=26 or 39<=base[i]<=55 or 66<=base[i]<=104 or base[i]>=118]
  cdr3=[i for i in ref if 105<=base[i]<=117]
  for model in results:
   rec=results[model][cid];folder=HERE/'runs'/f"2026-11-21-{model}{'-fusions' if cid in ['7OMT','7RG7'] else ''}"/cid
   for stage in ['unrefined','refined']:
    pred=list(parser.get_structure('p',str(folder/f'{stage}.pdb'))[0]['H'])
    assert ''.join(seq1(r.resname) for r in pred)==domain
    fit=Superimposer();fit.set_atoms([ref[i]['CA'] for i in framework],[pred[i]['CA'] for i in framework]);rotation,translation=fit.rotran
    actual=float(np.sqrt(np.mean([np.sum((pred[i]['CA'].coord@rotation+translation-ref[i]['CA'].coord)**2) for i in cdr3])))
    stored=rec[stage]['cdr3']['ca_rmsd_angstrom_after_framework_fit'];max_error=max(max_error,abs(actual-stored));assert abs(actual-stored)<1e-5,(cid,model,actual,stored)
    fit.set_atoms([ref[i]['CA'] for i in cdr3],[pred[i]['CA'] for i in cdr3])
    rec[stage]['cdr3']['ca_rmsd_angstrom_after_loop_fit']=float(fit.rms)
   rows.append({'pdb_id':cid,'chain':case['auth_chain'],'model':model,'cdr3_length':case['cdr3_length'],'status':rec['status'],'cdr3_unrefined_A':rec['unrefined']['cdr3']['ca_rmsd_angstrom_after_framework_fit'],'cdr3_refined_A':rec['refined']['cdr3']['ca_rmsd_angstrom_after_framework_fit'],'cdr3_loop_fit_A':rec['unrefined']['cdr3']['ca_rmsd_angstrom_after_loop_fit'],'framework_unrefined_A':rec['unrefined']['framework']['ca_rmsd_angstrom_after_framework_fit'],'inference_s':rec['inference_seconds'],'refinement_s':rec['refinement_seconds'],'model_cdr3_error_estimate_A':rec['cdr3_model_error_estimate_angstrom']})
 ids=sorted(bycase);aligner=PairwiseAligner(mode='global',match_score=1,mismatch_score=0,open_gap_score=-.5,extend_gap_score=-.1)
 identity=np.eye(len(ids))
 for i,a in enumerate(ids):
  for j in range(i):
   aln=aligner.align(bycase[a]['domain_sequence'],bycase[ids[j]]['domain_sequence'])[0]
   identity[i,j]=identity[j,i]=sum(x==y and x!='-' for x,y in zip(aln[0],aln[1]))/len(aln[0])
 def clusters(threshold):
  groups=[];seen=set()
  for i in range(len(ids)):
   if i in seen:continue
   todo=[i];g=[];seen.add(i)
   while todo:
    k=todo.pop();g.append(ids[k])
    for j in range(len(ids)):
     if j not in seen and identity[k,j]>=threshold:seen.add(j);todo.append(j)
   groups.append(sorted(g))
  return groups
 summary={'n':len(ids),'input_manifests':sources,'independent_validation_max_absolute_difference_A':max_error,'all_cdr3_coordinates_observed':True,'models':{},'paired':{},'clusters':{str(t):clusters(t) for t in [.8,.9,1.]}}
 for model in results:
  r=[results[model][cid] for cid in ids];stats={}
  for stage in ['unrefined','refined']:
   vals=np.array([x[stage]['cdr3']['ca_rmsd_angstrom_after_framework_fit'] for x in r]);stats[stage]={'cdr3_median_A':float(np.median(vals)),'cdr3_mean_A':float(vals.mean()),'cdr3_at_most_2A':int(sum(vals<=2)),'cdr3_at_most_4A':int(sum(vals<=4)),'framework_median_A':float(np.median([x[stage]['framework']['ca_rmsd_angstrom_after_framework_fit'] for x in r])),'cdr3_loop_fit_median_A':float(np.median([x[stage]['cdr3']['ca_rmsd_angstrom_after_loop_fit'] for x in r]))}
  vals=np.array([x['unrefined']['cdr3']['ca_rmsd_angstrom_after_framework_fit'] for x in r]);conf=np.array([x['cdr3_model_error_estimate_angstrom'] for x in r]);rho=spearmanr(conf,vals)
  stats.update({'inference_median_s':float(np.median([x['inference_seconds'] for x in r])),'refinement_median_s':float(np.median([x['refinement_seconds'] for x in r])),'peak_rss_mib':max(x['peak_rss_mib'] for x in r),'status_counts':{status:sum(x['status']==status for x in r) for status in set(x['status'] for x in r)},'error_estimate_spearman_rho_descriptive':float(rho.statistic)})
  summary['models'][model]=stats
 for stage in ['unrefined','refined']:
  delta={cid:results['nbb2'][cid][stage]['cdr3']['ca_rmsd_angstrom_after_framework_fit']-results['igfold'][cid][stage]['cdr3']['ca_rmsd_angstrom_after_framework_fit'] for cid in ids}
  paired={'definition':'NBB2 minus IgFold; negative favors NBB2','median_difference_A':float(np.median(list(delta.values()))),'mean_difference_A':float(np.mean(list(delta.values()))),'nbb2_lower_cases':sum(x<0 for x in delta.values()),'igfold_lower_cases':sum(x>0 for x in delta.values()),'cluster_sensitivity':{}}
  for threshold in [.8,.9,1.]:
   means=np.array([np.mean([delta[cid] for cid in group]) for group in summary['clusters'][str(threshold)]])
   rng=np.random.default_rng(42);boot=means[rng.integers(0,len(means),size=(10000,len(means)))].mean(1)
   paired['cluster_sensitivity'][str(threshold)]={'clusters':len(means),'equal_cluster_weight_mean_difference_A':float(means.mean()),'bootstrap_95_percent_interval_A':list(np.quantile(boot,[.025,.975]))}
  summary['paired'][stage]=paired
 with (HERE/'paired_metrics.csv').open('w') as f:
  writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
 (HERE/'results_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
 (HERE/'per_case_results.json').write_text(json.dumps(results,indent=2)+'\n')
 print(json.dumps({k:v for k,v in summary.items() if k in ['n','models','paired','independent_validation_max_absolute_difference_A']},indent=2))
 if __import__('importlib').util.find_spec('matplotlib'):
  import matplotlib;matplotlib.use('Agg')
  import matplotlib.pyplot as plt
  fig,axes=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
  x=np.array([results['nbb2'][c]['unrefined']['cdr3']['ca_rmsd_angstrom_after_framework_fit'] for c in ids]);y=np.array([results['igfold'][c]['unrefined']['cdr3']['ca_rmsd_angstrom_after_framework_fit'] for c in ids]);lengths=[bycase[c]['cdr3_length'] for c in ids]
  limit=max(x.max(),y.max())*1.08;axes[0].plot([0,limit],[0,limit],color='.6',linestyle='--',linewidth=1);sc=axes[0].scatter(x,y,c=lengths,cmap='viridis',s=45,edgecolors='white',linewidths=.5);axes[0].set(xlabel='NanoBodyBuilder2 CDR3 RMSD (Å)',ylabel='IgFold CDR3 RMSD (Å)',title='Same 33 domains · framework-aligned Cα',xlim=(0,limit),ylim=(0,limit));fig.colorbar(sc,ax=axes[0],label='CDR3 length (residues)')
  order=np.argsort(x-y);axes[1].barh(range(33),(x-y)[order],color=['#2867a7' if d<0 else '#b85242' for d in (x-y)[order]]);axes[1].set_yticks(range(33),[ids[i] for i in order],fontsize=6);axes[1].axvline(0,color='.3',linewidth=1);axes[1].set(xlabel='NBB2 − IgFold RMSD (Å)',title='Paired errors · lower favors NBB2');fig.savefig(HERE/'cdr3_comparison.svg');fig.savefig(HERE/'cdr3_comparison.png',dpi=180);plt.close(fig)

if __name__=='__main__':main()
