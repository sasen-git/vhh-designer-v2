"""Record a literature-confirmed assembly exception found during outlier review."""
from common import *
flags=[{'instance':'pdb_00009g13-A','assembly_status':'known VHH-swapped dimer','source':'https://www.rcsb.org/structure/9G13','primary_publication':'https://www.nature.com/articles/s41467-025-58383-4','issue':'Single-chain contacts omit support from the partner VHH; not an ordinary isolated extended loop.','same_length_pair_result_affected':False}]
pd.DataFrame(flags).to_csv(R/'experimental_structure_flags.csv',index=False)
cal=pd.read_csv(R/'structure_calibration.csv');cal['known_swapped_assembly']=cal.instance.eq('pdb_00009g13-A');cal.to_csv(R/'structure_calibration.csv',index=False)
x=cal[~cal.known_swapped_assembly]
out={'all_selected_domains':len(cal),'known_swapped_domains':int(cal.known_swapped_assembly.sum()),'unflagged_domains':len(x),'unflagged_accuracy':x.correct_class.mean(),'unflagged_majority_baseline':x.observed_class.value_counts(normalize=True).max(),'unflagged_balanced_accuracy':x.groupby('observed_class').correct_class.mean().mean(),'unflagged_cdr3_rmsd_median':x.cdr3_rmsd.median(),'all_cdr3_rmsd_90th_percentile':cal.cdr3_rmsd.quantile(.9),'assembly_audit_complete':False,'interpretation':'9G13 is a confirmed exception identified by outlier review; remaining entries have not all had a full biological-assembly audit.'}
(R/'assembly_audit.json').write_text(json.dumps(out,indent=2));log(out)
