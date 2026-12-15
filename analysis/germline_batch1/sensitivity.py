"""Audit-triggered sensitivities; do not replace or rerank the primary test family."""
from common import *
import run

seq=pd.read_parquet(D/'sequences.parquet');near=seq[seq.near_keep].copy()
near['study_block']=near.study
strict=near[near.strict_provider.fillna(False)].copy()
f=np.load(ROOT/'data_library/derived/cdr3-prediction-v1/features.npz')
masked={}
for p in SITES:
    masked[p]=ancestry(f['raw_positions'][near.sample_index.to_numpy()],exclude=[p])
    print('Single-site ancestry mask',p,flush=True)

for p,a,b in CONTRASTS:
    # Same eligible provider cohort under two different ancestry controls.
    run.test(strict,'cdr3_length',p,a,b,'provider_cohort_masked',details=True)
    # Conservative agreement subset: unique masked protein candidate agrees with
    # species-matching original nucleotide primary V call. Still inferred, not a genotype.
    agree=strict[strict.provider_in_masked_set & strict.V_ties.eq(1) & strict.V_coverage.eq(1)]
    run.test(agree,'cdr3_length',p,a,b,'provider_agreement',details=True)
    close=near[near.V_coverage.eq(1)&near.V_mismatches.le(5)]
    run.test(close,'cdr3_length',p,a,b,'close_reference',details=True)
    dd=near.copy()
    for c in masked[p]:dd[c]=masked[p][c].to_numpy()
    run.test(dd,'cdr3_length',p,a,b,'single_site_mask',details=True)
    # Exact common-overlap rows let us compare inference controls on identical inputs.
    q=strict[strict[f'aa{p}'].isin([a,b])].copy()
    def overlapping(frame,cols):
        x=frame[f'aa{p}'].eq(a).to_numpy();ix=codes(frame,cols);n=np.bincount(ix);s=np.bincount(ix,weights=x);return ((s>0)&(s<n))[ix]
    # Iterate intersection to stability, since dropping rows can erase overlap.
    while len(q):
        keep=overlapping(q,['study_block','V','J','species'])&overlapping(q,['study_block','V_call','J_call','species'])
        if keep.all():break
        q=q[keep]
    run.test(q,'cdr3_length',p,a,b,'common_overlap_masked',details=True)
    run.test(q,'cdr3_length',p,a,b,'provider_common_overlap',details=True)

dump(R/'audit_sensitivity.json',run.ALL)
pd.DataFrame([{k:v for k,v in r.items() if not isinstance(v,dict)} for r in run.ALL]).to_csv(R/'audit_sensitivity.csv',index=False)
dump(R/'audit_sensitivity_per_study.json',run.STUDY)
dump(R/'audit_sensitivity_leave_one_out.json',run.LOO)
print(pd.DataFrame(run.ALL).pivot(index='contrast',columns='stage',values='effect').round(3).to_string())
