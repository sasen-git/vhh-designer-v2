"""Audit the submitted disulfide sensitivity analyses; preserve the original search family.

Run with the project Python environment. Inputs are the existing controlled cohort
and the preserved source_snapshot. Outputs are a new, separate results directory.
This is a retrospective audit, not a preregistered analysis or independent cohort.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
from threadpoolctl import threadpool_limits
from controlled_common import DEST, RES, ancestry, nuisance, bh
from common import OUT

TARGET = RES / 'disulfide_followup'
TARGET.mkdir(exist_ok=True)
OUTCOMES = ['any_contact', 'partner_count', 'partner_fraction']
CHECKS = []


def check(name, condition, detail=None):
    CHECKS.append(dict(check=name, passed=bool(condition), detail=detail))
    if not condition:
        raise AssertionError(name + ': ' + str(detail))


def direct_fit(x, Y, z, groups):
    """Full dummy-variable OLS, independent of controlled_common.fixed_effect.

    The original estimator instead demeans and residualizes. Fit all three outcomes
    together. Use the same cluster correction and t degrees of freedom for comparison.
    """
    x, Y, z, groups = map(np.asarray, (x, Y, z, groups))
    _, inv, counts = np.unique(groups, return_inverse=True, return_counts=True)
    keep = (counts[inv] >= 2) & np.isfinite(x) & np.isfinite(Y).all(1) & np.isfinite(z).all(1)
    x, Y, z, groups = x[keep], Y[keep], z[keep], groups[keep]
    N = len(x)
    ugroup, inv, counts = np.unique(groups, return_inverse=True, return_counts=True)
    G = len(ugroup)
    base = dict(n_fit=N, publication_groups=G)
    if N < 20:
        return [base | dict(estimable=False, reason='too few repeated-publication rows') for _ in range(Y.shape[1])]
    X = np.column_stack([np.eye(G)[inv], z, x])
    u, s, vt = np.linalg.svd(X, full_matrices=False)
    rank = int((s > max(X.shape) * np.finfo(float).eps * s[0]).sum())
    pinv = (vt[:rank].T / s[:rank]) @ u[:, :rank].T
    weights = pinv[-1]
    contrast = np.zeros(X.shape[1]); contrast[-1] = 1
    estimable = np.linalg.norm(weights @ X - contrast) < 1e-6
    df = N - rank
    if not estimable or df < 8:
        return [base | dict(estimable=False, residual_df=df, reason='insufficient within-publication overlap') for _ in range(Y.shape[1])]
    effects = weights @ Y
    residuals = Y - X @ (pinv @ Y)
    scores = np.zeros((G, Y.shape[1]))
    np.add.at(scores, inv, weights[:, None] * residuals)
    se = np.sqrt(G / (G - 1) * (N - 1) / df * (scores * scores).sum(0))
    xd = x - np.bincount(inv, weights=x)[inv] / counts[inv]
    active = int((np.bincount(inv, weights=xd * xd) > 1e-6).sum())
    df_t = max(1, active - 1)
    crit = stats.t.ppf(.975, df_t)
    out = []
    for beta, err in zip(effects, se):
        p = float(2 * stats.t.sf(abs(beta / err), df_t)) if err > 1e-12 else (0. if abs(beta) > 1e-10 else 1.)
        out.append(base | dict(estimable=True, effect=float(beta), se=float(err),
                   low=float(beta-crit*err), high=float(beta+crit*err), p=p,
                   contributing_publications=active, residual_df=df))
    return out


def trends(d, raw):
    site = pd.read_parquet(DEST / 'site_observations.parquet')
    original = pd.read_csv(RES / 'position_trends.csv', dtype={'position': str})
    positions = original.position.unique()
    check('Original search contains 107 positions and 321 outcomes', len(positions)==107 and len(original)==321)
    cys = d.cdr3.str.count('C')
    masks = {'all': np.ones(len(d), bool), 'no_extra': (d.n_extra_bonds==0).to_numpy(),
             'no_extra_no_cdr3_cys': ((d.n_extra_bonds==0)&(cys==0)).to_numpy(),
             'no_extra_confirmed_canonical': ((d.n_extra_bonds==0)&d.canonical_bond&d.all_cys_sg_observed&~d.ambiguous_bonds).to_numpy(),
             'extra_only': (d.n_extra_bonds>0).to_numpy()}
    counts = {key: {'domains': int(mask.sum()), 'citation_groups': int(d.loc[mask,'citation'].nunique()),
                    'canonical_geometrically_observed':int(d.loc[mask,'canonical_bond'].sum()),
                    'all_cysteine_sulfurs_observed':int(d.loc[mask,'all_cys_sg_observed'].sum())}
              for key, mask in masks.items()}
    rows = []
    for pos in positions:
        g = site[site.position==pos]
        idx = g.row.to_numpy()
        check('Site/domain alignment '+pos, np.array_equal(d.iloc[idx].instance.to_numpy(), g.instance.to_numpy()))
        for name, mask in masks.items():
            take = mask[idx]; gg = g.loc[take]; ids = idx[take]
            df = d.iloc[ids].copy()
            for k,v in ancestry(raw[ids], exclude=[int(''.join(c for c in pos if c.isdigit()))]).items():
                df[k]=v
            fitted = direct_fit(gg.length.to_numpy()/4, gg[OUTCOMES].to_numpy(float), nuisance(df), df.citation.to_numpy())
            for outcome, fit in zip(OUTCOMES, fitted):
                rows.append(dict(subset=name, position=pos, outcome=outcome, n_domains=len(df)) | fit)
    t = pd.DataFrame(rows)
    for name, ix in t.groupby('subset').groups.items():
        t.loc[ix,'q_321_family'] = bh(t.loc[ix,'p'])
        t.loc[ix,'BY_q_321_family'] = np.minimum(1,t.loc[ix,'q_321_family'] * np.sum(1/np.arange(1,t.loc[ix,'p'].notna().sum()+1)))
    ix = t.index[t.subset.isin(['no_extra','no_extra_no_cdr3_cys'])]
    t.loc[ix,'q_joint_642_family'] = bh(t.loc[ix,'p'])
    t.loc[ix,'BY_q_joint_642_family'] = np.minimum(1,t.loc[ix,'q_joint_642_family'] * np.sum(1/np.arange(1,t.loc[ix,'p'].notna().sum()+1)))
    ix3=t.index[t.subset.isin(['no_extra','no_extra_no_cdr3_cys','no_extra_confirmed_canonical'])]
    t.loc[ix3,'q_joint_963_family']=bh(t.loc[ix3,'p'])
    t['q_321_supported'] = (t.effect>0)&(t.q_321_family<.05)&(t.contributing_publications>=8)
    t['q_joint_supported'] = (t.effect>0)&(t.q_joint_642_family<.05)&(t.contributing_publications>=8)
    same = t[t.subset=='all'].merge(original,on=['position','outcome'],validate='one_to_one')
    for col in ['effect','low','high','p']:
        delta = np.max(np.abs(same[col]-same['adjusted_'+col]))
        check('Independent full-design replication: '+col, delta<1e-8, float(delta))
    submitted = pd.read_csv(TARGET/'source_snapshot/a1b_results.csv', dtype={'position':str})
    submitted['subset'] = submitted.subset.map({'all (reproduce)':'all','no extra disulfide':'no_extra','no extra S-S & no CDR3 Cys':'no_extra_no_cdr3_cys'})
    paired = t.merge(submitted,on=['subset','position','outcome'],suffixes=('','_submitted'),validate='one_to_one')
    check('All 45 submitted targeted estimates reproduced',len(paired)==45 and np.max(abs(paired.effect-paired.effect_submitted))<1e-8)
    t.to_csv(TARGET/'length_contact_trends.csv',index=False)
    (TARGET/'cohort_counts.json').write_text(json.dumps(counts,indent=2)+'\n')
    print('Cohorts',counts,flush=True)
    print(t[(t.position.isin(['42','52','55','57','66']))&(t.subset.isin(['no_extra','no_extra_no_cdr3_cys']))][['subset','position','outcome','effect','q_321_family','q_joint_642_family','BY_q_joint_642_family']].to_string(index=False),flush=True)
    return t


def profiles(d, raw):
    P = pd.read_csv(TARGET/'source_snapshot/a2_profiles.csv')
    check('Profile IDs unique and complete', P.instance.nunique()==674 and len(P)==674 and set(P.instance)==set(d.instance))
    # Reconstruct each saved contact fraction from the underlying residue records.
    by_id = P.set_index('instance'); mismatches = []
    with (OUT/'experimental_structures.jsonl').open() as fh:
        for line in fh:
            record=json.loads(line); instance=record.get('instance')
            if instance not in by_id.index: continue
            L=record['cdr3_length']; bins=np.minimum(9,((np.arange(L)+.5)*10/L).astype(int))
            support=record['cdr3_residue_support']
            for name,tag in [('framework','fw'),('CDR2','c2'),('self_nonlocal','slf')]:
                values=np.array([np.inf if x[name] is None else x[name] for x in support])
                for k in range(10):
                    use=bins==k
                    expected=float((values[use]<=4.5).mean()) if use.any() else np.nan
                    actual=by_id.loc[instance,f'{tag}{k}']
                    if not np.isclose(actual,expected,equal_nan=True): mismatches.append((instance,tag,k))
    check('All 20,220 profile cells reproduce from residue distances',not mismatches,len(mismatches))
    P=P[P.grp.isin(['C55','canonical'])].copy()
    shared=set(P[P.grp=='C55'].citation)&set(P[P.grp=='canonical'].citation)
    lens=[L for L,g in P.groupby('L') if min((g.grp=='C55').sum(),(g.grp=='canonical').sum())>=3]
    cols=[f'{tag}{k}' for tag in ['fw','c2','slf'] for k in range(10)]
    records=[]; stratum_rows=[]; meta={'shared_publications_all':len(shared),'eligible_lengths':list(map(int,lens)), 'seed':2431,'bootstrap_replicates':6000}
    rng=np.random.default_rng(2431)
    for name, q in [('band_17_22',P[P.L.between(17,22)]),('exact_length_standardized',P[P.L.isin(lens)])]:
        q=q.copy(); pub, inv=np.unique(q.citation,return_inverse=True); G=len(pub)
        meta[name]={'C55':int((q.grp=='C55').sum()),'canonical':int((q.grp=='canonical').sum()),
                    'publications':G,'shared_publications':len(set(q[q.grp=='C55'].citation)&set(q[q.grp=='canonical'].citation))}
        # A shared publication gets the SAME bootstrap multiplicity in both groups.
        weights=rng.multinomial(G,np.full(G,1/G),size=6000)
        valid=np.ones(len(weights),bool); draws=np.zeros((len(weights),len(cols))); means=np.zeros((2,len(cols)))
        cluster_scores=np.zeros((G,len(cols)))
        strata=[q] if name=='band_17_22' else [q[q.L==L] for L in lens]
        for st in strata:
            vals=[]
            for gi,grp in enumerate(['C55','canonical']):
                sg=st[st.grp==grp]; v=sg[cols].to_numpy(float)
                check(f'Finite selected profiles {name} {int(st.L.iloc[0])} {grp}', np.isfinite(v).all())
                ids=pd.Index(pub).get_indexer(sg.citation)
                sums=np.zeros((G,len(cols))); np.add.at(sums,ids,v)
                n=np.bincount(ids,minlength=G); den=weights@n; valid &= den>0
                av=np.divide(weights@sums,den[:,None],out=np.full((len(weights),len(cols)),np.nan),where=den[:,None]>0)
                draws += (1 if gi==0 else -1)*av/len(strata)
                means[gi]+=v.mean(0)/len(strata);vals.append(v.mean(0))
                # Sandwich for a contrast of the 2 x length cell means. This keeps
                # the reference length weights fixed and needs no empty-cell draws.
                np.add.at(cluster_scores,ids,(1 if gi==0 else -1)*(v-v.mean(0))/(len(v)*len(strata)))
            if name=='exact_length_standardized':
                for j,col in enumerate(cols):
                    stratum_rows.append(dict(length=int(st.L.iloc[0]),profile=col,difference=vals[0][j]-vals[1][j],C55_n=int((st.grp=='C55').sum()),canonical_n=int((st.grp=='canonical').sum())))
        draws=draws[valid]
        meta[name]['valid_bootstrap_draws']=len(draws)
        check('At least 4000 valid joint cluster bootstrap draws '+name,len(draws)>=4000)
        effect=means[0]-means[1]; boot_lo,boot_hi=np.quantile(draws,[.025,.975],axis=0)
        # The bootstrap is a sensitivity check only: sparse exact-length cells are
        # absent in some resamples, so conditioning on complete draws changes it.
        correction=G/(G-1)*(len(q)-1)/(len(q)-2*len(strata))
        se=np.sqrt(correction*(cluster_scores**2).sum(0));crit=stats.t.ppf(.975,G-1)
        lo=effect-crit*se;hi=effect+crit*se
        p=np.ones(len(cols));nz=se>1e-12
        p[nz]=2*stats.t.sf(np.abs(effect[nz]/se[nz]),G-1)
        p[(~nz)&(np.abs(effect)>1e-10)]=0.
        for j,col in enumerate(cols):
            records.append(dict(analysis=name,profile=col,region={'fw':'framework','c2':'CDR2','slf':'intra_loop'}[col[:-1]],bin=(int(col[-1])+.5)/10,
                                C55_mean=means[0,j],canonical_mean=means[1,j],effect=effect[j],se=se[j],low=lo[j],high=hi[j],p=p[j],
                                bootstrap_low=boot_lo[j],bootstrap_high=boot_hi[j]))
    T=pd.DataFrame(records);T['q_joint_60_family']=bh(T.p)
    T.to_csv(TARGET/'profile_contrasts.csv',index=False)
    pd.DataFrame(stratum_rows).to_csv(TARGET/'profile_length_strata.csv',index=False)
    (TARGET/'profile_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    # Separately assess whether observational profile contrasts survive adjustment.
    # Clustering changes uncertainty; it does NOT adjust between-study mean differences.
    q=P[P.L.isin(lens)].copy(); lookup=d.reset_index().set_index('instance')['index'];idx=lookup.loc[q.instance].to_numpy();df=d.iloc[idx].copy()
    for k,v in ancestry(raw[idx],exclude=[55]).items():df[k]=v
    z=np.column_stack([nuisance(df),pd.get_dummies(q.L,dtype=float).to_numpy()])
    fit=direct_fit((q.grp=='C55').to_numpy(float),q[cols].to_numpy(float),z,df.citation.to_numpy())
    F=pd.DataFrame([dict(profile=c)|f for c,f in zip(cols,fit)])
    if 'p' in F:F['q_30_family']=bh(F.p)
    F.to_csv(TARGET/'profile_study_ancestry_adjusted.csv',index=False)
    print('Profile audit',json.dumps(meta),flush=True)
    print(T[(T.region=='CDR2')&T.bin.isin([.25,.35,.45])].to_string(index=False),flush=True)
    print('Adjusted profile fits:',F.estimable.value_counts().to_dict(),flush=True)
    return T


def main():
    d=pd.read_parquet(DEST/'domains.parquet');raw=np.load(DEST/'positions.npz')['raw']
    with threadpool_limits(limits=1):
        trends(d,raw);profiles(d,raw)
    (TARGET/'verification.json').write_text(json.dumps({'checks':CHECKS,'passed':sum(x['passed']for x in CHECKS)},indent=2)+'\n')
    print(f'{len(CHECKS)} audit checks passed.',flush=True)


if __name__=='__main__':main()
