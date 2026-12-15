"""Re-test the length effect at 52/55/57/66 in domains with NO extra disulfide at all."""
import sys,json
sys.path.insert(0,"/Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_support")
import numpy as np, pandas as pd
from controlled_common import DEST,nuisance,fixed_effect,clustered_slope,bh

dom=pd.read_parquet(DEST/'domains.parquet')
site=pd.read_parquet(DEST/'site_observations.parquet')
dom['cdr3_cys']=dom.cdr3.str.count('C')
keep=['instance','species','V_proxy','J_proxy','V_mismatches','J_mismatches',
      'n_extra_bonds','topology','cdr3_cys','cdr3_length','hallmark']
m=site.merge(dom[keep],on='instance',how='left',suffixes=('','_d'))
assert m.length.equals(m.cdr3_length), 'length mismatch'
print('rows',len(m),'domains',m.instance.nunique())

POS=['42','52','55','57','66']
OUT=['any_contact','partner_count','partner_fraction']
SUBSETS={
 'all (reproduce)':            lambda d: d.index==d.index,
 'no extra disulfide':         lambda d: d.n_extra_bonds==0,
 'no extra S-S & no CDR3 Cys': lambda d: (d.n_extra_bonds==0)&(d.cdr3_cys==0),
 'has extra disulfide':        lambda d: d.n_extra_bonds==1,
}
rows=[]
for sname,sel in SUBSETS.items():
    sub=m[sel(m)]
    for p in POS:
        g=sub[sub.position==p].copy()
        if g.empty: continue
        z=nuisance(g)
        x=g.length.to_numpy()/4
        for o in OUT:
            y=g[o].to_numpy(float)
            fit=fixed_effect(x,y,z,g.citation.to_numpy())
            raw=clustered_slope(x,y,g.citation.to_numpy())
            r=dict(subset=sname,position=p,outcome=o,n_domains=len(g),
                   raw_effect=raw['effect'],raw_p=raw['p'])
            r.update({k:fit.get(k) for k in
                ['estimable','effect','se','low','high','p','publication_groups',
                 'contributing_publications','residual_df','reason']})
            rows.append(r)
R=pd.DataFrame(rows)
# BH within each subset across the 15 tests, matching the original joint-correction style
R['q']=np.nan
for s,idx in R.groupby('subset').groups.items():
    pv=R.loc[idx,'p'].to_numpy(float)
    R.loc[idx,'q']=bh(pv)
pd.set_option('display.width',240)
for s in SUBSETS:
    d=R[R.subset==s]
    print('\n'+'='*96); print(s.upper())
    print(f"{'pos':>4} {'outcome':<17}{'n':>5}{'pubs':>6}{'contrib':>8}{'effect':>10}{'95% CI':>22}{'p':>10}{'q':>9}  est")
    for _,r in d.iterrows():
        ci=f"[{r.low:+.3f},{r.high:+.3f}]" if r.estimable else '—'
        eff=f"{r.effect:+.4f}" if r.estimable else '—'
        pp=f"{r.p:.3g}" if r.estimable else '—'
        qq=f"{r.q:.3g}" if r.estimable and np.isfinite(r.q) else '—'
        print(f"{r.position:>4} {r.outcome:<17}{r.n_domains:>5}{(r.publication_groups or 0):>6}"
              f"{(r.contributing_publications or 0):>8}{eff:>10}{ci:>22}{pp:>10}{qq:>9}  "
              f"{'yes' if r.estimable else (r.reason or 'no')}")
R.to_csv('/private/tmp/claude-501/-Users-sasenefrem/d91061b1-6c68-4625-b1d5-b7b161bc8022/scratchpad/a1_results.csv',index=False)
print('\nsubset domain counts:')
for s,sel in SUBSETS.items():
    sd=m[sel(m)]
    print(f'  {s:<30} domains={sd.instance.nunique():>4}  publications={sd.citation.nunique():>4}')
