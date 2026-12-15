"""Re-test 42/52/55/57/66 length effects in disulfide-free domains, with per-position ancestry masking."""
import sys
sys.path.insert(0,"/Users/sasenefrem/Documents/ChatGPT/VHH Designer/analysis/cdr3_support")
import numpy as np, pandas as pd
from controlled_common import DEST,nuisance,fixed_effect,clustered_slope,bh,ancestry
from controlled_contacts import position_key

d=pd.read_parquet(DEST/'domains.parquet')
raw=np.load(DEST/'positions.npz')['raw']
site=pd.read_parquet(DEST/'site_observations.parquet')
d['cdr3_cys']=d.cdr3.str.count('C')

POS=['42','52','55','57','66']; OUTC=['any_contact','partner_count','partner_fraction']
SUB={'all (reproduce)':None,'no extra disulfide':0,'no extra S-S & no CDR3 Cys':'strict'}
rows=[]
for sname,mode in SUB.items():
    for pos in POS:
        g=site[site.position==pos]
        idx=g.row.to_numpy()
        df=d.iloc[idx].copy()
        if mode==0: m=(df.n_extra_bonds==0).to_numpy()
        elif mode=='strict': m=((df.n_extra_bonds==0)&(df.cdr3_cys==0)).to_numpy()
        else: m=np.ones(len(df),bool)
        gg=g[m]; idx2=idx[m]; df2=d.iloc[idx2].copy()
        a=ancestry(raw[idx2],exclude=[position_key(pos)[0]])
        for k,v in a.items(): df2[k]=v
        z=nuisance(df2); x=gg.length.to_numpy()/4
        for o in OUTC:
            y=gg[o].to_numpy(float)
            fit=fixed_effect(x,y,z,df2.citation.to_numpy())
            r=dict(subset=sname,position=pos,outcome=o,n=len(gg))
            r.update({k:fit.get(k) for k in ['estimable','effect','low','high','p',
                      'publication_groups','contributing_publications']})
            rows.append(r)
R=pd.DataFrame(rows)
for s,ix in R.groupby('subset').groups.items(): R.loc[ix,'q']=bh(R.loc[ix,'p'].to_numpy(float))
pub={('52','any_contact'):0.19212457532221627,('55','partner_count'):0.4705413799613543,
     ('57','any_contact'):0.28797640559142473,('57','partner_count'):0.7484682030608657,
     ('57','partner_fraction'):0.03292334527853452,('66','any_contact'):0.21324606510226582,
     ('66','partner_count'):0.6590567025647448}
print('REPLICATION CHECK (all-cohort vs published position_summary.json)')
bad=0
for _,r in R[R.subset=='all (reproduce)'].iterrows():
    k=(r.position,r.outcome)
    if k in pub:
        ok=abs(r.effect-pub[k])<1e-9; bad+= (not ok)
        print(f'  {k[0]:>3} {k[1]:<17} mine={r.effect:.10f} pub={pub[k]:.10f} {"MATCH" if ok else "DIFFER"}')
print('  -> all reproduce exactly' if not bad else f'  -> {bad} mismatches')
for s in SUB:
    dd=R[R.subset==s]
    print('\n'+'='*94); print(s.upper(),f"(n={dd.n.iloc[0]} site observations)")
    print(f"{'pos':>4} {'outcome':<17}{'effect':>10}{'95% CI':>22}{'p':>11}{'q/15':>9}{'contrib':>9}")
    for _,r in dd.iterrows():
        if not r.estimable:
            print(f"{r.position:>4} {r.outcome:<17}{'not estimable':>10}"); continue
        print(f"{r.position:>4} {r.outcome:<17}{r.effect:>+10.4f}  [{r.low:+.3f},{r.high:+.3f}]"
              f"{r.p:>11.3g}{r.q:>9.3g}{int(r.contributing_publications):>9}")
R.to_csv('/private/tmp/claude-501/-Users-sasenefrem/d91061b1-6c68-4625-b1d5-b7b161bc8022/scratchpad/a1b_results.csv',index=False)
