"""Describe within-length-bin concentration at IMGT 55/57/66.

Primary ranking requires >=100 observations and >=5 studies in every one of
the 18 length-bin/site cells, before inspecting the ranking. Equal cell weight
and equal study weight within cells prevent the largest mid-length bin or study
from dominating. This is descriptive, not an adjusted biological association.
"""
import json
import numpy as np
import pandas as pd
from scipy.special import xlogy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import tetrad_site_identity as base

R=base.R/'concentration';R.mkdir(exist_ok=True)
f=pd.read_csv(base.R/'tetrad_length_amino_acids.csv.gz')
f=f[f.bin_index>=0]
rows=[]
for (cohort,t,pos,bi),d in f.groupby(['cohort','tetrad','position','bin_index']):
    rec=dict(cohort=cohort,tetrad=t,position=pos,bin_index=bi,n=int(d.denominator.iloc[0]),studies=int(d.studies.iloc[0]))
    for label,col in [('balanced','equal_study_frequency'),('pooled','frequency')]:
        p=d[col].to_numpy();h=-xlogy(p,p).sum()/np.log(2)
        rec.update({label+'_entropy':h,label+'_dominance':p.max(),label+'_mode':d.iloc[int(p.argmax())].aa})
    rows.append(rec)
cells=pd.DataFrame(rows);cells.to_csv(R/'all_cell_concentration.csv.gz',index=False)
rank=cells.groupby(['cohort','tetrad']).agg(cells=('n','size'),min_n=('n','min'),min_studies=('studies','min'),
    entropy_bits=('balanced_entropy','mean'),mean_dominant_frequency=('balanced_dominance','mean'),
    pooled_entropy_bits=('pooled_entropy','mean'),pooled_mean_dominant_frequency=('pooled_dominance','mean')).reset_index()
rank['effective_aa_diversity']=2**rank.entropy_bits
rank['primary_eligible']=(rank.cells==18)&(rank.min_n>=100)&(rank.min_studies>=5)
rank['exploratory_eligible']=(rank.cells==18)&(rank.min_n>=20)&(rank.min_studies>=3)
rank.to_csv(R/'all_tetrad_concentration.csv',index=False)
primary=rank[(rank.cohort=='repertoire')&rank.primary_eligible].sort_values('entropy_bits').copy()
names=primary.tetrad.tolist();assert len(names)==6
studies=pd.read_csv(base.R/'tetrad_amino_acids_by_study.csv.gz')
studies=studies[(studies.cohort=='repertoire')&(studies.tetrad.isin(names))&(studies.bin_index>=0)]
groups=sorted(studies.study.unique());G=len(groups)
tensor=np.zeros((len(names),18,G,20));den=np.zeros((len(names),18,G),int)
ti={v:k for k,v in enumerate(names)};gi={v:k for k,v in enumerate(groups)}
for r in studies.itertuples():
    i=ti[r.tetrad];j=base.SITES.index(r.position)*6+r.bin_index;g=gi[r.study];a=base.AA.index(r.aa)
    tensor[i,j,g,a]=r.frequency;den[i,j,g]=r.denominator
present=den>0
assert np.allclose(tensor.sum(3),present.astype(float))

def calculate(w,available):
    denom=np.einsum('bg,tcg->btc',w,available)
    prob=np.einsum('bg,tcga->btca',w,tensor*available[:,:,:,None])/np.maximum(denom[:,:,:,None],1)
    entropy=-xlogy(prob,prob).sum(3)/np.log(2)
    modal=prob.max(3)
    entropy[denom==0]=np.nan;modal[denom==0]=np.nan
    return entropy,modal,prob

entropy,modal,probs=calculate(np.ones((1,G)),present)
assert np.allclose(primary.entropy_bits,entropy[0].mean(1))
assert np.allclose(primary.mean_dominant_frequency,modal[0].mean(1))
rng=np.random.default_rng(20261124);draws=rng.multinomial(G,np.full(G,1/G),size=6000)
be,bm,_=calculate(draws,present);be=be.mean(2);bm=bm.mean(2)
good=np.isfinite(be).all(1)&np.isfinite(bm).all(1);be=be[good];bm=bm[good]
primary['entropy_low'],primary['entropy_high']=np.quantile(be,[.025,.975],axis=0)
primary['dominance_low'],primary['dominance_high']=np.quantile(bm,[.025,.975],axis=0)
primary['bootstrap_lowest_entropy_fraction']=[np.mean(be.argmin(1)==i)for i in range(len(names))]
primary['bootstrap_highest_dominance_fraction']=[np.mean(bm.argmax(1)==i)for i in range(len(names))]
primary.to_csv(R/'supported_tetrad_ranking.csv',index=False)
perpos=[]
for i,t in enumerate(names):
    for j,pos in enumerate(base.SITES):
        pp=probs[0,i,j*6:(j+1)*6];h=entropy[0,i,j*6:(j+1)*6];mi=-xlogy(pp.mean(0),pp.mean(0)).sum()/np.log(2)-h.mean()
        perpos.append(dict(tetrad=t,position=pos,entropy_bits=h.mean(),effective_aa_diversity=2**h.mean(),
            mean_dominant_frequency=modal[0,i,j*6:(j+1)*6].mean(),between_bin_information_bits=mi,
            modal_sequence=' / '.join(base.AA[k]for k in pp.argmax(1)),
            min_dominant_frequency=pp.max(1).min(),max_dominant_frequency=pp.max(1).max()))
perpos=pd.DataFrame(perpos);perpos.to_csv(R/'supported_tetrad_by_position.csv',index=False)
sensitivity=[]
for label,available in [('exclude_cevica',present&(np.array(groups)!=base.SYNTHETIC)[None,None,:]),
                        ('study_cell_n_at_least_5',den>=5),('study_cell_n_at_least_20',den>=20)]:
    ee,mm,_=calculate(np.ones((1,G)),available)
    for i,t in enumerate(names):sensitivity.append(dict(tetrad=t,sensitivity=label,
        entropy_bits=ee[0,i].mean(),mean_dominant_frequency=mm[0,i].mean(),min_studies_per_cell=available[i].sum(1).min()))
pd.DataFrame(sensitivity).to_csv(R/'concentration_sensitivity.csv',index=False)
delta=be[:,ti['FERA']]-be[:,ti['FERG']]
meta={'definition':'Shannon entropy of the study-balanced AA distribution per bin/site; average equally over 18 cells. Lower is more concentrated.',
      'eligibility':'>=100 observations and >=5 studies in every one of 6 length bins x 3 target sites.',
      'primary_tetrads':names,'bootstrap_draws':6000,'complete_bootstrap_draws':int(good.sum()),
      'resampling':'Shared programme resampling across all tetrads/sites/bins; frequency estimates recomputed per draw. Conditional on these sampled programmes.',
      'FERA_minus_FERG_entropy':float(primary.set_index('tetrad').loc['FERA','entropy_bits']-primary.set_index('tetrad').loc['FERG','entropy_bits']),
      'FERA_minus_FERG_entropy_95_interval':np.quantile(delta,[.025,.975]).tolist(),
      'cautions':['Descriptive concentration, not predictive accuracy or folding probability.',
                  'A concentrated identity can remain the same at every length; this does not establish distinct length categories.',
                  'Finite-sample entropy can favor sparse cells; strict and looser support results are separated.',
                  'No structural tetrad meets all-cell support thresholds, so a fair structural ranking is unavailable.',
                  'No germline adjustment; compare with the separate controlled prediction analysis.']}
(R/'methods.json').write_text(json.dumps(meta,indent=2)+'\n')

# A compact, readable visual: concentration at each site and overall uncertainty.
order=['FERG','FERA','YQRL','FERW','FERF','VGLW'];ink='#173746'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'axes.labelcolor':ink,'svg.fonttype':'none'})
fig,axes=plt.subplots(1,2,figsize=(12.7,5.8),gridspec_kw={'width_ratios':[1.15,1]})
fig.subplots_adjust(left=.08,right=.97,top=.72,bottom=.23,wspace=.35)
cmap=LinearSegmentedColormap.from_list('concentration',['#f2f6f9','#83b6d2','#15547f'])
matrix=perpos.pivot(index='tetrad',columns='position',values='mean_dominant_frequency').loc[order,base.SITES].to_numpy()*100
ax=axes[0];ax.imshow(matrix,cmap=cmap,vmin=0,vmax=80,aspect='auto')
for i,t in enumerate(order):
    for j,p in enumerate(base.SITES):
        dd=perpos[(perpos.tetrad==t)&(perpos.position==p)].iloc[0];seq=dd.modal_sequence.split(' / ')
        mode=seq[0]if len(set(seq))==1 else 'varies'
        ax.text(j,i,f'{mode}  {matrix[i,j]:.0f}%',ha='center',va='center',color='white'if matrix[i,j]>=55 else ink,fontweight='bold')
ax.set_xticks(range(3),['AA 55','AA 57','AA 66']);ax.xaxis.tick_top();ax.set_yticks(range(6),order)
ax.set_title('Dominant-AA share within each bin\nAverage over the six length bins',loc='left',pad=32,fontweight='bold',fontsize=11)
for sp in ax.spines.values():sp.set_visible(False)
ax=axes[1];rr=primary.set_index('tetrad').loc[order]
for i,t in enumerate(order):
    x=rr.loc[t,'mean_dominant_frequency']*100;lo=rr.loc[t,'dominance_low']*100;hi=rr.loc[t,'dominance_high']*100
    ax.plot([lo,hi],[i,i],color='#98b9cd',lw=3);ax.plot(x,i,'o',color='#1769a6',ms=7)
    ax.annotate(f'{x:.1f}%',(x,i),xytext=(0,11),textcoords='offset points',ha='center',fontsize=9)
ax.set_ylim(5.65,-.65);ax.set_xlim(10,80);ax.set_yticks(range(6),order);ax.set_xlabel('Mean dominant-AA share (%)');ax.grid(axis='x',alpha=.15)
ax.set_title('Overall concentration\nStudy-bootstrap 95% intervals',loc='left',pad=28,fontweight='bold',fontsize=11)
ax.spines[['top','right','left']].set_visible(False)
fig.suptitle('FERG and FERA are the clearest overall; YQRL is clearer at 57 and 66',x=.05,y=.98,ha='left',fontsize=15,fontweight='bold')
fig.text(.05,.91,'Broader sequence atlas · equal study weight within bins · equal weight across bins and positions',fontsize=10)
fig.text(.05,.07,'Only tetrads with ≥100 observations and ≥5 studies in every bin/site are compared. All six bins span CDR3 lengths 9–26.',fontsize=9)
fig.text(.05,.02,'FERA and FERG are effectively tied by full-distribution entropy. Concentration does not mean different length bins have different identities.',fontsize=9)
for ext in ['png','svg','pdf']:fig.savefig(R/f'tetrad-concentration.{ext}',dpi=180,bbox_inches='tight',facecolor='white')
plt.close(fig)
print(primary.to_string(index=False));print(json.dumps(meta,indent=2));print(pd.DataFrame(sensitivity).to_string(index=False))
