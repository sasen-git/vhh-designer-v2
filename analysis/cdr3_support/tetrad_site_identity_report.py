"""Portable visual report for tetrad-stratified identity analysis."""
import json, html
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import tetrad_site_identity as m

R=m.R
BLUE='#1769a6'; PURPLE='#963fa1'; ORANGE='#c2670d'; INK='#193544'
CMAP=LinearSegmentedColormap.from_list('frequency',['#f1f6fa','#aacce2','#438bb9','#0d4168'])
CMAP.set_bad('#eef1f3')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':INK,'axes.labelcolor':INK,
 'xtick.color':INK,'ytick.color':INK,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})


def save(fig,name):
    for ext in ['png','svg','pdf']:fig.savefig(R/f'{name}.{ext}',dpi=180,bbox_inches='tight',facecolor='white')
    plt.close(fig)


def figures(f,cov,global_scores,comp,within):
    top=cov.query('cohort=="repertoire"').nlargest(15,'n').tetrad.tolist()
    fig,axes=plt.subplots(1,2,figsize=(13,9)); fig.subplots_adjust(left=.16,right=.98,top=.83,bottom=.10,wspace=.55)
    for ax,cohort in zip(axes,['repertoire','structures']):
        matrix=np.full((len(top),3),np.nan); text={}; counts=[]; sparse_cells=set()
        for i,t in enumerate(top):
            n=cov[(cov.cohort==cohort)&(cov.tetrad==t)]
            counts.append(int(n.n.iloc[0]) if len(n) else 0)
            for j,p in enumerate(m.SITES):
                z=f[(f.cohort==cohort)&(f.tetrad==t)&(f.position==p)&(f.bin_index==-1)]
                if len(z):
                    row=z.loc[z.equal_study_frequency.idxmax()];matrix[i,j]=row.equal_study_frequency*100
                    text[i,j]=f'{row.aa}  {row.equal_study_frequency:.0%}'
                    if row.denominator<20 or row.studies<3:sparse_cells.add((i,j));text[i,j]+=' †'
        shown=matrix.copy()
        for i,j in sparse_cells:shown[i,j]=np.nan
        ax.imshow(shown,cmap=CMAP,vmin=0,vmax=100,aspect='auto')
        for (i,j),label in text.items():ax.text(j,i,label,ha='center',va='center',color='#75818a' if (i,j)in sparse_cells else 'white' if matrix[i,j]>55 else INK,fontweight='bold')
        ax.set_yticks(range(len(top)),[f'{t}   n={n:,}' for t,n in zip(top,counts)],fontsize=10)
        ax.set_xticks(range(3),['AA 55','AA 57','AA 66']);ax.xaxis.tick_top()
        ax.set_title('Broader sequence sample' if cohort=='repertoire' else 'Measured structures',loc='left',pad=31,fontweight='bold')
        for sp in ax.spines.values():sp.set_visible(False)
    fig.suptitle('Tetrads track amino-acid preferences at 55, 57 and 66',x=.06,y=.98,ha='left',fontsize=18,fontweight='bold')
    fig.text(.06,.935,'Most frequent amino acid at each site, with equal weight per study. Each column is a separate marginal preference.',fontsize=10)
    fig.text(.06,.91,'Tetrad order: IMGT 42 / 49 / 50 / 52. Small structural samples are descriptive; they are not validated rules.',fontsize=10)
    fig.text(.06,.035,'Darker blue = more consistent identity. Grey † = fewer than 20 observations or 3 studies; sparse descriptive values only.',fontsize=10)
    fig.text(.06,.005,'Percentages describe observed sequences, not held-out accuracy or folding probability.',fontsize=9)
    save(fig,'tetrad-site-preferences')

    for cohort in ['repertoire','structures']:
        top4=['FERG','FERF','YQRL','VGLW'];fig,axes=plt.subplots(4,3,figsize=(14,12.6));fig.subplots_adjust(left=.08,right=.98,top=.88,bottom=.07,hspace=.8,wspace=.27)
        for i,t in enumerate(top4):
            for j,p in enumerate(m.SITES):
                d=f[(f.cohort==cohort)&(f.tetrad==t)&(f.position==p)]
                total=d[d.bin_index==-1].nlargest(5,'equal_study_frequency'); aas=total.aa.tolist();labels=aas+['Other']
                dd=d[d.bin_index>=0];pv=dd.pivot(index='aa',columns='bin_index',values='equal_study_frequency').reindex(index=list(m.AA),columns=range(6)).fillna(0)
                matrix=np.vstack([pv.loc[aas].to_numpy(),pv.loc[~pv.index.isin(aas)].sum(axis=0).to_numpy()])*100
                den=dd.groupby('bin_index').denominator.first().reindex(range(6),fill_value=0);stud=dd.groupby('bin_index').studies.first().reindex(range(6),fill_value=0)
                matrix[:,den.to_numpy()==0]=np.nan;sparse_bins=(den.to_numpy()<20)|(stud.to_numpy()<3)
                shown=matrix.copy();shown[:,sparse_bins]=np.nan;ax=axes[i,j];ax.imshow(shown,cmap=CMAP,vmin=0,vmax=100,aspect='auto')
                for a in range(len(labels)):
                    for b in range(6):
                        if np.isfinite(matrix[a,b]):ax.text(b,a,f'{matrix[a,b]:.0f}',ha='center',va='center',fontsize=8,color='#75818a' if sparse_bins[b] else 'white' if matrix[a,b]>55 else INK)
                ax.set_yticks(range(len(labels)),labels);ax.set_xticks(range(6),[f'{l}\nn={int(n):,}\ns={int(g)}' for l,n,g in zip(m.old.LABELS,den,stud)],fontsize=8)
                ax.set_title(f'{t}  ·  AA {p}',loc='left',fontweight='bold',pad=9)
                for sp in ax.spines.values():sp.set_visible(False)
        fig.suptitle('CDR3 length within a fixed tetrad',x=.06,y=.985,ha='left',fontsize=18,fontweight='bold')
        fig.text(.06,.951,('Broader sequence sample' if cohort=='repertoire' else 'Experimental structures')+' · equal-study amino-acid frequencies (%) · three-residue length bins',fontsize=11)
        fig.text(.06,.925,'Under each bin: n = sequences; s = studies. Grey = fewer than 20 sequences or 3 studies. Empty = no observations.',fontsize=10)
        fig.text(.06,.015,'The tetrad is fixed within each row; IMGT 42 and 52 therefore cannot change. Bin associations alone are not adjusted causal effects.',fontsize=10)
        save(fig,'within-tetrad-length-'+cohort)

    fig,axes=plt.subplots(1,2,figsize=(12.5,5)); fig.subplots_adjust(left=.08,right=.97,top=.78,bottom=.19,wspace=.25)
    for ax,cohort in zip(axes,['repertoire','structures']):
        d=global_scores[(global_scores.cohort==cohort)&(global_scores.tetrad=='ALL')&(global_scores.sensitivity=='all')]
        for k,(model,label,color) in enumerate([('prior','Frequency-only baseline','#b9c6ce'),('T','Tetrad alone',BLUE)]):
            z=d[d.model==model].set_index('position').loc[m.SITES];x=np.arange(3)+(k-.5)*.32
            ax.bar(x,z.accuracy*100,width=.30,color=color,label=label)
            ax.errorbar(x,z.accuracy*100,yerr=np.vstack([(z.accuracy-z.accuracy_low)*100,(z.accuracy_high-z.accuracy)*100]),fmt='none',color=INK,capsize=3,lw=1)
            for xx,v,hi in zip(x,z.accuracy,z.accuracy_high):ax.text(xx,hi*100+2,f'{v:.1%}',ha='center',fontsize=9)
        ax.set_ylim(0,72);ax.set_xticks(range(3),['AA 55','AA 57','AA 66']);ax.set_title('Held-out repertoire programmes'if cohort=='repertoire'else'Held-out structural study groups',loc='left',fontsize=11,fontweight='bold')
        ax.grid(axis='y',alpha=.15);ax.set_axisbelow(True)
    axes[0].set_ylabel('Exact amino acid predicted correctly (%)')
    fig.suptitle('Useful information; incomplete predictability',x=.06,y=.99,ha='left',fontsize=18,fontweight='bold')
    fig.text(.06,.92,'Tetrad-only models predict a distribution over 20 amino acids. Each held-out study receives equal scoring weight.',fontsize=10)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower left',bbox_to_anchor=(.06,.04),frameon=False,ncol=2)
    fig.text(.06,-.015,'Error bars: study-bootstrap 95% intervals, conditional on fitted models. These are identity predictions, not folding predictions.',fontsize=9)
    save(fig,'tetrad-prediction-accuracy')

    names=['FERG','FERF','YQRL'];fig,axes=plt.subplots(1,2,figsize=(12.5,4.8));fig.subplots_adjust(left=.10,right=.98,top=.80,bottom=.23,wspace=.23)
    for ax,cohort in zip(axes,['repertoire','structures']):
        ds=within[(within.cohort==cohort)&(within.sensitivity=='all')&(within.comparison=='length_given_ancestry')]
        matrix=np.zeros((3,3))
        for i,t in enumerate(names):
            for j,p in enumerate(m.SITES):matrix[i,j]=ds[(ds.tetrad==t)&(ds.position==p)].relative_gain.iloc[0]*100
        ax.imshow(matrix,cmap='RdBu',vmin=-8,vmax=8,aspect='auto');ax.set_xticks(range(3),['AA 55','AA 57','AA 66']);ax.set_yticks(range(3),names)
        for i,t in enumerate(names):
            for j,p in enumerate(m.SITES):
                z=ds[(ds.tetrad==t)&(ds.position==p)].iloc[0];marker=' *'if z.q_joint<.05 else''
                ax.text(j,i,f'{matrix[i,j]:+.1f}%{marker}',ha='center',va='center',color='white' if abs(matrix[i,j])>4 else INK,fontsize=12)
        ax.set_title('Broader sequence sample' if cohort=='repertoire' else 'Measured structures',loc='left',fontweight='bold')
    fig.suptitle('Does length help once tetrad and ancestry are known?',x=.06,y=.99,ha='left',fontsize=17,fontweight='bold')
    fig.text(.06,.915,'Separate models within each tetrad; held-out studies. Positive blue = lower prediction error; negative red = worse.',fontsize=10)
    fig.text(.06,.09,'* BH q < 0.05 across 270 model comparisons. FERG / AA 66 improves in structures only; that gain does not transfer.',fontsize=10)
    fig.text(.06,.035,'Ancestry uses target-masked amino-acid proxies, not verified germline calls. Absence of a model gain is not proof of no biology.',fontsize=9)
    save(fig,'within-tetrad-length-gain')

    previous=pd.read_csv(m.old.R/'length_bin_amino_acids.csv')
    all_t=previous[(previous.cohort=='repertoire')&(previous.position==55)&(previous.aa=='C')].sort_values('bin_index')
    fixed=f[(f.cohort=='repertoire')&(f.tetrad=='FERG')&(f.position==55)&(f.aa=='C')&(f.bin_index>=0)].sort_values('bin_index')
    fig,axes=plt.subplots(1,2,figsize=(12.5,4.9),sharey=True);fig.subplots_adjust(left=.08,right=.97,top=.77,bottom=.23,wspace=.18)
    for ax,key,title in zip(axes,['frequency','equal_study_frequency'],['Each sequence equally','Equal weight per study']):
        for dd,label,color in [(all_t,'All tetrads',PURPLE),(fixed,'FERG held fixed',BLUE)]:
            ax.plot(range(6),dd[key]*100,'o-',color=color,lw=2.5,label=label)
            for ix in [0,5]:
                offset=-17 if key=='frequency' and label=='All tetrads' and ix==5 else 9
                ax.annotate(f'{dd[key].iloc[ix]:.0%}',(ix,dd[key].iloc[ix]*100),xytext=(0,offset),textcoords='offset points',ha='center',color=color,fontweight='bold')
        ax.set_xticks(range(6),m.old.LABELS);ax.set_ylim(0,100);ax.set_xlabel('CDR3 length (residues)');ax.grid(axis='y',alpha=.15);ax.set_title(title,loc='left',fontweight='bold');ax.legend(frameon=False,loc='upper right',fontsize=9)
    axes[0].set_ylabel('Cysteine at position 55 (%)')
    fig.suptitle('The apparent C55 length trend changes when FERG is held fixed',x=.06,y=.99,ha='left',fontsize=16,fontweight='bold')
    fig.text(.06,.91,'Broad sequence atlas · identical three-residue bins · descriptive frequencies',fontsize=10)
    fig.text(.06,.08,'All tetrads: 13 programmes; FERG: 12. Source composition and finer ancestry can still vary within each line.',fontsize=9)
    fig.text(.06,.025,'This is an illustration of mixed scaffold populations, not a causal decomposition or evidence that length has no physical effect.',fontsize=9)
    save(fig,'c55-length-before-after-tetrad')


def fmt(v):return f'{v:.1%}'


def build():
    f=pd.read_csv(R/'tetrad_length_amino_acids.csv.gz');cov=pd.read_csv(R/'tetrad_coverage.csv')
    scores=pd.read_csv(R/'global_prediction_stratified_scores.csv');gcomp=pd.read_csv(R/'global_prediction_comparisons.csv')
    within=pd.read_csv(R/'within_tetrad_prediction_comparisons.csv');ws=pd.read_csv(R/'within_tetrad_prediction_scores.csv')
    assoc=pd.read_csv(R/'within_tetrad_conditional_associations.csv');elig=pd.read_csv(R/'within_tetrad_eligibility.csv')
    motifs=pd.read_csv(R/'tetrad_55_57_66_triplets.csv.gz');cys=pd.read_csv(R/'tetrad_cysteine_frequencies.csv')
    figures(f,cov,scores,gcomp,within)
    # Show all common, multi-study tetrads, plus every measured structural tetrad.
    options=sorted(set(cov.query('(n>=100 and studies>=3) or cohort=="structures"').tetrad))
    order=cov.query('cohort=="repertoire"').set_index('tetrad').n.to_dict();options.sort(key=lambda t:(-order.get(t,0),t))
    data={}
    for (cohort,t),df in f[f.tetrad.isin(options)].groupby(['cohort','tetrad']):
        sub={};cr=cov[(cov.cohort==cohort)&(cov.tetrad==t)].iloc[0]
        for pos,pp in df.groupby('position'):
            bins={}
            for bi,dd in pp.groupby('bin_index'):
                mat=dd.set_index('aa').reindex(list(m.AA))
                bins[str(bi)]={'n':int(dd.denominator.iloc[0]),'g':int(dd.studies.iloc[0]),
                    'pooled':mat.frequency.fillna(0).round(5).tolist(),'balanced':mat.equal_study_frequency.fillna(0).round(5).tolist(),
                    'low':[None if pd.isna(v) else round(v,5)for v in mat.equal_study_low],
                    'high':[None if pd.isna(v) else round(v,5)for v in mat.equal_study_high]}
            sub[str(pos)]=bins
        acc=scores[(scores.cohort==cohort)&(scores.tetrad==t)&(scores.model=='T')&(scores.sensitivity=='all')]
        gains=within[(within.cohort==cohort)&(within.tetrad==t)&(within.comparison=='length_given_ancestry')&(within.sensitivity=='all')]
        data[cohort+'|'+t]={'n':int(cr.n),'g':int(cr.studies),'sites':sub,
           'prediction':{str(int(x.position)):{'accuracy':x.accuracy,'low':x.accuracy_low,'high':x.accuracy_high,'n':int(x.n),'g':int(x.groups)}for x in acc.itertuples()},
           'length_gain':{str(int(x.position)):{'gain':x.relative_gain,'q':x.q_joint}for x in gains.itertuples()},
           'triplets':motifs[(motifs.cohort==cohort)&(motifs.tetrad==t)].nlargest(3,'equal_study_frequency')[['triplet','frequency','equal_study_frequency','studies_with_triplet','studies']].to_dict('records')}
    overview=[]
    for t in ['FERG','FERF','YQRL','VGLW']:
        d=f[(f.cohort=='repertoire')&(f.tetrad==t)&(f.bin_index==-1)]
        row=[t]
        for p in m.SITES:
            z=d[d.position==p].sort_values('frequency',ascending=False).iloc[0]
            row.append(f'{z.aa}: {z.frequency:.1%} pooled; {z.equal_study_frequency:.1%} equal-study')
        overview.append(row)
    lines=['# Tetrad-stratified amino-acid analysis','',
      'Completed 24 November 2026. Exact tetrad = IMGT 42 / 49 / 50 / 52. Outcomes = amino-acid identities at IMGT 55, 57 and 66. This is an exploratory follow-up; no designer rules were changed.','',
      '## Main answer','',
      'The tetrad predicts preferences at all three sites, but does not specify their identities reliably. In the broad held-out benchmark, tetrad-only accuracy is 41.6% (55), 43.7% (57) and 42.4% (66), compared with 27.0%, 32.4% and 33.5% for a frequency-only baseline. These are 20-class identity predictions, not folding predictions.','',
      '## Observed preferences in the broad atlas','',
      '| Tetrad | Site 55 | Site 57 | Site 66 |','|---|---|---|---|']
    lines+=['| '+' | '.join(row)+' |'for row in overview]
    lines+=['','Pooled and equal-study percentages answer different questions. For example, the YQRL T57/N66 preference is about 67% pooled but 54%/52% with equal study weight. Study composition materially affects the headline percentage. The most common 55 identity can also change with weighting.','',
      '## What remains after ancestry adjustment?','',
      'Adding tetrad to target-masked ancestry + CDR3 length lowers held-out log loss by 2.8% at 55 and 3.1% at 57 in the broad cohort. At 66 the improvement is only 0.5% and is not statistically supported. The previous 120-comparison q values are 0.0175, 0.0084 and 0.1507, respectively; the new, narrower 18-comparison global summary is also exported, without replacing the earlier correction. Ancestry is a nearest-alpaca amino-acid proxy, not a verified germline assignment.','',
      '## Does length still matter within a tetrad?','',
      'A clear descriptive example: pooled C55 frequency rises from 4.1% in the 9–11 bin to 49.8% in the 24–26 bin across all tetrads. Within FERG, the corresponding values are 54.2% and 52.2%, with a mid-range peak. Equal-study weighting gives 6.1% to 45.0% overall versus 74.1% to 62.1% within FERG. The strong overall trend does not describe the within-FERG relationship. This illustrates changing scaffold mixtures, not a causal decomposition.','',
      'Separate models were fitted for 15 supported broad tetrads and three supported structural tetrads. After holding tetrad fixed and adjusting ancestry, no broad-cohort length gain survives the 270-comparison correction. FERG / site 66 improves in the structural cohort (5.4% lower log loss, q=0.033), but the gain does not transfer to the broad cohort. This is a structural-cohort lead, not a general rule.','',
      'Within FERG, CDR3 composition + endpoint identities improve site-55 prediction over the tetrad-specific prior in both cohorts (12.1% structural; 6.9% broad; q=0.0127 and 0.0319). That comparison does not control finer ancestry; the extra gain after ancestry + length is not established. This is compatible with a CDR3-cysteine association, not proof of a formed disulfide.','',
      f'Of {len(assoc):,} explicit AA-specific conditional tests (study fixed effects, ancestry proxies, within tetrad), none survives joint BH correction. The leading broad FERG C55/CDR3-cysteine association is +22.6 percentage points conditional on length and ancestry (nominal p=0.0036), but q=0.410 across the tested family. Do not promote it to a newly confirmed rule.','',
      '## Joint motifs are much less fixed','',
      'The common FERG triplet C55–S57–Y66 occurs in only 20.5% of the pooled broad sample (22.5% equal-study), despite each separate preference. The three marginal preferences cannot be multiplied or assembled into a guaranteed sequence.','',
      '## Coverage and limits','',
      '- Frequency atlas: 330,836 broad sequence representatives, of which 330,789 have a complete tetrad; 4,644 exact tetrad strings. Structures: 674 total, 673 valid tetrads, 97 exact strings. These exact strings are not the earlier 128 curated hallmark-family groups, and rare strings are not validated new biological families.',
      '- Prediction/conditional tests use the same frozen 25,978 near-CDR3 representative sample and 674 structures as before. Near-CDR3 groups are proxies, not verified clones. Training and test studies are separated.',
      '- The broad sample spans 13 programmes. Structures have many publication/PDB groups but only three tetrads meet the separate-model threshold. Study-bootstrap intervals condition on fitted models and do not include full training uncertainty.',
      '- CeVICA is synthetic and retained. Exported sensitivity scores exclude it from evaluation only; models were not retrained as a natural-only benchmark.',
      '- Sparse AA tables omit zero-count AA rows. A missing bin has no observations; it is not a measured zero. Length bins are 9–11, 12–14, 15–17, 18–20, 21–23 and 24–26.',
      '- The analysis addresses identity distributions, not contact probability, a required interaction, folding success, causality or novelty.','',
      '## Files','',
      '- `tetrad-site-analysis.html`: self-contained interactive atlas, per-tetrad length bins and prediction summaries.',
      '- `tetrad_length_amino_acids.csv.gz`: all valid exact tetrads, all three target sites and length bins; counts, pooled/equal-study frequencies, intervals and study support.',
      '- `tetrad_amino_acids_by_study.csv.gz`: all-length per-study counts for all tetrads; per-bin counts for supported cells.',
      '- `tetrad_55_57_66_triplets.csv.gz`: exact joint motifs, not products of marginal probabilities.',
      '- `within_tetrad_prediction_comparisons.csv`: new independent-within-tetrad fits and full correction family.',
      '- `within_tetrad_conditional_associations.csv`: all explicit conditional tests, including nonsignificant ones.',
      '- `global_prediction_stratified_scores.csv`: previous global-model predictions scored by tetrad, with exact-AA accuracy and uncertainty.',
      '- `verification.json`: data, fold, target-leakage and numerical checks.','']
    (R/'README.md').write_text('\n'.join(lines))
    svgs={name:(R/(name+'.svg')).read_text().split('<svg',1)[1] for name in ['tetrad-prediction-accuracy','tetrad-site-preferences','within-tetrad-length-gain','c55-length-before-after-tetrad']}
    body='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Tetrad held fixed · VHH site identity</title><style>
:root{--ink:#193544;--muted:#547080;--blue:#1769a6;--line:#d9e3e9;--paper:#f4f7f9}*{box-sizing:border-box}body{margin:0;background:var(--paper);color:var(--ink);font:16px/1.55 system-ui,sans-serif}main{max-width:1240px;margin:auto;padding:48px 28px}header{padding:10px 0 30px}.eyebrow{font-size:12px;letter-spacing:.16em;text-transform:uppercase;color:var(--blue);font-weight:750}h1{font-size:clamp(32px,5vw,56px);line-height:1.08;letter-spacing:-.04em;margin:14px 0 22px}h2{font-size:26px;letter-spacing:-.02em}h3{font-size:19px}p{max-width:90ch}.muted,.note{color:var(--muted)}.note{font-size:13px}.section{background:white;border:1px solid var(--line);border-radius:18px;padding:28px;margin:22px 0}.cards{display:grid;grid-template-columns:repeat(3,1fr);gap:16px}.stat{border-left:4px solid var(--blue);padding:6px 18px}.stat strong{font-size:32px;display:block}.stat span{color:var(--muted)}.figure svg{width:100%;height:auto;display:block}.controls{display:flex;flex-wrap:wrap;gap:20px;align-items:end;margin:20px 0}label{font-size:13px;font-weight:700;display:grid;gap:6px}select{font:inherit;font-size:16px;min-width:180px;padding:10px 12px;border:1px solid #aebfc9;border-radius:8px;background:white;color:var(--ink)}.sequence{display:flex;flex-wrap:wrap;gap:12px;margin:24px 0}.residue{min-width:75px;background:#eaf2f8;border:1px solid #bad1e3;border-radius:10px;padding:8px 16px;text-align:center}.residue b{font-size:28px;display:block}.residue span{font-size:12px;color:var(--muted)}.charts{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:20px}.charts svg{width:100%;height:auto}.badge{display:inline-block;padding:3px 10px;border-radius:20px;background:#e8f1f8;color:#0d547f;font-size:12px}.warning{border-left:4px solid #c2670d;padding:10px 18px;background:#fff8ed}.detail{padding:12px 0;border-top:1px solid var(--line);font-size:14px}table{border-collapse:collapse;width:100%;font-size:14px}td,th{text-align:left;padding:10px;border-bottom:1px solid var(--line)}th{background:#f3f6f8}a{color:#126094}details{margin:16px 0}summary{cursor:pointer;font-weight:700}.table-scroll{overflow:auto}.mono{font-family:ui-monospace,monospace}footer{font-size:13px;color:var(--muted);margin:35px 0} @media(max-width:850px){.charts,.cards{grid-template-columns:1fr}.section{padding:20px}main{padding:24px 14px}.charts svg{max-width:560px}}
</style><main><header><div class="eyebrow">VHH sequence atlas · 24 November 2026</div><h1>Hold the tetrad fixed.<br>See what still changes.</h1><p>Do positions <b>55, 57 and 66</b> outside CDR3 have predictable amino acids? Yes, as preferences. The tetrad leaves substantial variation, and most apparent length trends do not become reliable rules within a tetrad.</p><div class="cards"><div class="stat"><strong>330,836</strong><span>broad sequence representatives</span></div><div class="stat"><strong>674</strong><span>measured structural domains</span></div><div class="stat"><strong>42–44%</strong><span>exact-AA accuracy from tetrad alone,<br>on held-out repertoire programmes</span></div></div></header>
<section class="section"><div class="eyebrow">01 · What “predictable” means</div><h2>A useful shift in probabilities</h2><p>A tetrad-only model beats the frequency-only baseline at all three positions. After ancestry and length adjustment, the added tetrad information is supported at <b>55 and 57</b> in the broad sample; it is weak at <b>66</b>.</p><div class="figure">@@ACCURACY@@</div><p class="note">Ancestry is estimated from target-masked V/J amino-acid similarities. It is not a verified germline call. Study-held-out performance limits source effects but does not establish causality.</p></section>
<section class="section"><div class="eyebrow">02 · Explore a fixed tetrad</div><h2>Which identities change with loop length?</h2><p>Choose a tetrad and keep its four defining residues fixed. Positions 42 and 52 cannot vary within this view. The heatmaps show the remaining variability at 55, 57 and 66.</p><div class="controls"><label>Tetrad<select id="tetrad">@@OPTIONS@@</select></label><label>Cohort<select id="cohort"><option value="repertoire">Broader sequence sample</option><option value="structures">Measured structures</option></select></label><label>Weighting<select id="weight"><option value="balanced">Equal weight per study</option><option value="pooled">Each sequence equally</option></select></label></div><div id="sequence" class="sequence"></div><p id="context" class="muted"></p><div class="charts" id="charts"></div><div id="triplets" class="detail"></div><p class="note">Darker blue = higher frequency; grey = sparse or missing observations. Under each bin: sequences / studies. Amber text flags fewer than 20 observations or three studies. Hover on a cell for frequency and study-bootstrap interval. Intervals are conditional on these sampled studies.</p><details><summary>All amino acids in this tetrad</summary><div class="table-scroll" id="all-aa"></div></details><p class="note">The selector includes all 97 observed structural tetrads plus broad tetrads with ≥100 sequences and ≥3 studies. Full tables retain all 4,644 complete broad tetrads, including rare ones. These exact strings are not equivalent to the earlier 128 curated family groups.</p></section>
<section class="section"><div class="eyebrow">03 · Compare scaffold preferences</div><h2>Some identities concentrate; none is a universal requirement</h2><div class="figure">@@PREFERENCES@@</div><p>The common FERG combination <b>C55–S57–Y66</b> occurs in only <b>20.5%</b> of its broad sequences (22.5% with equal study weight). Three common marginal identities do not make a fixed three-residue motif.</p><div class="warning"><b>Source mix changes the percentages.</b> YQRL has T57 and N66 in about 67% of pooled sequences, but only 54% and 52% with equal study weight. Both views are shown so a large study cannot quietly define the conclusion.</div></section>
<section class="section"><div class="eyebrow">04 · What survives the controls?</div><h2>The broad length rule weakens when family is fixed</h2><div class="figure">@@LENGTH@@</div><p>Separate within-tetrad models cover <b>15 broad tetrads</b> and <b>three structural tetrads</b>. No broad-cohort improvement from length survives the full 270-comparison correction. FERG / site 66 is a structural-only lead; it does not transfer to the broader sequences.</p><p>For <b>FERG / site 55</b>, CDR3 composition and endpoints improve prediction over a tetrad-specific prior in both cohorts. An additional benefit beyond ancestry + length is not established. CDR3 cysteine is a plausible contributor, but sequence co-occurrence does not prove a disulfide bond.</p><p class="note">None of 642 explicit AA-specific, within-study/within-tetrad tests survives joint correction. This does not prove that length or physical contacts are irrelevant; these data and models have not established a general new residue rule.</p></section>
<section class="section"><h2>Data and reproducibility</h2><p>Prediction uses 25,978 near-CDR3 representatives, capped per programme, and the existing five study-separated folds. The 330,836-row atlas is descriptive. It is a sample of the database, not the complete sequence collection.</p><p class="note">The broad sample includes synthetic CeVICA sequences. The exported sensitivity removes that programme from evaluation only. Rare tetrads can reflect mutations, engineering or errors. True donor and clone identities are incomplete. Frequency and identity prediction are not folding success, physical necessity or novelty.</p><div class="table-scroll"><table><tr><th>Download</th><th>Contents</th></tr><tr><td><a href="tetrad_length_amino_acids.csv.gz">All tetrad × length × AA frequencies</a></td><td>Counts, study support, both weightings and intervals</td></tr><tr><td><a href="within_tetrad_prediction_comparisons.csv">Within-tetrad model comparisons</a></td><td>All results, including failed and negative comparisons</td></tr><tr><td><a href="within_tetrad_conditional_associations.csv">Conditional association tests</a></td><td>642 tests with effects, confidence intervals and corrected q values</td></tr><tr><td><a href="tetrad_55_57_66_triplets.csv.gz">Joint 55/57/66 motifs</a></td><td>Observed triplets and studies contributing them</td></tr><tr><td><a href="README.md">Full analysis notes</a></td><td>Methods, interpretation and limitations</td></tr></table></div></section><footer>Exploratory analysis · IMGT numbering throughout · no designer rules changed</footer></main>
<script>const DATA=@@DATA@@, AA="ACDEFGHIKLMNPQRSTVWY", BINS=["9–11","12–14","15–17","18–20","21–23","24–26"];
const $=id=>document.getElementById(id);const pct=x=>(x*100).toFixed(1)+"%";const num=x=>x.toLocaleString();
const compact=x=>x>=1000?(x/1000).toFixed(1)+'k':String(x);
function color(v){if(v===null)return '#e4e8eb';let a=[241,246,250],b=[13,65,104];return 'rgb('+a.map((x,i)=>Math.round(x+(b[i]-x)*v)).join(',')+')'}
function render(){const t=$('tetrad').value,c=$('cohort').value,w=$('weight').value,d=DATA[c+'|'+t];$('sequence').innerHTML=[42,49,50,52].map((p,i)=>`<div class="residue"><span>IMGT ${p}</span><b>${t[i]}</b></div>`).join('');
 if(!d){$('context').textContent='No valid observations for this tetrad in this cohort.';$('charts').innerHTML='';$('triplets').innerHTML='';$('all-aa').innerHTML='';return}
 $('context').textContent=`${t} · ${num(d.n)} sequences · ${d.g} study groups · ${w==='balanced'?'equal-study':'pooled'} frequencies`;
 $('charts').innerHTML=[55,57,66].map(p=>{const s=d.sites[p];if(!s)return '<div>No observed identity at '+p+'</div>';const all=s['-1'];const indices=[...Array(20).keys()].sort((a,b)=>all[w][b]-all[w][a]).slice(0,6);let rows=indices.map(j=>AA[j]).concat('Other');let svg=`<svg viewBox="0 0 370 350" role="img" aria-label="Amino-acid frequencies at site ${p} by CDR3 length">`;
 rows.forEach((aa,i)=>{svg+=`<text x="35" y="${40+i*34}" text-anchor="end" font-size="13" fill="#193544">${aa}</text>`;BINS.forEach((b,k)=>{const cell=s[k],value=cell?(i<6?cell[w][indices[i]]:Math.max(0,1-indices.reduce((a,j)=>a+cell[w][j],0))):null;const x=42+k*53,y=18+i*34;let tip=cell?`${aa}: ${pct(value)}; n=${cell.n}, studies=${cell.g}`:'No observations';if(cell&&w==='balanced'&&i<6&&cell.low[indices[i]]!==null)tip+=`; 95% study interval ${pct(cell.low[indices[i]])}–${pct(cell.high[indices[i]])}`;
 svg+=`<g><title>${tip}</title><rect x="${x}" y="${y}" width="51" height="32" fill="${color(cell&&(cell.n<20||cell.g<3)?null:value)}"/><text x="${x+25.5}" y="${y+21}" text-anchor="middle" font-size="12" fill="${value>.55&&cell.n>=20&&cell.g>=3?'white':'#193544'}">${value===null?'—':Math.round(value*100)}</text></g>`})});
 BINS.forEach((b,k)=>{let cell=s[k],small=cell&&(cell.n<20||cell.g<3);svg+=`<text x="${67.5+k*53}" y="278" text-anchor="middle" font-size="12" fill="#193544">${b}</text><text x="${67.5+k*53}" y="298" text-anchor="middle" font-size="10" fill="${small?'#a35d00':'#547080'}">${cell?compact(cell.n)+' / '+cell.g:'0 / 0'}</text>`});svg+='<text x="204" y="327" text-anchor="middle" font-size="12" fill="#547080">CDR3 length (residues)</text></svg>';
 let pred=d.prediction[p],gain=d.length_gain[p];let detail=pred?`Tetrad-only held-out accuracy: <b>${pct(pred.accuracy)}</b> (${pct(pred.low)}–${pct(pred.high)}).`:'Too sparse for a separate validated prediction summary.';if(gain)detail+=`<br>Adding length within this tetrad, after ancestry: <b>${(gain.gain*100).toFixed(1)}%</b> lower error; q=${gain.q.toFixed(3)}.`;
 return `<div><h3>IMGT ${p} <span class="badge">${p===55?'FR2':p===57?'CDR2':'FR3'}</span></h3>${svg}<div class="note">${detail}</div></div>`}).join('');
 $('triplets').innerHTML='<b>Common joint 55/57/66 motifs:</b> '+d.triplets.map(x=>`<span class="mono">${x.triplet}</span> ${pct(w==='balanced'?x.equal_study_frequency:x.frequency)} (${x.studies_with_triplet}/${x.studies} studies)`).join(' · ')+'. Marginal preferences do not imply a fixed triplet.';
 $('all-aa').innerHTML='<table><tr><th>AA</th>'+[55,57,66].map(p=>`<th>IMGT ${p}, all lengths</th>`).join('')+'</tr>'+[...AA].map((a,i)=>'<tr><td>'+a+'</td>'+[55,57,66].map(p=>'<td>'+(d.sites[p]?pct(d.sites[p]['-1'][w][i]):'—')+'</td>').join('')+'</tr>').join('')+'</table>';
}
['tetrad','cohort','weight'].forEach(id=>$(id).addEventListener('change',render));render();</script></html>'''
    body=body.replace('<h2>The broad length rule weakens when family is fixed</h2>','<h2>The broad length rule weakens when family is fixed</h2><div class="figure">@@C55@@</div><p>Across all tetrads, C55 rises from 4% to 50% between the shortest and longest bins. Within FERG, it is 54% versus 52%, with a mid-range peak. A changing mixture of tetrads can create a strong overall trend without a matching within-tetrad relationship.</p>')
    for token,name in [('ACCURACY','tetrad-prediction-accuracy'),('PREFERENCES','tetrad-site-preferences'),('LENGTH','within-tetrad-length-gain'),('C55','c55-length-before-after-tetrad')]:body=body.replace('@@'+token+'@@','<svg'+svgs[name])
    body=body.replace('@@OPTIONS@@',''.join(f'<option value="{t}">{t}</option>' for t in options)).replace('@@DATA@@',json.dumps(data,separators=(',',':'),allow_nan=False))
    (R/'tetrad-site-analysis.html').write_text(body)
    (R/'report_data.json').write_text(json.dumps(data,separators=(',',':'),allow_nan=False))
    print(f'Created report with {len(options)} selectable tetrads; {len(data)} cohort/tetrad views.')


if __name__=='__main__':build()
