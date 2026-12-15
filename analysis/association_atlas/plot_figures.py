import json,math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
P=Path(__file__).resolve().parent;d=json.loads((P/'evidence_registry.json').read_text());studies=list(d['germline']['studies']);styles=d['evidence_styles'];colors={k:v['color'] for k,v in styles.items()}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'#f6f4ee','axes.facecolor':'#f6f4ee','text.color':'#122c36','axes.labelcolor':'#122c36','svg.fonttype':'none'})
def save(fig,name):
 fig.savefig(P/(name+'.png'),dpi=180,bbox_inches='tight',facecolor=fig.get_facecolor());fig.savefig(P/(name+'.svg'),bbox_inches='tight',facecolor=fig.get_facecolor());plt.close(fig)
fig=plt.figure(figsize=(14,11));grid=fig.add_gridspec(2,2,height_ratios=[1.35,1],hspace=.65,wspace=.5);ax=fig.add_subplot(grid[0,:]);rules=[e for e in d['entries'] if e['kind']=='rule']
for lit,c in colors.items():
 r=[e for e in rules if e['evidence_group']==lit]
 if r:ax.scatter([e['lift'] for e in r],[100*e['confidence'] for e in r],s=[15+18*math.log10(1+e['min_support']) for e in r],alpha=.68,c=c,edgecolors='white',linewidths=.7,label=f'{styles[lit]["label"]} ({len(r)})')
ax.set_xscale('log',base=2);ax.set_xticks([1,2,4,8,16],['1×','2×','4×','8×','16×']);ax.set_xlabel('Median lift over the same-family baseline');ax.set_ylabel('Conditional frequency / confidence (%)');ax.set_title('174 corrected rule-screen passes',loc='left',fontsize=15,pad=15);ax.grid(alpha=.2);ax.legend(loc='lower right',frameon=False,fontsize=9)
ax=fig.add_subplot(grid[1,0]);p=[e for e in d['entries'] if e['status']=='initial screen supported']
for i,e in enumerate(p):
 vals=[v['odds_ratio'] for v in e['by_study'].values() if v['odds_ratio'] is not None and v['odds_ratio']>0];ax.plot([min(vals),max(vals)],[i,i],c=colors[e['evidence_group']],lw=2);ax.scatter(vals,[i]*len(vals),s=22,c=colors[e['evidence_group']],alpha=.7)
ax.set_yticks(range(len(p)),[e['label'].replace('IMGT','').replace('cdr3_len bin 3','CDR3 ≥15').replace('cdr1_aromatic_frac bin 3','aromatic CDR1') for e in p],fontsize=9);ax.set_xscale('log');ax.axvline(1,c='#a0aaa8',ls='--');ax.set_title('6 initial pairs: direction matches in 7/7',loc='left',fontsize=12);ax.set_xlabel('Adjusted odds ratio · points are studies');ax.invert_yaxis()
ax=fig.add_subplot(grid[1,1]);p=[e for e in d['entries'] if e['status']=='consistent weak association'];mat=np.array([[e['by_study'][s]['adjusted_r'] for s in studies] for e in p]);cmap=LinearSegmentedColormap.from_list('evidence',['#087f7d','#f6f4ee','#c16b35']);im=ax.imshow(mat,vmin=-.3,vmax=.3,cmap=cmap,aspect='auto');ax.set_yticks(range(len(p)),[e['label'].replace('hydrophobic_frac','hydrophobicity') for e in p],fontsize=8);ax.set_xticks(range(7),studies,rotation=50,ha='right',fontsize=7)
for (y,x),v in np.ndenumerate(mat):ax.text(x,y,f'{v:.2f}',ha='center',va='center',fontsize=8)
ax.set_title('5 regional associations: consistent, often weak',loc='left',fontsize=12)
fig.suptitle('Repeated sequence associations · an evidence map',x=.06,ha='left',fontsize=22,y=.99);fig.text(.06,.925,'All 174 rule passes, six recurring initial pairs and five same-sign regional associations are shown.\nThese statements overlap biologically. They are not 185 independent mechanisms or verified folding improvements.',fontsize=11);fig.text(.06,.01,'Blue = data + literature; purple = data-led; green = known motif; gold = related work; grey = unchecked. Dot size = minimum rule support (log scale). Pair and regional panels use the earlier capped study sample.\nRule confidence means conditional frequency. Study recurrence does not remove ancestry, selection or lineage effects.',fontsize=9);save(fig,'confirmed_patterns')
fig,axes=plt.subplots(1,2,figsize=(15,6),sharey=True);regs=['fr1','cdr1','fr2','cdr2','fr3','cdr3','fr4']
for ax,key,title in zip(axes,['raw_r','within_hallmark_r'],['Published-direction transfer test','After conditioning on hallmark background']):
 mat=np.array([[next(r[key] for r in d['literature_checks']['results'] if r['study']==s and r['region']==reg) for s in studies] for reg in regs]);im=ax.imshow(mat,vmin=-.3,vmax=.3,cmap=cmap,aspect='auto');ax.set_xticks(range(7),studies,rotation=50,ha='right',fontsize=8);ax.set_yticks(range(7),[r.upper() for r in regs]);ax.set_title(title,loc='left',fontsize=12)
 for (y,x),v in np.ndenumerate(mat):ax.text(x,y,f'{v:+.3f}',ha='center',va='center',fontsize=8,color='#122c36')
fig.suptitle('Literature checks · CDR3 length versus regional charge',x=.08,ha='left',fontsize=20);fig.subplots_adjust(top=.82,bottom=.3,wspace=.12);fig.text(.08,.08,'Teal: negative correlation. Rust: positive. H = +0.1, matched to Zhang et al. (2025).\nCDR1 reverses in the Bactrian source; CDR2 reverses in two sources. FR4 was an explicit literature exception.\nDifferent repertoires and unresolved data overlap: these are transfer checks, not a refutation or independent replication.',fontsize=10);save(fig,'literature_checks')
fig,ax=plt.subplots(figsize=(12,7));modes=[('raw','Raw','#8da0a6'),('strict','Reference + run + length + mismatch','#7955a6'),('clone','Also collapse near-CDR3 components','#087f7d')]
for j,(mode,label,c) in enumerate(modes):
 for i,s in enumerate(studies):
  z=d['germline']['studies'][s];v=z['raw'] if mode=='raw' else z['controls']['run + V + length + mismatch bin'] if mode=='strict' else z['clone_sensitivity']['one-substitution CDR3 components']['strict_adjusted']
  if 'ratio'not in v:continue
  r=v['ratio'];lo,hi=v['interval_proxy'];ax.errorbar(r,i+(j-1)*.17,xerr=[[r-lo],[hi-r]],fmt='o',color=c,capsize=2,label=label if i==0 else None)
ax.axvline(1,c='#a0aaa8',ls='--');ax.set_xscale('log',base=2);ax.set_xticks([.5,1,2,4,8],[str(x)+'×' for x in [.5,1,2,4,8]]);ax.set_yticks(range(7),studies);ax.invert_yaxis();ax.set_xlabel('OR(P15,I39 | neutral CDR1) / OR(P15,I39 | other charge)');ax.set_title('P15–I39 / CDR1 charge: background explains part, not all',loc='left',fontsize=17,pad=20);ax.legend(frameon=False,loc='lower right',fontsize=9);fig.subplots_adjust(bottom=.22);fig.text(.11,.055,'Bars are 95% count-model intervals, not donor-level uncertainty. Missing points: no strata with all eight cells ≥10.\nSubgroup heterogeneity remains high. Amino-acid reference and CDR3 groups are proxies, not validated germline or clone calls.',fontsize=10);save(fig,'p15_i39_controls')
# Plain-language provenance figure: direct matches and exploratory discoveries stay separate.
fig,axes=plt.subplots(1,3,figsize=(16,7.8));fig.subplots_adjust(top=.76,bottom=.17,wspace=.12)
for ax,key,title in zip(axes,['both','data_led','literature_mixed'],['Found in BOTH','Discovered through our data','Published, mixed locally']):
 es=[e for e in d['entries'] if e['evidence_group']==key];c=styles[key]['color'];ax.set_axis_off();ax.plot([0,1],[1,1],color=c,lw=5,transform=ax.transAxes);ax.text(0,1.06,title,color=c,fontsize=15,fontweight='bold',transform=ax.transAxes);ax.text(0,.94,f'{len(es)} '+('hypotheses · 3 highlighted below' if key=='data_led' else 'relationships'),fontsize=11,transform=ax.transAxes)
 if key=='data_led':es=[e for e in es if e['id']=='initial_8' or e.get('neighborhood_followup') and 15 in e['positions'] and (39 in e['positions'] or 54 in e['positions'])]
 import textwrap
 for i,e in enumerate(es):
  y=.79-i*.17;ax.text(.02,y,textwrap.fill(e['plain_label'],34),va='top',fontsize=12,transform=ax.transAxes)
  sub='Matching direction in 7 sources' if key=='both' else 'Direction varies between sources' if key=='literature_mixed' else 'Exploratory; ancestry/context unresolved';ax.text(.02,y-.105,sub,fontsize=8.5,color='#536b73',transform=ax.transAxes)
fig.suptitle('Original screen · where the evidence comes from',x=.08,ha='left',fontsize=24,y=.97);fig.text(.08,.87,'Blue highlights a published relationship also present consistently in our data. Purple means discovered in our analysis;\nit does not establish scientific novelty. Orange shows literature relationships that vary across our sources.',fontsize=11);fig.text(.08,.045,'These labels describe the original comparison. The new After controls view reports the distinct adjusted results.\nKnown germline motifs and related literature remain separate; neither recurrence nor publication establishes improved folding.',fontsize=10);save(fig,'evidence_sources')
