import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
P=Path(__file__).resolve().parent;A=P.parent/'association_atlas'
d=json.loads((P/'results.json').read_text());rows=[r for r in d['results'] if r['status']=='survives proxy controls'];styles=json.loads((A/'evidence_registry.json').read_text())['evidence_styles']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
fig,ax=plt.subplots(figsize=(13,8.8),facecolor='#f6f4ee');ax.set_facecolor('#f6f4ee');fig.subplots_adjust(left=.40,right=.80,top=.79,bottom=.23)
ys=np.arange(len(rows))[::-1]
for y,r in zip(ys,rows):
 a=r['summary']['strict'];b=r['summary']['near_clone'];c=styles[r['evidence_group']]['color'];v=a['median_directional_or'];w=b['median_directional_or']
 ax.plot([v,w],[y,y],color='#b5c0c1',lw=2,zorder=1);ax.scatter(v,y,s=55,facecolor='#f6f4ee',edgecolor='#122c36',lw=1.7,zorder=3);ax.scatter(w,y,s=55,color=c,zorder=4)
 ax.text(9.2,y,f"{a['same_direction']}/{a['eligible_studies']} → {b['same_direction']}/{b['eligible_studies']}",va='center',fontsize=11,color='#122c36')
ax.set_yticks(ys,[r['display_label'].replace(' · hallmarks=',' / ') for r in rows]);ax.tick_params(axis='y',length=0,pad=15)
for label,r in zip(ax.get_yticklabels(),rows):label.set_color(styles[r['evidence_group']]['color'])
ax.set_xscale('log',base=2);ax.set_xlim(.9,8);ax.set_xticks([1,2,4,8],['1×','2×','4×','8×']);ax.axvline(1,color='#60767c',ls='--',lw=1);ax.grid(axis='x',alpha=.2);ax.set_ylim(-.6,len(rows)-.4);ax.set_xlabel('Median directional odds ratio · 1 = no association',labelpad=14)
fig.text(.06,.94,'Associations that survive the proxy controls',fontsize=24,color='#122c36',weight='bold');fig.text(.06,.895,'10 survivors from 69 preselected tests · 8 potentially new candidates, 2 published counterparts',fontsize=12,color='#536b73')
fig.text(.06,.855,'○ Strict: run + masked V/J + mismatch       ● Also collapse near-CDR3 groups',fontsize=11,color='#122c36');fig.text(.81,.82,'Matching studies\nstrict → near-CDR3',fontsize=10,color='#536b73')
fig.text(.06,.085,'Purple: targeted search found no exact counterpart   Blue: published relationship\nGold: related literature only · Study-specific estimates and coverage are in the interactive atlas.',fontsize=10,color='#536b73');fig.text(.06,.025,'Retrospective amino-acid ancestry proxies, not validated germline alleles or biological clones.\nThese are odds ratios, not lift, folding probabilities or measured mutation benefits.',fontsize=10,color='#536b73')
for ext in ['png','svg']:fig.savefig(A/f'ancestry_controls.{ext}',dpi=180)
print('Wrote ancestry_controls.png / .svg')
