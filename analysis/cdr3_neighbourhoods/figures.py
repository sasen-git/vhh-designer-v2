"""Standalone scientific figures, with denominators and uncertainty visible."""
import os
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/vhh-neighbour-mpl')
from pathlib import Path
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
R=Path(__file__).resolve().parent/'results';F=R/'figures';F.mkdir(exist_ok=True)
COL={'framework_identity':'#425c9c','cdr1_identity':'#00857b','cdr2_identity':'#ba6809'}
NAME={'framework_identity':'Framework','cdr1_identity':'CDR1','cdr2_identity':'CDR2'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':14,'axes.titleweight':'bold','axes.labelcolor':'#26374a','text.color':'#172b3a','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c6d1d9','grid.color':'#e4e9ec','figure.facecolor':'white','axes.facecolor':'white','svg.fonttype':'none','savefig.facecolor':'white'})
def finish(fig,name,footer):
    fig.text(.055,.027,footer,fontsize=9,color='#526677',va='bottom');fig.savefig(F/(name+'.svg'));fig.savefig(F/(name+'.png'),dpi=180);plt.close(fig)

x=pd.read_csv(R/'context_associations.csv');primary=x[x.variant=='primary']
fig,axes=plt.subplots(1,2,figsize=(13,6),sharey=True);fig.subplots_adjust(left=.075,right=.97,top=.80,bottom=.22,wspace=.14)
fig.suptitle('Similar CDR3s track similar sequence backgrounds',x=.075,ha='left',y=.97,fontsize=21,fontweight='bold')
fig.text(.075,.89,'Fixed CDR3 length • difference from matched, distant-CDR3 controls • percentage points',fontsize=11)
for ax,relation,title in zip(axes,['within','across'],['Within a source programme','Across source programmes']):
    for metric in COL:
        z=primary[(primary.relation==relation)&(primary.metric==metric)].sort_values('distance');ax.plot(z.distance,z.effect,'o-',color=COL[metric],label=NAME[metric],lw=2.5);ax.fill_between(z.distance,z.low,z.high,color=COL[metric],alpha=.12)
    ax.axhline(0,color='#566672',lw=.9);ax.set_xticks(range(5),['Identical','1','2','3','4']);ax.set_xlabel('Number of CDR3 residue differences');ax.set_title(title,loc='left',pad=15);ax.set_ylim(-7,64);ax.grid(axis='y');ax.set_axisbelow(True)
axes[0].set_ylabel('Extra sequence similarity (percentage points)');axes[0].legend(frameon=False,loc='upper right');axes[1].text(.98,.96,'Fewer shared loops\nWider uncertainty',transform=axes[1].transAxes,ha='right',va='top',color='#526677',fontsize=10)
finish(fig,'context_summary','Within: 13 programme means, 95% t intervals. Across: 5–15 programmes; descriptive programme-node bootstrap intervals.\nControls match exact length, study, inferred V/J tie sets and species. Similarity does not establish structural compensation.')

full=pd.read_csv(R/'full_bucket_counts_by_length.csv');cuts=json.loads((R/'full_context_by_length_cut.json').read_text());c=next(v for v in cuts if v['minimum_length']==8)
fig,axes=plt.subplots(1,2,figsize=(13,6));fig.subplots_adjust(left=.075,right=.96,top=.80,bottom=.23,wspace=.5)
fig.suptitle('A complete fixed-length catalogue, retaining every context',x=.075,ha='left',y=.97,fontsize=19,fontweight='bold')
fig.text(.075,.89,'38,502,148 verified full domains → 13,240,812 distinct CDR3 sequences',fontsize=12)
for col,label,color in [('nodes','Exact sequences','#222e41'),('radius1_buckets','Radius 1 centres','#00857b'),('radius2_buckets','Radius 2 centres','#ad4b9c')]:
    axes[0].plot(full.cdr3_length,full[col],color=color,label=label,lw=2)
axes[0].set_yscale('log');axes[0].set_xlim(1,64);axes[0].set_xlabel('Exact CDR3 length (amino acids)');axes[0].set_ylabel('Sequences / bounded-centre buckets (log scale)');axes[0].legend(frameon=False);axes[0].grid(alpha=.5);axes[0].set_title('All lengths remain separate',loc='left')
keys=['multiple_frameworks','multiple_cdr1','multiple_cdr2','multiple_tetrads','multiple_cdr1_lengths','multiple_cdr2_lengths'];labels=['Framework sequence','CDR1 sequence','CDR2 sequence','Tetrad','CDR1 length','CDR2 length'];values=[100*c[k]/c['repeated_cdr3_groups']for k in keys]
axes[1].barh(range(6),values,color=['#425c9c','#00857b','#ba6809','#8054b6','#00857b','#ba6809'],height=.62);axes[1].set_yticks(range(6),labels);axes[1].invert_yaxis();axes[1].set_xlim(0,112);axes[1].set_xlabel('% of repeated-CDR3 groups with >1 context');axes[1].set_title('Even identical CDR3s have variation',loc='left',pad=15)
for i,v in enumerate(values):axes[1].text(v+1.2,i,f'{v:.1f}%',va='center',fontsize=10)
finish(fig,'catalogue','Right denominator: 2,785,310 repeated exact-CDR3 groups, length ≥8. Counts describe observed sequences, not proven functional tolerance.\nBuckets are bounded around a centre (members can differ by twice the radius); they are not germline families or clone assignments.')

z=pd.read_csv(R/'length_standardised_context.csv')
fig,axes=plt.subplots(1,2,figsize=(13,5.8),sharey=True);fig.subplots_adjust(left=.075,right=.97,top=.79,bottom=.23,wspace=.18)
fig.suptitle('CDR1 and CDR2 lengths also track CDR3 neighbours',x=.075,ha='left',y=.97,fontsize=20,fontweight='bold')
fig.text(.075,.89,'Same set of exact-length strata at every CDR3 distance',fontsize=12)
for ax,loop,color in zip(axes,['cdr1','cdr2'],['#00857b','#ba6809']):
    a=z[z.metric==loop+'_length_match'];ax.plot(a.distance,a.near_mean,'o-',color=color,lw=2.5,label='CDR3 neighbours');ax.plot(a.distance,a.control_mean,'s--',color='#64748b',lw=1.8,label='Matched distant CDR3s');ax.set_xticks(range(5),['Identical','1','2','3','4']);ax.set_xlabel('Number of CDR3 differences');ax.set_title(loop.upper()+' length matches',loc='left');ax.set_ylim(50,100);ax.grid(axis='y');ax.legend(frameon=False,loc='lower left')
axes[0].set_ylabel('Pairs with matching loop length (%)')
finish(fig,'loop_lengths','Length-standardised within-programme means: 180 shared programme × exact-length cells, 13 programmes; ≥20 neighbourhood components per cell.\nCDR1/2 insertions and deletions are retained. These descriptive lines are not probabilities that a designed sequence will fold.')

pos=pd.read_csv(R/'position_conservation.csv');positions=list(range(1,105))+list(range(118,129));arr=pos.pivot(index='distance',columns='position',values='effect').reindex(columns=positions);groups=pos.pivot(index='distance',columns='position',values='programmes').reindex(columns=positions);arr=arr.mask(groups<5)
cmap=LinearSegmentedColormap.from_list('context',['#f5f7fa','#8fb4d6','#204e89']);cmap.set_bad('#dce1e6')
fig,ax=plt.subplots(figsize=(15,5.3));fig.subplots_adjust(left=.08,right=.91,top=.70,bottom=.26)
fig.suptitle('Where the extra conservation sits',x=.08,ha='left',y=.97,fontsize=21,fontweight='bold');fig.text(.08,.88,'Extra probability of an identical residue versus the matched control (percentage points)',fontsize=11)
im=ax.imshow(arr,aspect='auto',cmap=cmap,vmin=0,vmax=55);ax.set_yticks(range(5),['Identical','1','2','3','4']);ax.set_ylabel('CDR3 differences');ticks=[1,10,20,27,38,42,49,55,62,66,80,90,118,128];ax.set_xticks([positions.index(t)for t in ticks],ticks);ax.set_xlabel('IMGT position outside CDR3')
for start,end,label,color in [(1,26,'FR1','#425c9c'),(27,38,'CDR1','#00857b'),(39,55,'FR2','#425c9c'),(56,65,'CDR2','#ba6809'),(66,104,'FR3','#425c9c'),(118,128,'FR4','#425c9c')]:
    i=positions.index(start);j=positions.index(end);ax.add_patch(Rectangle((i-.5,-1.17),j-i+1,.45,color=color,clip_on=False));ax.text((i+j)/2,-.94,label,color='white',ha='center',va='center',fontsize=9,fontweight='bold');ax.axvline(i-.5,color='white',lw=1)
cb=fig.colorbar(im,ax=ax,fraction=.025,pad=.02);cb.set_label('Extra match rate (pp)')
finish(fig,'position_map','Within-programme, inferred-ancestry-matched controls; equal component and programme weighting. Grey: fewer than five supported programmes.\nCDR3 positions are omitted. Insertion-letter columns are absent here; complete loop strings are retained in the loop-level analyses. Not a contact map.')

cells=pd.read_csv(R/'context_by_exact_length_and_programme.csv');cells=cells[cells.components>=20];agg=cells.groupby(['cdr3_length','distance']).mean(numeric_only=True);count=cells.groupby(['cdr3_length','distance']).size();agg['programmes']=count;agg.to_csv(R/'length_map_with_support.csv')
fig,axes=plt.subplots(1,2,figsize=(11,8),sharey=True);fig.subplots_adjust(left=.09,right=.86,top=.82,bottom=.17,wspace=.15)
fig.suptitle('The association appears across many exact loop lengths',x=.09,ha='left',y=.97,fontsize=18,fontweight='bold');fig.text(.09,.91,'Each cell compares same-length CDR3s only; no length bins are pooled.',fontsize=11)
for ax,loop in zip(axes,['cdr1','cdr2']):
    vals=agg['delta_'+loop+'_identity'].unstack('distance').reindex(range(8,31));n=agg.programmes.unstack('distance').reindex(range(8,31));vals=vals.mask(n<5);im=ax.imshow(vals,aspect='auto',cmap=cmap,vmin=0,vmax=55);ax.set_xticks(range(5),['0','1','2','3','4']);ax.set_yticks(range(23),range(8,31));ax.set_xlabel('CDR3 residue differences');ax.set_title(loop.upper()+' similarity surplus',loc='left')
    for i in range(len(vals)):
        for j in range(5):
            if pd.notna(vals.iloc[i,j]):ax.text(j,i,f'{vals.iloc[i,j]:.0f}',ha='center',va='center',fontsize=8,color='white'if vals.iloc[i,j]>30 else'#243f59')
axes[0].set_ylabel('Exact CDR3 length (amino acids)');cax=fig.add_axes([.89,.23,.022,.53]);fig.colorbar(im,cax=cax,label='Extra similarity (pp)')
finish(fig,'exact_lengths','Equal programme means after component averaging. Grey: <5 programmes with ≥20 components each.\nThese cell estimates are descriptive; the global tests and length-standardised curves carry the inferential summaries.')

sub=pd.read_csv(R/'substitution_property_associations.csv');sub=sub[sub.variant=='primary'];fig,axes=plt.subplots(1,2,figsize=(12,5.5));fig.subplots_adjust(left=.12,right=.96,top=.73,bottom=.27,wspace=.65)
fig.suptitle('No reproducible compensatory rule established',x=.065,ha='left',y=.97,fontsize=21,fontweight='bold');fig.text(.065,.87,'89,078 matched single-substitution comparisons • 16,710 near-CDR3 components • 15 source programmes',fontsize=10.5)
for ax,pred,outs,title,xlabel in [(axes[0],'c3_charge',['cdr1_charge','cdr2_charge','framework_charge'],'If CDR3 gains positive charge…','Accompanying net-charge change per +1 CDR3 charge'),(axes[1],'c3_cysteine',['cdr1_cys','cdr2_cys','framework_cysteine'],'If CDR3 gains a cysteine…','Accompanying cysteine-count change per +1 CDR3 Cys')]:
    for i,outcome in enumerate(outs):
        r=sub[(sub.predictor==pred)&(sub.outcome==outcome)].iloc[0];color=['#00857b','#ba6809','#425c9c'][i];ax.errorbar(r.effect,i,xerr=[[r.effect-r.low],[r.high-r.effect]],fmt='o',color=color,capsize=4,lw=2)
    ax.axvline(0,color='#84919c',ls='--');ax.set_yticks(range(3),['CDR1','CDR2','Framework']);ax.invert_yaxis();ax.set_title(title,loc='left',fontsize=12,pad=15);ax.set_xlabel(xlabel,fontsize=9);ax.grid(axis='x')
finish(fig,'substitution_tests','Points: study-aware coefficients; lines: 95% intervals. No primary property test passes FDR <0.05 (48 tests; minimum q=0.799).\nNo specific exchange or residue-state rule passes either. Absence of detected effects is not proof that no structural coupling exists.')
print('Saved six standalone SVG/PNG figures',flush=True)
