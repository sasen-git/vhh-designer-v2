from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
F=R/'figures';F.mkdir(exist_ok=True)
BLUE='#1261C9';ORANGE='#D97114';INK='#173444';MUTED='#617684';BG='#F8FAF7';RED='#AC3652';AMBER='#B78310';GREEN='#168461'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':INK,'text.color':INK,'xtick.color':MUTED,'ytick.color':MUTED,'axes.edgecolor':'#CFD9DC','figure.facecolor':BG,'axes.facecolor':BG,'savefig.facecolor':BG})
def save(fig,name):
 fig.savefig(F/(name+'.png'),dpi=180,bbox_inches='tight');fig.savefig(F/(name+'.svg'),bbox_inches='tight');plt.close(fig)
cal=pd.read_csv(R/'calibration_audited.csv');o=pd.read_csv(R/'training_overlap.csv');o=o[o.source=='experimental_calibration'];s=json.loads((R/'summary.json').read_text());tiers=['direct/exact','close homologue','no close hit detected'];colors=[RED,AMBER,GREEN]
fig,axs=plt.subplots(1,2,figsize=(12,4.5),gridspec_kw={'width_ratios':[1,1.15]})
for i,model in enumerate(['NanoBodyBuilder2','IgFold']):
 left=0
 for tier,color in zip(tiers,colors):
  n=int(((o.model==model)&(o.tier==tier)).sum());axs[0].barh(i,n,left=left,color=color,height=.5,label=tier if i==0 else None);axs[0].text(left+n/2,i,str(n),ha='center',va='center',color='white',weight='bold');left+=n
axs[0].set_yticks([0,1],['NanoBodyBuilder2','IgFold']);axs[0].invert_yaxis();axs[0].set_xlim(0,43);axs[0].set_xlabel('43 selected experimental reference structures');axs[0].set_title('A different predictor can share training examples',loc='left',weight='bold',pad=18);axs[0].legend(loc='upper left',bbox_to_anchor=(0,-.25),ncol=1,frameon=False,fontsize=9)
for model,color,dx in [('NanoBodyBuilder2',BLUE,-.12),('IgFold',ORANGE,.12)]:
 med=[cal[(cal.model==model)&(cal.combined_tier==t)].cdr3_rmsd.median()for t in tiers];axs[1].plot(np.arange(3)+dx,med,'o-',color=color,label=model,ms=8,lw=2)
 for i,v in enumerate(med):axs[1].annotate(f'{v:.2f}',(i+dx,v),xytext=(-10 if dx<0 else 10,10),textcoords='offset points',ha='center',color=color,weight='bold')
axs[1].set_xticks(range(3),['Direct / exact\nn=29','Close relative\nn=5','No close hit\nn=9']);axs[1].set_ylabel('Median framework-aligned CDR3 Cα error (Å)');axs[1].set_ylim(0,8.5);axs[1].grid(axis='y',alpha=.15);axs[1].set_title('The apparent accuracy depends on overlap',loc='left',weight='bold',pad=18);axs[1].legend(frameon=False,fontsize=9,loc='upper left');fig.text(.55,-.02,'Right: same combined-overlap subset for both models. Lower is better.\nNo close hit ≠ proven unseen. Only five framework groups in that subset.',fontsize=9,color=MUTED)
fig.tight_layout(w_pad=3);save(fig,'training_audit')

fig,axs=plt.subplots(1,2,figsize=(12,4.4));wide=cal.pivot(index=['id','combined_tier'],columns='model',values='cdr3_rmsd').reset_index()
for tier,color in zip(tiers,colors):
 g=wide[wide.combined_tier==tier];axs[0].scatter(g.NanoBodyBuilder2,g.IgFold,c=color,s=56,edgecolors='white',label=tier,zorder=3)
axs[0].plot([0,10],[0,10],color='#8B9CA4',ls='--',lw=1);axs[0].set(xlim=(-.2,10.5),ylim=(-.2,10.5),xlabel='NanoBodyBuilder2 CDR3 error (Å)',ylabel='IgFold CDR3 error (Å)');axs[0].set_title('Neither model reliably resolves the nine',loc='left',weight='bold',pad=18);axs[0].legend(frameon=False,fontsize=9)
clean=cal[cal.combined_tier=='no close hit detected'];indices=range(2)
for i,(model,color)in enumerate([('NanoBodyBuilder2',BLUE),('IgFold',ORANGE)]):
 g=clean[clean.model==model];vals=[(g.cdr3_rmsd<=2).mean(),g.correct_class.mean()];axs[1].bar(np.array(list(indices))+(i-.5)*.3,vals,width=.28,color=color,label=model)
 for j,v in enumerate(vals):axs[1].text(j+(i-.5)*.3,v+.025,f'{round(v*9)}/9',ha='center',color=color,weight='bold')
axs[1].set_xticks([0,1],['Detailed shape\nCDR3 error ≤2 Å','Coarse midpoint\ncontact category']);axs[1].set_ylim(0,1.04);axs[1].yaxis.set_major_formatter(PercentFormatter(1));axs[1].set_ylabel('Fraction matching the experimental reference');axs[1].axhline(7/9,xmin=.55,xmax=.98,ls=':',color=INK,lw=1);axs[1].text(.99,.73,'7/9 majority baseline',ha='center',fontsize=9,color=INK,bbox=dict(facecolor=BG,edgecolor='none',pad=3));axs[1].set_title('A broad category can conceal a wrong shape',loc='left',weight='bold',pad=18);axs[1].legend(frameon=False,fontsize=9,loc='upper left');fig.tight_layout(w_pad=3);save(fig,'shape_validation')

fig,axs=plt.subplots(1,2,figsize=(12,4.5));p=pd.read_csv(R/'matched_pairs.csv');p=p[p.source=='repertoire'];panel=pd.read_csv(R/'experimental_pairs.csv');axs[0].scatter(p.nbb2_rmsd,p.igfold_rmsd,s=22,c='#94A8B3',alpha=.45,edgecolors='none');axs[0].plot([0,12],[0,12],ls='--',c='#81949C',lw=1);axs[0].axhline(2,c=BLUE,alpha=.35,lw=1);axs[0].axvline(2,c=BLUE,alpha=.35,lw=1)
for r in panel[panel.tier=='core12'].itertuples():axs[0].scatter(r.nbb2_rmsd,r.igfold_rmsd,color=RED,s=70,zorder=3,edgecolors='white');axs[0].annotate(r.pair,(r.nbb2_rmsd,r.igfold_rmsd),xytext=(6,7),textcoords='offset points',fontsize=9,color=RED)
axs[0].set(xlim=(0,6),ylim=(0,12.5),xlabel='Within-pair CDR3 difference · NanoBodyBuilder2 (Å)',ylabel='Within-pair CDR3 difference · IgFold (Å)');axs[0].set_title('Same framework and loop length; different answers',loc='left',weight='bold',pad=18)
cutoffs=s['matched_pair_threshold_agreement'];axs[1].bar([str(x['cutoff_A'])for x in cutoffs],[x['agreement']for x in cutoffs],color=[BLUE,'#487AC0','#819EC9'],width=.5)
for i,x in enumerate(cutoffs):axs[1].text(i,x['agreement']+.025,f"{x['agreement']:.1%}",ha='center',weight='bold')
axs[1].set_ylim(0,1);axs[1].yaxis.set_major_formatter(PercentFormatter(1));axs[1].set_xlabel('Maximum CDR3 RMSD called a similar shape (Å)');axs[1].set_ylabel('Agreement on whether a pair is similar');axs[1].set_title('Shape-based grouping remains model-dependent',loc='left',weight='bold',pad=18);fig.text(.08,-.02,'372 dependent comparisons across 18 frameworks. These are predictions, not measured structures. Highlighted pairs enter the core pilot.',fontsize=9,color=MUTED);fig.tight_layout(w_pad=3);save(fig,'repertoire_agreement')
log('Exported three figure sets (PNG + SVG)')
