from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from matplotlib.colors import ListedColormap
F=R/'figures';F.mkdir(exist_ok=True)
INK='#163643';MUTED='#627782';TEAL='#008a9d';GOLD='#bd810b';PINK='#c43f8d';BLUE='#3264c5';GRAY='#8c9ba4'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':INK,'text.color':INK,'xtick.color':MUTED,'ytick.color':MUTED,'axes.edgecolor':'#c9d5d7','figure.facecolor':'#fafbf8','axes.facecolor':'#fafbf8','savefig.facecolor':'#fafbf8'})
def save(fig,name):
 fig.savefig(F/(name+'.png'),dpi=180,bbox_inches='tight');fig.savefig(F/(name+'.svg'),bbox_inches='tight');plt.close(fig)

cat=json.loads((R/'catalogue_summary.json').read_text());depth=pd.read_csv(R/'length_diversity_by_observation_depth.csv')
fig,axs=plt.subplots(1,2,figsize=(12,4.2),gridspec_kw={'width_ratios':[1.1,1]});ax=axs[0]
labels=['Frameworks only','+ identical CDR2','+ identical CDR1','+ both CDRs identical'];counts=[cat[k]['repeated_groups']for k in ['framework','cdr2','cdr1','both']]
ax.barh(range(4),np.array(counts)/1e6,color=[GRAY,GOLD,TEAL,PINK],height=.55);ax.set_yticks(range(4),labels);ax.invert_yaxis();ax.set_xlim(0,2.35);ax.set_xlabel('Groups with at least two distinct full sequences (millions)')
for i,n in enumerate(counts):ax.text(n/1e6+.035,i,f'{int(n):,}',va='center',fontsize=9)
ax.set_title('Both requested hierarchies are catalogued',loc='left',pad=20,weight='bold')
g=depth[depth.level=='both'];axs[1].plot(range(len(g)),g.variable_length_groups/g.groups,'o-',color=PINK,lw=2);axs[1].set_xticks(range(len(g)),g.minimum_domains);axs[1].yaxis.set_major_formatter(PercentFormatter(1));axs[1].set_ylim(0,1);axs[1].set_xlabel('Minimum number of distinct CDR3s observed per group');axs[1].set_ylabel('Groups containing more than one CDR3 length');axs[1].set_title('Identical everywhere outside CDR3',loc='left',pad=20,weight='bold');axs[1].grid(axis='y',alpha=.15)
fig.tight_layout(w_pad=3);save(fig,'catalogue')

curve=pd.read_csv(R/'cdr3_similarity_by_other_loop_shell.csv');effects=pd.read_csv(R/'controlled_associations.csv')
fig,axs=plt.subplots(1,2,figsize=(12,4.4))
for fixed,color,label in [('cdr2',TEAL,'CDR2 fixed · vary CDR1'),('cdr1',GOLD,'CDR1 fixed · vary CDR2')]:
 g=curve[(curve.fixed==fixed)&(curve.metric=='cdr3_difference')].sort_values('edit_shell');axs[0].plot(g.edit_shell,g.effect,'o-',color=color,label=label,lw=2)
axs[0].axvspan(-.3,.3,color=PINK,alpha=.08);axs[0].set_xticks(range(5),['Identical','1','2','3','4+']);axs[0].set_xlabel('Edits in the variable CDR');axs[0].set_ylabel('CDR3 edit distance / longer loop length (%)');axs[0].set_title('The zero-edit baseline is special',loc='left',weight='bold',pad=15);axs[0].legend(frameon=False,fontsize=9);axs[0].grid(axis='y',alpha=.15)
for i,(fixed,other,color)in enumerate([('cdr2','cdr1',TEAL),('cdr1','cdr2',GOLD)]):
 for j,(variant,marker)in enumerate([('primary','o'),('different_cdr3_component','s')]):
  r=effects[(effects.fixed==fixed)&(effects.variant==variant)&(effects.predictor==other+'_difference')&(effects.metric=='cdr3_difference')].iloc[0];y=i*3+j
  axs[1].errorbar(r.effect,y,xerr=[[r.effect-r.low],[r.high-r.effect]],fmt=marker,color=color,capsize=4,ms=7);axs[1].text(.5,y,f'q={r.q_family_40:.3f}',va='center',fontsize=9)
axs[1].set_yticks([0,1,3,4],['Vary CDR1 · all pairs','Separate CDR3 clusters','Vary CDR2 · all pairs','Separate CDR3 clusters']);axs[1].invert_yaxis();axs[1].axvline(0,color=GRAY,lw=1);axs[1].set_xlim(-4.5,2);axs[1].set_xlabel('Change in CDR3 dissimilarity (percentage points)\nper +10 points of CDR1/2 dissimilarity');axs[1].set_title('No robust trend after the cluster sensitivity',loc='left',weight='bold',pad=15)
fig.tight_layout(w_pad=3);save(fig,'sequence_controls')

exp=pd.read_csv(R/'experimental_exact_framework_pairs.csv');exp=exp[exp.same_length];pred=pd.read_csv(R/'predicted_exact_framework_pairs.csv');pred=pred[pred.source=='repertoire']
fig,axs=plt.subplots(1,2,figsize=(12,4.3))
for known,color,label in [(True,BLUE,'Known publications'),(False,GRAY,'Publication unresolved')]:
 g=exp[exp.both_known_publication==known];axs[0].scatter(g.cdr3_difference,g.cdr3_shape_rmsd,c=color,label=label,s=44,alpha=.75,edgecolor='white')
axs[0].axhline(2,ls='--',lw=1,color=PINK);axs[0].set_ylim(0,2.3);axs[0].set_xlabel('CDR3 edit distance / length (%)');axs[0].set_ylabel('CDR3 Cα RMSD after framework alignment (Å)');axs[0].set_title('Experimental structures · length held fixed',loc='left',weight='bold',pad=15);axs[0].legend(frameon=False,fontsize=9)
sites=pd.read_csv(R/'experimental_contact_sites.csv',dtype={'other_position':str});sites=sites[sites.frameworks>=8];sites=sites[sites.other_position.isin([str(x)for x in [38,39,40,42,52,55,57,66]])].copy();sites['order']=sites.other_position.astype(int);sites=sites.sort_values('order');ys=np.arange(len(sites));colors=[TEAL if int(x)<=38 else GOLD if 56<=int(x)<=65 else GRAY for x in sites.other_position]
axs[1].barh(ys,sites.framework_balanced_conservation,color=colors,height=.6);axs[1].set_yticks(ys,['IMGT '+x for x in sites.other_position]);axs[1].invert_yaxis();axs[1].set_xlim(0,1.25);axs[1].set_xticks([0,.25,.5,.75,1]);axs[1].xaxis.set_major_formatter(PercentFormatter(1));axs[1].set_xlabel('Contact present in both, when present in either\nEqual weight per exact-framework group');axs[1].set_title('Recurring contact sites persist',loc='left',weight='bold',pad=15)
for i,r in enumerate(sites.itertuples()):axs[1].text(r.framework_balanced_conservation+.025,i,f'{r.frameworks} FW',va='center',fontsize=9)
fig.tight_layout(w_pad=3);save(fig,'experimental_shapes')

meta=pd.read_csv(R/'predicted_domain_summary.csv');rep=meta[meta.source=='repertoire'];cal=pd.read_csv(R/'structure_calibration.csv');b=pd.read_csv(R/'predicted_shape_buckets.csv');b=b[b.source=='repertoire']
fig,axs=plt.subplots(1,3,figsize=(13,4),gridspec_kw={'width_ratios':[1,1.1,1.1]})
axs[0].pie([rep.unanimous_architecture.sum(),(~rep.unanimous_architecture).sum()],colors=[BLUE,'#dfe5e7'],startangle=90,wedgeprops={'width':.22,'edgecolor':'#fafbf8'});axs[0].text(0,.08,'56 / 114',ha='center',fontsize=22,weight='bold');axs[0].text(0,-.2,'four-model agreement',ha='center',fontsize=9);axs[0].set_title('Repertoire model uncertainty',loc='left',weight='bold',pad=15)
g=b.groupby('threshold_angstrom').shape_bucket.nunique();axs[1].bar([str(x)for x in g.index],g.values,color=[PINK,'#a66bb0','#bd9fc4'],width=.6);axs[1].set_xlabel('Maximum within-bucket CDR3 RMSD (Å)');axs[1].set_ylabel('Number of shape buckets');axs[1].set_title('Shape bins depend on tolerance',loc='left',weight='bold',pad=15)
for i,n in enumerate(g):axs[1].text(i,n+1,str(n),ha='center')
classes=['contacting','mixed','detached'];conf=pd.crosstab(cal.observed_class,cal.predicted_class).reindex(index=classes,columns=classes,fill_value=0);axs[2].imshow(conf,cmap='Blues',vmin=0,vmax=33);axs[2].set_xticks(range(3),classes,rotation=25,ha='right');axs[2].set_yticks(range(3),classes);axs[2].set_xlabel('Predicted midpoint contact category');axs[2].set_ylabel('Observed category');axs[2].set_title('Selected experimental calibration',loc='left',weight='bold',pad=15)
for i in range(3):
 for j in range(3):axs[2].text(j,i,str(conf.iloc[i,j]),ha='center',va='center',color='white'if conf.iloc[i,j]>15 else INK)
fig.tight_layout(w_pad=2.5);save(fig,'model_pilot')
log('Four figure sets exported as PNG and SVG')
