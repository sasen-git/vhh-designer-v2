import os
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/vhh-coupling-mpl')
from common import *
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
F=R/'figures';F.mkdir(exist_ok=True);TEAL='#00857b';GOLD='#b76708';BLUE='#3d5fa2';PINK='#b42b78';GREY='#64748b'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':14,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c7d1da','text.color':'#172b3a','axes.labelcolor':'#26394b','grid.color':'#e2e8ee','svg.fonttype':'none','figure.facecolor':'white','savefig.facecolor':'white'})
def save(fig,name,foot):
    fig.text(.055,.023,foot,fontsize=9,color='#526677',va='bottom');fig.savefig(F/(name+'.svg'));fig.savefig(F/(name+'.png'),dpi=170);plt.close(fig)
def title(fig,s,t):fig.suptitle(s,x=.07,y=.97,ha='left',fontsize=20,fontweight='bold');fig.text(.07,.89,t,fontsize=11)

f=pd.read_csv(R/'framework_matched_context.csv');v=f[(f.distance==1)&f.metric.isin(['cdr1_identity','cdr2_identity'])];pred=pd.read_csv(R/'prediction_summary.csv').set_index('model')
fig,axes=plt.subplots(1,2,figsize=(13,6));fig.subplots_adjust(left=.08,right=.97,top=.79,bottom=.24,wspace=.35);title(fig,'Framework resemblance is the strongest measured predictor','Same CDR3 length • same study and inferred ancestry • stricter controls and held-out predictions')
for i,(metric,label,color)in enumerate([('cdr1_identity','CDR1',TEAL),('cdr2_identity','CDR2',GOLD)]):
    for j,variant in enumerate(['old_control_same_pairs','framework_burden_matched']):
        r=v[(v.metric==metric)&v.variant.eq(variant)].iloc[0];x=i+(j-.5)*.28;axes[0].bar(x,r.effect,width=.25,color=color,alpha=1 if j else .3,label=('Original controls'if j==0 else'Framework-matched controls')if i==0 else None);axes[0].errorbar(x,r.effect,yerr=[[r.effect-r.low],[r.high-r.effect]],fmt='none',color='#273b4d',capsize=3);axes[0].text(x,r.effect+1,f'{r.effect:.1f}',ha='center',fontsize=10)
axes[0].set_xticks([0,1],['CDR1','CDR2']);axes[0].set_ylabel('Similarity surplus (percentage points)');axes[0].set_ylim(0,39);axes[0].legend(frameon=False,fontsize=9,loc='upper left');axes[0].set_title(f"Same {int(v.comparisons.iloc[0]):,} one-difference comparisons",loc='left',fontsize=12);axes[0].grid(axis='y',alpha=.5);axes[0].set_axisbelow(True)
models=['ancestry_length','plus_framework','plus_exact_exchange','nonlinear_plus_framework','nonlinear_plus_exact_exchange'];labels=['Ancestry\n+ length','+ framework\ndifference','+ CDR3\nfeatures','Nonlinear\nframework','Nonlinear\n+ CDR3'];vals=pred.loc[models,'mae'];axes[1].bar(range(5),vals,color=[GREY,BLUE,PINK,BLUE,PINK],width=.65);axes[1].set_xticks(range(5),labels,fontsize=8);axes[1].set_ylim(0,24);axes[1].set_ylabel('Held-out error (MAE, percentage points)');axes[1].set_title('Predicting mean CDR1/2 dissimilarity',loc='left',fontsize=12)
for i,x in enumerate(vals):axes[1].text(i,x+.4,f'{x:.2f}',ha='center',fontsize=10)
save(fig,'drivers_summary','Left: 95% programme-level intervals, same matched subset; mismatch counts are not validated clone identities.\nRight: 13 held-out programmes, shared near-CDR3 components purged. Lower error is better; CDR3 features add no reliable improvement.')

mode=pd.read_csv(R/'fixed_length_site_conservation.csv');fixed=pd.read_csv(R/'within_exact_cdr3_fixed_sites.csv');positions=[27,28,29,30,35,36,37,38,56,57,58,59,62,63,64,65];lengths=range(8,29);cmap=LinearSegmentedColormap.from_list('conservation',['#f5f7fa','#9fc7ce','#006a68']);cmap.set_bad('#e0e5e9')
fig,axes=plt.subplots(1,2,figsize=(14,9),sharey=True);fig.subplots_adjust(left=.075,right=.89,top=.80,bottom=.16,wspace=.14);title(fig,'Same contact location does not mean a fixed amino acid','Exact CDR3 lengths; well-occupied IMGT CDR1/2 positions. Grey cells have insufficient source support.')
a=mode[(mode.programmes>=5)&(mode.presence>=.5)].pivot(index='length',columns='position',values='mode_frequency').reindex(index=lengths,columns=positions)*100;letters=mode.pivot(index='length',columns='position',values='mode').reindex(index=lengths,columns=positions)
b=fixed[fixed.programmes>=5].pivot(index='length',columns='position',values='fixed_fraction_percent').reindex(index=lengths,columns=positions)
for ax,arr,label in zip(axes,[a,b],['Most common AA: frequency across VHHs','Invariant within identical-CDR3 groups']):
    im=ax.imshow(arr,aspect='auto',cmap=cmap,vmin=0,vmax=100);ax.set_xticks(range(len(positions)),positions,rotation=90);ax.set_yticks(range(len(lengths)),list(lengths));ax.set_xlabel('IMGT position');ax.axvline(7.5,color='white',lw=3);ax.set_title(label,loc='left',fontsize=12)
    for i in range(len(lengths)):
        for j in range(len(positions)):
            if pd.notna(arr.iloc[i,j]):ax.text(j,i,letters.iloc[i,j]if ax is axes[0]else f'{arr.iloc[i,j]:.0f}',ha='center',va='center',fontsize=7,color='white'if arr.iloc[i,j]>65 else'#29434d')
axes[0].set_ylabel('Exact CDR3 length (aa)');cb=fig.add_axes([.92,.22,.018,.51]);fig.colorbar(im,cax=cb,label='Percent');save(fig,'conservation','Left: equal programme and near-loop-component weighting; ≥20 components per programme. Letters identify the modal amino acid.\nRight: ≥3 distinct domains per exact CDR3 × study × inferred V/J × species group; a gap change counts as variability. Not structural necessity.')

contacts=pd.read_csv(R/'experimental_zone_site_contacts.csv');contacts.position=contacts.position.astype(str);site=pd.read_csv(R/'experimental_site_contacts.csv');site.position=site.position.astype(str);zones=['N1','N2','N3','inner N','middle','inner C','C3','C2','C1'];arr=contacts.pivot(index='zone',columns='position',values='contact_frequency').reindex(index=zones,columns=list(map(str,positions)))*100
fig,(ax,bar)=plt.subplots(1,2,figsize=(13,6),gridspec_kw={'width_ratios':[2.2,1]});fig.subplots_adjust(left=.08,right=.94,top=.78,bottom=.23,wspace=.32);title(fig,'CDR1 contacts the CDR3 stem; CDR2 contacts are less widespread','563 experimental full-sequence structures • 361 resolved publications • contacts within 4.5 Å')
im=ax.imshow(arr,aspect='auto',cmap=cmap,vmin=0,vmax=100);ax.set_xticks(range(len(positions)),positions);ax.set_yticks(range(9),zones);ax.set_xlabel('Contact partner: IMGT position in CDR1 / CDR2');ax.set_ylabel('Location on CDR3');ax.axvline(7.5,color='white',lw=3)
for i in range(9):
    for j in range(len(positions)):
        if arr.iloc[i,j]>=20:ax.text(j,i,f'{arr.iloc[i,j]:.0f}',ha='center',va='center',fontsize=8,color='white'if arr.iloc[i,j]>60 else'#263e46')
sel=site.set_index('position').loc[['38','37','36','57','64','27']];bar.barh(range(6),100*sel.contact_frequency,color=[TEAL,TEAL,TEAL,GOLD,GOLD,TEAL]);bar.set_yticks(range(6),['CDR1 38','CDR1 37','CDR1 36','CDR2 57','CDR2 64','CDR1 27']);bar.invert_yaxis();bar.set_xlim(0,114);bar.set_xlabel('Structures with a contact (%)');bar.set_title('Any CDR3 contact',fontsize=12)
for i,v in enumerate(sel.contact_frequency):bar.text(100*v+1,i,f'{100*v:.1f}',va='center',fontsize=9)
save(fig,'structural_contacts','Percentages are publication/near-loop-balanced; a heatmap cell means any contact with that CDR3 zone. Inner zones can contain several residues.\nCDR1 38 contacts CDR3 in all 563 observed structures, but its residue identity varies. Closest-atom contacts do not establish hydrogen bonds.')

lp=pd.read_csv(R/'paired_length_summary.csv');total=pd.read_csv(R/'total_lengths_by_cdr3_length.csv');total=total[total.programmes>=5];fig,axes=plt.subplots(1,2,figsize=(13,6));fig.subplots_adjust(left=.075,right=.96,top=.79,bottom=.25,wspace=.28);title(fig,'No general CDR1-for-CDR2 length exchange detected','Exact offsets occur, but most close-CDR3 pairs have unchanged CDR1/2 lengths')
cats=['both_same','one_changed','opposing','same_direction'];labels=['Both\nunchanged','Only one\nchanges','Opposite\ndirections','Same\ndirection'];v=lp[(lp.distance==1)&lp.pair_type.eq('near')].set_index('metric');vals=v.loc[cats,'effect'];axes[0].bar(range(4),vals,color=[BLUE,GREY,TEAL,GOLD]);axes[0].set_xticks(range(4),labels);axes[0].set_ylim(0,102);axes[0].set_ylabel('One-residue CDR3 pairs (%)')
for i,z in enumerate(vals):axes[0].text(i,z+2,f'{z:.2f}%',ha='center',fontsize=10)
axes[0].text(.98,.72,'Exact cancellation: 0.32%\nof all pairs',transform=axes[0].transAxes,ha='right',fontsize=12,color=TEAL,fontweight='bold')
for column,label,color in [('cdr1','CDR1',TEAL),('cdr2','CDR2',GOLD),('cdr12','CDR1 + CDR2',BLUE),('all_cdrs','All three CDRs',PINK)]:axes[1].plot(total.cdr3_length,total[column],label=label,color=color,lw=2.5)
axes[1].set_xlabel('Exact CDR3 length');axes[1].set_ylabel('Mean residues');axes[1].legend(frameon=False);axes[1].grid(alpha=.5)
save(fig,'length_tradeoff','Within-study/inferred-ancestry pairs, equal component/programme weights. The all-pair and conditional-on-change denominators differ.\nAdjusted CDR2-on-CDR1 slope −0.042 aa per aa (95% CI −0.107 to +0.023; q=0.321). Constant total loop length is not supported.')

dr=pd.read_csv(R/'driver_associations.csv');dr=dr[dr.variant=='framework_adjusted'];keys=['zone_N1','zone_N2','zone_N3','zone_inner N','zone_inner C','zone_C3','zone_C2','zone_C1','severity','abs_charge','abs_cysteine','abs_proline','abs_glycine','abs_aromatic','abs_hydrophobic'];labels=['N1 vs middle','N2 vs middle','N3 vs middle','Inner N vs middle','Inner C vs middle','C3 vs middle','C2 vs middle','C1 vs middle','BLOSUM penalty','Charge difference','Cysteine exchange','Proline exchange','Glycine exchange','Aromatic exchange','Hydrophobic exchange'];fig,axes=plt.subplots(1,2,figsize=(12,9),sharey=True);fig.subplots_adjust(left=.24,right=.96,top=.84,bottom=.17,wspace=.15);title(fig,'No CDR3 position or chemical class passes the primary tests','Effects on CDR1/2 sequence dissimilarity after exact-length/ancestry and framework adjustment')
for ax,out,col in zip(axes,['cdr1_difference','cdr2_difference'],[TEAL,GOLD]):
    g=dr[dr.outcome==out].set_index('predictor').loc[keys];ax.errorbar(g.effect,np.arange(len(keys)),xerr=[g.effect-g.low,g.high-g.effect],fmt='o',color=col,capsize=3);ax.axvline(0,color=GREY,ls='--');ax.set_yticks(range(len(keys)),labels);ax.invert_yaxis();ax.set_title(out[:4].upper(),loc='left');ax.set_xlabel('Dissimilarity change (percentage points)');ax.grid(axis='x',alpha=.5)
save(fig,'mutation_effects','95% programme-level intervals; all displayed primary CDR3 terms have adjusted q≥0.0998. Framework difference itself survives (q=0.00415).\nNo exact AA-exchange contrast survives the 380-test family. One restricted charge result is secondary and does not replicate across main analyses.')

case=json.loads((R/'metal_switch_case.json').read_text());fig=plt.figure(figsize=(12,6.8));ax=fig.add_axes([.02,.12,.65,.73],projection='3d');title(fig,'Same CDR1/2 sequence can still adopt a different shape','Literature example: the engineered metal-switch nanobody, 4POY / 4PPT')
colors={'framework':'#aab4c0','FR2':'#aab4c0','CDR1':TEAL,'CDR2':GOLD,'CDR3':PINK}
for state,style,alpha in [('reference','-',1),('comparison','--',.75)]:
    tr=case[state]['trace']
    for i in range(1,len(tr)):
        a=tr[i-1];b=tr[i];x=np.array([a['xyz'],b['xyz']]);ax.plot(*x.T,color=colors.get(b['region'],GREY),lw=3 if b['region'].startswith('CDR')else 1.2,ls=style,alpha=alpha)
xyz=np.array([x['xyz']for x in case['reference']['trace']]);mid=xyz.mean(0);rad=np.max(np.ptp(xyz,axis=0))/2
ax.set_xlim(mid[0]-rad,mid[0]+rad);ax.set_ylim(mid[1]-rad,mid[1]+rad);ax.set_zlim(mid[2]-rad,mid[2]+rad);ax.set_box_aspect([1,1,1]);ax.set_axis_off();ax.view_init(elev=20,azim=-55)
fig.text(.68,.72,'CDR1  GYPHPYLH\nCDR2  MDSGGGGT',fontfamily='monospace',fontsize=13,linespacing=1.8);fig.text(.68,.57,'Sequences identical\nShapes different',fontsize=18,fontweight='bold');fig.text(.68,.39,'Framework Cα RMSD: 0.38 Å\nCDR1 Cα RMSD: 4.69 Å\nCDR2 Cα RMSD: 2.44 Å',fontsize=12,linespacing=1.7);fig.text(.68,.22,'Solid: 4POY • dashed: 4PPT\nTeal CDR1 · orange CDR2 · pink CDR3',fontsize=9)
save(fig,'metal_switch','Framework-superposed experimental Cα traces, not atomistic ribbons. The deposited CDR3s differ at residue 6 (Q/E), and ligand/state also differs.\nThis is not an isolated mutation experiment. Fanning et al. (2014), PMID 25143596, documented the metal-switch conformational behaviour.')
log('Six figure sets saved')
