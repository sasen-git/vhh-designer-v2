from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
F=R/'figures';F.mkdir(exist_ok=True);BG='#f8faf7';INK='#173444';MUTED='#617684';COL={'sequence':'#70838b','own':'#9530aa','cross':'#008b95'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':INK,'axes.labelcolor':INK,'xtick.color':MUTED,'ytick.color':MUTED,'figure.facecolor':BG,'axes.facecolor':BG,'savefig.facecolor':BG,'axes.edgecolor':'#cedbdc'})
def save(fig,name):fig.savefig(F/(name+'.png'),dpi=180,bbox_inches='tight');fig.savefig(F/(name+'.svg'),bbox_inches='tight');plt.close(fig)
n=pd.read_csv(R/'native_comparison.csv');pri=n[n.primary&(n.method=='IgFold')];pivot=pri.pivot(index='instance',columns='condition',values='cdr3_rmsd').sort_values('sequence');effects=pd.read_csv(R/'paired_effects.csv')
fig,axs=plt.subplots(1,2,figsize=(13,5),gridspec_kw={'width_ratios':[1.35,1]})
labels={'sequence':'Sequence only','own':'Actual surroundings supplied','cross':'Other matched VHH supplied'}
for j,(cond,dx)in enumerate([('sequence',-.17),('own',0),('cross',.17)]):axs[0].scatter(np.arange(len(pivot))+dx,pivot[cond],s=55,c=COL[cond],label=labels[cond],edgecolor='white',zorder=4)
for i,row in enumerate(pivot.itertuples()):axs[0].plot([i-.17,i,i+.17],[row.sequence,row.own,row.cross],c='#cbd5d6',lw=1,zorder=1)
axs[0].axhline(2,c='#b37e0d',ls=':',lw=1);axs[0].text(8.2,2.2,'2 Å',ha='right',fontsize=9,color='#986d0f');axs[0].set_xticks(range(len(pivot)),[x.replace('pdb_0000','').upper()for x in pivot.index],rotation=45,ha='right');axs[0].set_ylabel('CDR3 Cα error after framework alignment (Å)');axs[0].set_ylim(0,11.6);axs[0].legend(frameon=False,fontsize=8,loc='upper left',ncol=1);axs[0].set_title('The two easy cases stay easy; the hard cases remain',loc='left',weight='bold',pad=18)
for i,row in enumerate(effects.itertuples()):axs[1].errorbar(row.framework_weighted_delta,i,xerr=[[row.framework_weighted_delta-row.framework_bootstrap_95_low],[row.framework_bootstrap_95_high-row.framework_weighted_delta]],fmt='o',ms=9,capsize=5,color=COL[row.condition]);axs[1].text(row.framework_weighted_delta,i-.18,f'{row.framework_weighted_delta:+.2f} Å',ha='center',weight='bold',color=COL[row.condition])
axs[1].set_yticks([0,1],['Actual surroundings','Matched VHH']);axs[1].set_ylim(1.6,-.6);axs[1].axvline(0,c=INK,lw=1);axs[1].set_xlim(-1,.65);axs[1].set_xlabel('Change from sequence-only error (Å)\n← improvement · worsening →');axs[1].set_title('No clear gain across the five framework groups',loc='left',weight='bold',pad=18);fig.text(.08,-.06,'Nine screened targets; five framework groups. Native model ranking. Intervals: descriptive 95% framework bootstrap.\nActual surroundings are an optimistic reconstruction condition, not a prospective held-out benchmark.',fontsize=9,color=MUTED);fig.tight_layout(w_pad=3);save(fig,'template_effect')

fig,axs=plt.subplots(1,2,figsize=(12,4.3));order=['sequence','own','cross'];metrics=[('cdr3_rmsd','Loop placement + internal shape'),('loop_only_fitted_rmsd','Internal loop shape after fitting CDR3 itself')]
for ax,(metric,title)in zip(axs,metrics):
 for i,cond in enumerate(order):
  g=pri[pri.condition==cond].sort_values('id');x=i+np.linspace(-.13,.13,len(g));ax.scatter(x,g[metric],c=COL[cond],s=35,alpha=.7);med=g[metric].median();ax.plot([i-.25,i+.25],[med,med],c=COL[cond],lw=3);ax.text(i+.28,med,f'{med:.2f}',color=COL[cond],va='center',fontsize=9)
 ax.set_xticks(range(3),['Sequence\nonly','Actual\nsurroundings','Matched\nVHH']);ax.set_ylim(0,10.5);ax.set_ylabel('CDR3 Cα RMSD (Å)');ax.set_title(title,loc='left',weight='bold',pad=18);ax.grid(axis='y',alpha=.15)
fig.tight_layout(w_pad=3);save(fig,'placement_vs_shape')
if(R/'refined_comparison.csv').exists():
 r=pd.read_csv(R/'refined_comparison.csv');r=r[r.setup_version.eq(3)&r.status.eq('ok')];r=r[~r.extra_bond];fig,axs=plt.subplots(1,2,figsize=(13,5),sharey=True)
 for ax,method in zip(axs,['IgFold','NBB2']):
  for k,(cond,mode)in enumerate([('own','fixed'),('own','local'),('cross','fixed'),('cross','local')]):
   g=r[(r.method==method)&(r.condition==cond)&(r['mode']==mode)].sort_values('instance');valid=g.refinement_accepted.fillna(False);offset=np.linspace(-.13,.13,len(g))
   ax.scatter(k+offset[valid],g.loc[valid,'cdr3_rmsd'],c=COL[cond],s=42,alpha=.85);ax.scatter(k+offset[~valid],g.loc[~valid,'cdr3_rmsd'],c='#b32d48',marker='x',s=50)
   if valid.any():med=g.loc[valid,'cdr3_rmsd'].median();ax.plot([k-.23,k+.23],[med,med],color=COL[cond],lw=3)
   ax.text(k,11.2,f'{valid.sum()}/{len(g)} pass',ha='center',fontsize=9,color=MUTED)
  ax.set_xticks(range(4),['Actual\nfixed','Actual\nlocal flex','Matched\nfixed','Matched\nlocal flex']);ax.set_ylim(0,12);ax.axhline(2,color='#b37e0d',lw=1,ls=':');ax.set_title(method+(' template-guided loop'if method=='IgFold'else' sequence-only loop, grafted'),loc='left',weight='bold',pad=18);ax.set_ylabel('CDR3 Cα error after constrained refinement (Å)')
 fig.text(.08,-.025,'Canonical disulfide setting only. Dots = geometry and residual-force screens passed; red crosses = failed geometry or residual-force screens and not accepted.\nLocal minimization of one native-ranked loop per condition; no conformational sampling or stability inference.',fontsize=9,color=MUTED);fig.tight_layout(w_pad=3);save(fig,'fixed_vs_local')
 allr=pd.read_csv(R/'refined_comparison.csv');allr=allr[allr.setup_version.eq(3)&allr.status.eq('ok')];extra_ids=allr[allr.extra_bond].id.unique()
 if len(extra_ids):
  fig,axs=plt.subplots(1,len(extra_ids),figsize=(12,4.4),squeeze=False)
  for ax,cid in zip(axs[0],extra_ids):
   g=allr[allr.id==cid];pp=g.pivot(index=['condition','method','mode'],columns='extra_bond',values='cdr3_rmsd')
   for i,(idx,row)in enumerate(pp.iterrows()):
    ax.plot([0,1],[row[False],row[True]],color=COL[idx[0]],alpha=.4,lw=1)
    for x,extra in enumerate([False,True]):
     rr=g[(g.condition==idx[0])&(g.method==idx[1])&(g['mode']==idx[2])&(g.extra_bond==extra)].iloc[0];accepted=bool(rr.refinement_accepted);ax.scatter(x,row[extra],c=COL[idx[0]]if accepted else'#b32d48',marker='o'if accepted else'x',s=35,zorder=4)
   ax.set_xticks([0,1],['Canonical\nbond only','Additional cysteine\npair bonded']);ax.set_xlim(-.2,1.2);ax.set_ylim(0,12);ax.set_ylabel('CDR3 Cα error (Å)');ax.set_title(g.instance.iloc[0].replace('pdb_0000','').upper()+' · topology sensitivity',loc='left',weight='bold',pad=18)
  fig.text(.08,-.065,'Each line holds loop source, template and refinement mode fixed. Purple: actual context; teal: matched VHH context.\nDots pass quality screens; red crosses fail. The imposed extra bond is a sequence-derived hypothesis, not inferred proof.',fontsize=9,color=MUTED);fig.tight_layout(w_pad=3);save(fig,'disulfide_sensitivity')
log('Figures exported')

# Prespecified four-cysteine examples: show where error remains along CDR3.
if(R/'refined_comparison.csv').exists():
 from metrics import read_model,transform,load_atoms
 cases=json.loads((I/'cases.json').read_text())['cases'];targets=[c for c in cases if c['primary']and c['sequence'].count('C')==4]
 fig,axs=plt.subplots(1,len(targets),figsize=(13,4.7),squeeze=False);position_rows=[]
 for ax,c in zip(axs[0],targets):
  ref=load_atoms(D/'references'/f"{c['id']}.npz");fw=[(i,'CA')for i,p in enumerate(c['imgt_labels'])if region(p)=='framework'and(i,'CA')in ref];loop=[i for i,p in enumerate(c['imgt_labels'])if region(p)=='CDR3'];native=n[(n.id==c['id'])&(n.method=='IgFold')&(n.condition=='own')].iloc[0];series=[('Template-guided IgFold',read_model(D/'igfold'/c['id']/'own'/f"model_{int(native.member)}.pdb",c),'#70838b',True)]
  for extra,label,col in [(False,'Local refinement, canonical bond','#9530aa'),(True,'Local refinement, extra bond','#b78310')]:
   row=allr[(allr.id==c['id'])&(allr.method=='IgFold')&(allr.condition=='own')&(allr['mode']=='local')&(allr.extra_bond==extra)]
   if len(row):rr=row.iloc[0];series.append((label,load_atoms(ROOT/rr.folder/'coordinates.npz'),col,bool(rr.refinement_accepted)))
  for label,a,col,accepted in series:
   aa=transform(a,ref,fw);err=[float(np.linalg.norm(aa[i,'CA']-ref[i,'CA']))for i in loop];ax.plot(range(1,len(loop)+1),err,color=col,lw=1.8,ls='-'if accepted else'--',label=label+(' (failed quality)'if not accepted else''))
   position_rows.extend({'instance':c['instance'],'series':label,'sequence_index_1based':i+1,'cdr3_index_1based':j+1,'IMGT':c['imgt_labels'][i],'aa':c['sequence'][i],'CA_error_A':e,'passes_quality_screens':accepted if label!='Template-guided IgFold'else None}for j,(i,e)in enumerate(zip(loop,err)))
  for j,i in enumerate(loop):
   if c['sequence'][i]=='C':ax.axvline(j+1,color='#b78310',ls=':',lw=1);ax.text(j+1,.98,'C'+c['imgt_labels'][i],transform=ax.get_xaxis_transform(),ha='center',va='top',color='#956400',fontsize=9)
  ax.axvspan(.5,3.5,color='#dfe8ec',alpha=.6,zorder=0);ax.axvspan(len(loop)-2.5,len(loop)+.5,color='#dfe8ec',alpha=.6,zorder=0);ax.set_xlim(.5,len(loop)+.5);ax.set_ylim(bottom=0);ax.set_xticks(range(1,len(loop)+1,2));ax.set_xlabel('Position within CDR3');ax.set_ylabel('Cα error after framework alignment (Å)');ax.set_title(c['instance'].replace('pdb_0000','').upper()+' · FERG / C55–C112B',loc='left',weight='bold',pad=18);ax.legend(frameon=False,fontsize=8,loc='upper left',bbox_to_anchor=(0,-.22))
 fig.text(.08,-.1,'Same own-context IgFold starting loop; no best-by-reference selection. Shading: first and last three CDR3 residues.\nGold line: additional cysteine. The imposed bond is a topology assumption, not an independently discovered contact.',fontsize=9,color=MUTED);fig.tight_layout(w_pad=3);save(fig,'loop_position_errors');pd.DataFrame(position_rows).to_csv(R/'loop_position_errors.csv',index=False)
