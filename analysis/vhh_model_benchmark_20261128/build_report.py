from pathlib import Path
import json,html,math,hashlib,shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from metrics import region

H=Path(__file__).resolve().parent;R=H/'results';F=R/'figures';F.mkdir(exist_ok=True)
CS=json.loads((H/'inputs/run_cases.json').read_text());G=json.loads((R/'groups.json').read_text());S=json.loads((R/'scores.json').read_text())
FLEX=json.loads((R/'flexibility.json').read_text()) if (R/'flexibility.json').exists() else []
CONTEXT=json.loads((H/'inputs/reference_context.json').read_text())
MODELS=['nbforge','boltz','protenix'];NAMES={'nbforge':'NbForge','boltz':'Boltz-2','protenix':'Protenix','reference':'Experimental'}
COLORS={'nbforge':'#8b3caa','boltz':'#0072b2','protenix':'#d55e00','reference':'#263b46'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'axes.labelcolor':'#263b46','text.color':'#263b46','xtick.color':'#536771','ytick.color':'#536771','svg.fonttype':'none','figure.facecolor':'#ffffff','axes.facecolor':'#ffffff'})
def short(c):return c['instance'].replace('pdb_0000','').upper()
def get(c,m):return next(g for g in G if g['id']==c['id'] and g['model']==m)
def save(fig,name):
    fig.savefig(F/(name+'.svg'),bbox_inches='tight');fig.savefig(F/(name+'.png'),dpi=180,bbox_inches='tight');plt.close(fig)

def figures():
    x=np.arange(len(CS));fig,axs=plt.subplots(1,2,figsize=(13.5,4.8),gridspec_kw={'width_ratios':[1.3,1]})
    for j,m in enumerate(MODELS):
        top=[get(c,m)['top']['cdr3_backbone_rmsd'] for c in CS]
        axs[0].plot(x+(j-1)*.17,top,linestyle='none',marker=['o','s','D'][j],markersize=7,color=COLORS[m],label=NAMES[m])
        for k,v in enumerate(top):axs[0].annotate(f'{v:.1f}',(x[k]+(j-1)*.17,v),xytext=(0,8 if j!=1 else -15),textcoords='offset points',ha='center',fontsize=8,color=COLORS[m])
        y=[np.median([get(c,m)['top']['cdr3_backbone_rmsd'] for c in CS]),np.median([get(c,m)['best_oracle_rmsd'] for c in CS])]
        axs[1].plot([0,1],y,marker=['o','s','D'][j],color=COLORS[m],lw=2,label=NAMES[m])
        for k,v in enumerate(y):axs[1].annotate(f'{v:.2f} Å',(k,v),xytext=(-9 if k==0 else 9,4),textcoords='offset points',ha='right' if k==0 else 'left',color=COLORS[m])
    axs[0].set_xticks(x,[short(c)+'\n'+str(len(c['cdr3']))+' aa' for c in CS]);axs[0].set_ylim(0,14);axs[0].axhline(2,color='#abb9bf',ls=':',lw=1);axs[0].set_ylabel('CDR3 backbone RMSD (Å) · lower is better');axs[0].set_title('Top-ranked prediction, matched cases',loc='left',pad=18);axs[0].grid(axis='y',alpha=.14);axs[0].legend(frameon=False,loc='upper left',ncol=3,fontsize=9)
    axs[1].set_xticks([0,1],['Chosen by model','Best found using\nexperimental reference']);axs[1].set_xlim(-.35,1.45);axs[1].set_ylim(0,6);axs[1].set_ylabel('Median CDR3 RMSD (Å)');axs[1].set_title('Ranking leaves accuracy on the table',loc='left',pad=18);axs[1].grid(axis='y',alpha=.14)
    fig.tight_layout(w_pad=3);save(fig,'accuracy')
    fig,axs=plt.subplots(1,2,figsize=(13.5,4.6),gridspec_kw={'width_ratios':[1.2,1]})
    mat=np.array([[get(c,m)['top']['contacts']['4.5']['f1'] for m in MODELS] for c in CS])
    im=axs[0].imshow(mat,cmap='YlGnBu',vmin=0,vmax=1,aspect='auto');axs[0].set_xticks(range(3),[NAMES[m] for m in MODELS]);axs[0].set_yticks(range(5),[short(c) for c in CS]);axs[0].set_title('CDR3 contacts recovered · F1',loc='left',pad=16)
    for i in range(5):
        for j in range(3):axs[0].text(j,i,f'{mat[i,j]:.2f}',ha='center',va='center',color='white' if mat[i,j]>.65 else '#263b46',fontsize=13)
    fig.colorbar(im,ax=axs[0],fraction=.04,pad=.04,label='Contact F1 · higher is better')
    extra=[c for c in CS if c['n_extra_bonds']];xx=np.arange(len(extra))
    for j,m in enumerate(MODELS):
        ds=[next(b['prediction']['distance'] for b in get(c,m)['top']['disulfides'] if b['native'] and not b['canonical']) for c in extra]
        axs[1].scatter(xx+(j-1)*.16,ds,color=COLORS[m],marker=['o','s','D'][j],label=NAMES[m],s=50,zorder=3)
        for k,v in enumerate(ds):axs[1].annotate(f'{v:.2f}',(xx[k]+(j-1)*.16,v),xytext=(0,7 if j==1 else (-14 if j==0 else -25)),textcoords='offset points',ha='center',fontsize=8,color=COLORS[m])
    axs[1].axhspan(1.8,2.5,color='#d8eee3',zorder=0);axs[1].set_xticks(xx,[short(c)+'\n55–'+next(b['imgt_j'] for b in get(c,'nbforge')['top']['disulfides'] if b['native'] and not b['canonical']) for c in extra]);axs[1].set_ylim(0,10);axs[1].set_ylabel('Sulfur–sulfur distance (Å)');axs[1].set_title('Extra disulfides · no native restraints supplied',loc='left',pad=16);axs[1].grid(axis='y',alpha=.14);axs[1].legend(frameon=False,fontsize=9)
    fig.tight_layout(w_pad=3);save(fig,'contacts-disulfides')
    fig,axs=plt.subplots(1,2,figsize=(13.5,4.5))
    for ax,definition in zip(axs,['loop','anchors']):
        for j,m in enumerate(['reference']+MODELS):
            vals=[]
            for c in CS:
                hit=[r for r in FLEX if r['id']==c['id'] and r['model']==m and r['definition']==definition]
                vals.append(hit[0]['preds'] if hit else np.nan)
            ax.scatter(x+(j-1.5)*.15,vals,s=45,color=COLORS[m],marker=['x','o','s','D'][j],label=NAMES[m])
        ax.set_xticks(x,[short(c) for c in CS]);ax.set_ylim(0,1);ax.set_title(('Internal loop flexibility' if definition=='loop' else 'Loop + anchor flexibility')+' score',loc='left',pad=15);ax.grid(axis='y',alpha=.15);ax.set_ylabel('ITsFlexible classifier score')
    axs[0].legend(frameon=False,fontsize=8,ncol=2);fig.tight_layout(w_pad=3);save(fig,'flexibility')
    fig,axs=plt.subplots(1,5,figsize=(14.5,3.8),sharey=True)
    for ax,c in zip(axs,CS):
        for m in MODELS:
            e=get(c,m)['top']['residue_errors'];ax.plot(range(1,len(e)+1),[x['ca_error'] for x in e],color=COLORS[m],label=NAMES[m],lw=1.6)
        L=len(c['cdr3']);ax.axvspan(.5,3.5,color='#c9d8df',alpha=.3);ax.axvspan(L-2.5,L+.5,color='#c9d8df',alpha=.3);ax.set_xlim(.5,L+.5);ax.set_title(short(c),loc='left',pad=12);ax.set_xlabel('CDR3 residue index');ax.grid(axis='y',alpha=.15)
    axs[0].set_ylabel('Framework-aligned Cα error (Å)');axs[-1].legend(frameon=False,fontsize=8);fig.tight_layout(w_pad=1);save(fig,'per-residue-error')

def table(headers,rows):return '<div class="tablewrap"><table><thead><tr>'+''.join('<th>'+x+'</th>' for x in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(x)+'</td>' for x in r)+'</tr>' for r in rows)+'</tbody></table></div>'
def main():
    assert len(S)==255 and all(g['scored']==g['requested'] for g in G)
    figures()
    summaries=[]
    for m in MODELS:
        rows=[get(c,m)['top'] for c in CS]
        summaries.append(dict(model=m,name=NAMES[m],median_rmsd=float(np.median([r['cdr3_backbone_rmsd'] for r in rows])),mean_rmsd=float(np.mean([r['cdr3_backbone_rmsd'] for r in rows])),median_contact_f1=float(np.median([r['contacts']['4.5']['f1'] for r in rows])),under2=sum(r['cdr3_backbone_rmsd']<=2 for r in rows),extra_recovered=sum(b['native'] and b['predicted'] and not b['canonical'] for r in rows for b in r['disulfides']),quality_pass=sum(r['quality']['peptide_outlier_count']==0 and r['quality']['severe_clash_count']==0 and r['quality']['complete_h3_backbone'] for r in rows),oracle_median=float(np.median([get(c,m)['best_oracle_rmsd'] for c in CS]))))
    audit=pd.read_csv(R/'training_audit.csv');audit=audit[audit.id.isin([c['id'] for c in CS])]
    flex_counts={d:sum(r['definition']==d for r in FLEX) for d in ['loop','anchors']}
    payload={'cases':[],'models':NAMES,'colors':COLORS,'summary':summaries,'flexibility':FLEX,'audit':audit.astype(object).where(pd.notna(audit),None).to_dict('records')}
    for c in CS:
        cc=dict(c);cc['short']=short(c);cc['context']=CONTEXT[c['instance'].replace('pdb_0000','')];cc['regions']=[region(p) for p in c['imgt_labels']]
        cc['pdbs']={'reference':(H/'inputs/references'/f'{c["id"]}.pdb').read_text()}
        cc['pdbs'].update({m:(R/'normalized'/f'{c["id"]}_{m}.pdb').read_text() for m in MODELS})
        cc['results']={m:get(c,m) for m in MODELS};payload['cases'].append(cc)
    (R/'summary.json').write_text(json.dumps({'models':summaries,'cases':5,'structures':len(S),'flexibility_evaluations':len(FLEX),'flexibility_by_definition':flex_counts},indent=2))
    summary_table=table(['Model','Median CDR3 error ↓','≤2 Å','Median contact F1 ↑','Extra disulfides','Geometry checks passed'],[[f'<span style="color:{COLORS[r["model"]]}">{r["name"]}</span>',f'{r["median_rmsd"]:.2f} Å',f'{r["under2"]}/5',f'{r["median_contact_f1"]:.2f}',f'{r["extra_recovered"]}/3',f'{r["quality_pass"]}/5'] for r in summaries])
    audit_rows=[]
    for c in CS:
        a=audit[audit.id==c['id']].set_index('model')
        audit_rows.append([short(c),a.loc['nbforge','release_date'],*['{:.0%}'.format(a.loc[m,'cdr3_similarity']) for m in MODELS],'{:.0%}'.format(a.loc['nbforge','nbframe_train_cdr3_similarity'])])
    audit_table=table(['Target','PDB release','NbForge proxy¹','Boltz proxy²','Protenix index³','NbFrame prior'],audit_rows)
    references=table(['Target / context','Length / tetrad','Resolution','Study'],[[f'<a href="{CONTEXT[c["instance"].replace("pdb_0000","")]["url"]}">{short(c)}</a> · {CONTEXT[c["instance"].replace("pdb_0000","")]["name"]}<br><small>{CONTEXT[c["instance"].replace("pdb_0000","")]["method"]} · {"bound" if CONTEXT[c["instance"].replace("pdb_0000","")]["bound"] else "unbound"}</small>',f'{len(c["cdr3"])} aa · {c["hallmark"]}',f'{c["resolution"]:.2f} Å',html.escape(CONTEXT[c['instance'].replace('pdb_0000','')]['description'])] for c in CS])
    template=(H/'report_template.html.in').read_text()
    replacements={'__DATA__':json.dumps(payload,separators=(',',':')).replace('</','<\/'),'__SUMMARY_TABLE__':summary_table,'__AUDIT_TABLE__':audit_table,'__REFERENCE_TABLE__':references}
    for k,v in replacements.items():template=template.replace(k,v)
    (R/'report.html').write_text(template)
    lines=['# VHH structure benchmark — 28 November 2026','','Five exposure-screened experimental VHHs; 255 predictions (5 NbForge, 125 Boltz-2, 125 Protenix), plus 40 ITsFlexible evaluations. Sequence-only inputs; no native template, contacts, disulfide restraints or antigen supplied.','', '| Model | Median H3 backbone RMSD | ≤2 Å | Median contact F1 | Extra disulfides | Geometry pass |','|---|---:|---:|---:|---:|---:|']
    lines += [f'| {r["name"]} | {r["median_rmsd"]:.2f} Å | {r["under2"]}/5 | {r["median_contact_f1"]:.2f} | {r["extra_recovered"]}/3 | {r["quality_pass"]}/5 |' for r in summaries]
    lines += ['','Protenix has the lowest median error on this small panel; this is descriptive, not evidence of universal superiority. Boltz-2 is best for E6/9QTO, NbForge for 9Y7F and 9QJR by RMSD, though all three are poor for 9Y7F.','',
    'The original nine targets were not suitable as a new NbForge holdout: eight exact sequences and one 95% CDR3 match exist in the screened pre-weight-commit pool. The five new cases have no ≥80% H3 match in the screened structural pools. Complete NbForge/Boltz structural training manifests and distillation exposure remain unresolved; these are not proven leak-free targets.','',
    'Primary metric: IMGT 105–117 backbone RMSD after fitting framework N/CA/C/O atoms. Contact F1 uses common observed heavy atoms within 4.5 Å with sequential neighbors excluded. All 255 outputs map to the correct query and cover every observed reference atom. Endpoint labels are geometric comparisons with deposited conformations, not proof of correct apo dynamics.','',
    'Important diagnostics: Boltz-2 9VWQ ranks a 5.14 Å loop above a sampled 0.77 Å loop (rank 19); the best-of-samples metric is an oracle, not deployable accuracy. 9Y7F has 11.10–12.29 Å top-ranked error despite framework errors below 1 Å. Its experimental state is antigen-bound; these monomer predictions do not establish induced fit or flexibility. Boltz-2 misses the extra 55–109 disulfide of 9YZ8 (8.35 Å SG separation versus 2.24 Å observed). NbForge and Protenix recover all three extra pairs within the stated distance range.','',
    'Geometry limitations: NbForge 9VWQ retains 16 out-of-range peptide C–N distances (0.59–2.01 Å) after default minimization. Its unminimized diagnostic is also distorted; the primary prediction is retained and flagged. Protenix 9Y7F has a severe nonlocal heavy-atom clash. Bond distances alone do not establish disulfide chemistry; angle/torsion details are provided.','',
    'ITsFlexible evaluates internal loop and anchor-relative flexibility separately on all top-ranked models and experimental reference coordinates. Scores are not calibrated VHH probabilities and cannot be validated as flexibility from a single experimental conformer. Training/validation window screens found no ≥80% match.','',
    'Recommended next step: expand the independent target panel and calibrate ranking against H3-specific confidence, contact agreement and geometry failures before adding any prediction score to the designer. Add antigen-conditioned comparisons and alternate experimental conformers for 9Y7F; keep that separate from this monomer benchmark.','',
    '[Interactive report](report.html) · [All sample metrics](all_sample_metrics.csv) · [Top-ranked metrics](top_ranked_metrics.csv) · [Audit](training_audit.csv) · [Protocol](../PROTOCOL.md) · [Amendments](../AMENDMENTS.md)','',
    'Sources: [NbForge code and weights](https://gitlab.doc.ic.ac.uk/sormanni-lab/nbforge), [Boltz-2](https://github.com/jwohlwend/boltz), [Protenix](https://github.com/bytedance/Protenix), [ITsFlexible](https://github.com/oxpig/ITsFlexible), and the RCSB entries linked in the report.']
    (R/'REPORT.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps(summaries,indent=2));print('flexibility',flex_counts)

if __name__=='__main__':main()
