"""Publication-style figures and an offline, interactive evidence report."""
from pathlib import Path
import json,re,html
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
H=Path(__file__).resolve().parent;R=H/'results';F=R/'figures';F.mkdir(exist_ok=True)
P=pd.read_csv(R/'estimates.csv'); A=json.load(open(R/'structure_assets.json'))
COL={'neither charged':'#087e8b','one charged':'#d27810','histidine involved':'#7754b8','opposite charge':'#c73576','like charge':'#66717e'}
REG={'framework':'#a7b0bc','CDR1':'#009f9d','CDR2':'#2865db','CDR3':'#d63b85'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#243946','text.color':'#172f3c','axes.edgecolor':'#c8d1d8','xtick.color':'#526874','ytick.color':'#526874','figure.facecolor':'#fafbf9','axes.facecolor':'#fafbf9'})
def row(site,stage,out):return P[P.site.eq(site)&P.stage.eq(stage)&P.outcome.eq(out)].iloc[0]
def save(fig,name):
    fig.savefig(F/(name+'.svg'),bbox_inches='tight');fig.savefig(F/(name+'.png'),bbox_inches='tight',dpi=170);plt.close(fig)
def point(ax,r,y,col,label=None):
    if not r.estimable:return
    ax.plot([r.low,r.high],[y,y],color=col,lw=2.3,alpha=.8)
    ax.scatter([r.effect],[y],s=75,facecolor=col if r.inferential else '#fafbf9',edgecolor=col,lw=2,zorder=4,label=label)
def header(fig,title,sub):
    fig.suptitle(title,x=.03,y=1.03,ha='left',fontsize=20,fontweight='bold');fig.text(.03,.955,sub,ha='left',fontsize=10,color='#526874')
def main():
    fig,axs=plt.subplots(1,2,figsize=(12.8,4.3));
    for ax,site in zip(axs,[57,66]):
        q=pd.read_csv(R/f'cohort_{site}.csv');n=len(q);positive=int(q.any_contact.gt(0).sum());zero=n-positive
        ax.barh([1,0],[positive,zero],color=['#2865db','#a7b0bc'],height=.55)
        for y,v in zip([1,0],[positive,zero]):ax.text(v+3,y,f'{v} / {n}',va='center',fontweight='bold')
        ax.set_yticks([1,0],['Contact present','No contact']);ax.set_xlim(0,210);ax.set_ylim(-.6,1.6);ax.set_xlabel('Experimental VHH domains');ax.set_title(f'IMGT {site}',fontweight='bold',pad=12)
    header(fig,'The comparison keeps VHHs with no contact','Same 262 informative domains and 96 publication strata at each site; original controls retained.')
    fig.tight_layout(rect=[0,0,1,.99],w_pad=4);save(fig,'01_cohort')
    fig,axs=plt.subplots(1,2,figsize=(13,5.1),sharex=True)
    for ax,site in zip(axs,[57,66]):
        for y,c in enumerate(COL):
            v=row(site,'primary',c+'|count');point(ax,v,4-y,COL[c]);ax.text(.87,4-y,f'{v.effect:+.3f}',va='center',fontsize=10)
        ax.axvline(0,color='#b7c2c9',lw=1);ax.set_yticks(range(5),list(COL)[::-1]);ax.set_xlim(-.12,1.02);ax.set_title(f'IMGT {site}',fontweight='bold',pad=14);ax.set_xlabel('Change in partner count per +4 CDR3 residues');ax.grid(axis='x',alpha=.15)
    header(fig,'Most of the count increase is in nonionic contacts','Adjusted estimates with pointwise 95% intervals. Hollow = inadequate independent outcome support.')
    fig.text(.03,-.03,'Neither-charged count: +0.411 at 57; +0.441 at 66. Neither passes BH across the 36 primary tests.\n“Neither charged” includes polar residues; “one charged” is not an opposite-charge salt bridge.',fontsize=10)
    fig.tight_layout(rect=[0,.04,1,.99],w_pad=3);save(fig,'02_chemistry_counts')
    fig,axs=plt.subplots(1,2,figsize=(12.8,4.8),sharex=True)
    for ax,site in zip(axs,[57,66]):
        for y,stage,col in [(1,'primary','#087e8b'),(0,'opportunity','#d27810')]:
            v=row(site,stage,'neither charged|count');point(ax,v,y,col);ax.text(.77,y,f'{v.effect:+.2f}',va='center',fontweight='bold')
        ax.axvline(0,color='#b7c2c9');ax.set_yticks([1,0],['Original controls','+ eligible partners\nby loop zone']);ax.set_ylim(-.6,1.6);ax.set_xlim(-.58,.91);ax.set_xlabel('Change in neither-charged partners per +4 residues');ax.set_title(f'IMGT {site}',fontweight='bold',pad=12);ax.grid(axis='x',alpha=.15)
    header(fig,'More eligible partners may explain part of the pattern','After conditioning on composition/opportunity, the residual length effects are small and uncertain.')
    fig.text(.03,-.03,'Intervals cross zero after opportunity adjustment. This is not a mediation estimate or proof that geometry is irrelevant.\nThe adjusted model asks a different question: length variation at fixed counts of eligible partners in each loop zone.',fontsize=10)
    fig.tight_layout(rect=[0,.03,1,.99],w_pad=3);save(fig,'03_opportunity')
    fig,axs=plt.subplots(1,2,figsize=(13.4,5),sharex=True)
    types=['site BB / loop BB','site BB / loop SC','site SC / loop BB','site SC / loop SC']
    for ax,site in zip(axs,[57,66]):
        for y,c in enumerate(types):point(ax,row(site,'atom',c+'|count'),3-y,'#2865db' if 'site SC' in c else '#9a6b22')
        ax.axvline(0,color='#b7c2c9');ax.set_yticks(range(4),[t.replace('site','57/66').replace('loop','CDR3') for t in types[::-1]]);ax.set_xlim(-.15,.92);ax.set_xlabel('Change in partner count per +4 residues');ax.set_title(f'IMGT {site}',fontweight='bold',pad=12);ax.grid(axis='x',alpha=.15)
    header(fig,'At 66, the clearest atom-level lead involves both sidechains','BB = backbone; SC = sidechain. Classification uses the closest pair of atoms, not an energy calculation.')
    fig.text(.03,-.025,'66 sidechain–sidechain count: +0.520 [0.216, 0.824]; BH q=0.025, BY q=0.094 (24 secondary tests).\nThis supports a follow-up hypothesis; it does not show that tyrosine specifically causes the length effect.',fontsize=10)
    fig.tight_layout(rect=[0,.03,1,.99],w_pad=3);save(fig,'04_atoms')
    fig,axs=plt.subplots(1,2,figsize=(12.8,5.3),sharex=True)
    stages=['primary','cutoff4','cutoff5','no_extra','complete_heavy','strict_ancestry'];names=['Original','4 Å cutoff','5 Å cutoff','No extra disulfide','Complete heavy atoms','Exact V/J × study strata']
    for ax,site in zip(axs,[57,66]):
        for y,stage in enumerate(stages):point(ax,row(site,stage,'neither charged|count'),5-y,'#087e8b' if stage=='primary' else '#728d98')
        ax.axvline(0,color='#b7c2c9');ax.set_yticks(range(6),names[::-1]);ax.set_xlim(-.12,1.12);ax.set_xlabel('Change in neither-charged partners per +4 residues');ax.set_title(f'IMGT {site}',fontweight='bold',pad=12);ax.grid(axis='x',alpha=.15)
    header(fig,'Direction is stable; strength depends on definition and cohort','Sensitivity checks cannot substitute for a failed primary test. Complete-atom cohorts: 244 at 57; 242 at 66.')
    fig.tight_layout(rect=[0,0,1,.99],w_pad=3);save(fig,'05_sensitivity')
    fig,axs=plt.subplots(1,2,figsize=(12.8,4.5),sharex=True)
    for ax,site in zip(axs,[57,66]):
        for y,c in [(2,'all'),(1,'neither charged'),(0,'opposite charge')]:point(ax,row(site,'baseline' if c=='all' else 'primary',c+'|any'),y,'#526874' if c=='all' else COL[c])
        ax.axvline(0,color='#b7c2c9');ax.set_yticks([2,1,0],['Any contact (E22)','Neither charged','Opposite charge']);ax.set_xlim(-5,44);ax.set_xlabel('Percentage-point change per +4 CDR3 residues');ax.set_title(f'IMGT {site}',fontweight='bold',pad=12)
    header(fig,'At 57, the recurring signal is primarily nonionic contact presence','Neither-charged presence at 57: +24.3 points [9.6, 39.1]; BH q=0.030, BY q=0.125.')
    fig.text(.03,-.03,'No new chemistry-specific primary test passes BY correction. The charged-57 estimate has only two active event publications;\nits narrow model interval is not a defensible equivalence bound or evidence that charged contacts have no energetic effect.',fontsize=10)
    fig.tight_layout(rect=[0,.02,1,.99],w_pad=3);save(fig,'06_contact_presence')
    # A scientific static view of the actual apo coordinates; all labels are IMGT.
    asset=next(a for a in A if a['title']=='5LZ0-B');fig=plt.figure(figsize=(12.8,6.2));ax=fig.add_subplot(121,projection='3d');trace=[r for r in asset['residues'] if r['xyz'] is not None]
    for a,b in zip(trace[:-1],trace[1:]):
        xyz=np.array([a['xyz'],b['xyz']]);ax.plot(*xyz.T,c=REG[b['region']],lw=3,alpha=.95)
    for c in asset['contacts']:
        xyz=np.array([c['start'],c['end']]);ax.plot(*xyz.T,c='#d27810',lw=3,ls='--')
    for pos in ['57','66','110','112C']:
        r=next(r for r in trace if r['imgt']==pos);xyz=np.array(r['xyz']);ax.scatter(*xyz,s=55,c='#172f3c');ax.text(*(xyz+np.array([1,1,1])),r['aa']+pos,fontsize=10,fontweight='bold')
    ax.view_init(elev=15,azim=20);ax.set_axis_off();ax.set_box_aspect((1,1,1.25),zoom=1.2);ax.set_title('Experimental backbone trace • 5LZ0-B',fontsize=12,pad=-10)
    ax.legend(handles=[Line2D([0],[0],color=c,lw=3,label=n) for n,c in REG.items()],loc='lower center',ncol=4,fontsize=8,frameon=False,bbox_to_anchor=(.5,-.04))
    ax2=fig.add_subplot(122);g=pd.read_csv(R/'candidate_geometry.csv');g=g[g.instance.str.contains('5lz0|6ey0')];cases=g.instance.drop_duplicates().tolist()
    for contact,col in [('S57–G110','#2865db'),('Y66–L112C','#d27810')]:
        v=g[g.contact.eq(contact)].set_index('instance').loc[cases];ax2.plot(range(6),v.distance,'o-',c=col,lw=2,label=contact)
    ax2.axhline(4.5,c='#a7b0bc',ls='--',lw=1);ax2.set_xticks(range(6),['A','B','E','F','G','H']);ax2.set_xlabel('5LZ0, no antigen        6EY0, antigen bound');ax2.set_ylabel('Closest heavy-atom distance (Å)');ax2.set_ylim(2.35,4.7);ax2.legend(frameon=False);ax2.set_title('Same sequence, six crystal-chain observations',fontsize=12)
    header(fig,'A concrete alternative: the PorM_01 nonionic contact network','Y66–L112C persists without and with antigen; S57 contacts the backbone oxygen of G110 nearby.')
    fig.text(.03,-.02,'These are repeated observations of one sequence, not six independent VHHs. The apo contact is near the 4 Å cutoff.\nDistances are geometric; hydrogen bonds, energetic coupling and solution persistence remain experimental questions.',fontsize=10)
    fig.tight_layout(rect=[0,.03,1,.99],w_pad=2);save(fig,'07_target')
    # Standalone report; figures and data are embedded, no network dependency.
    def svg(name):return (F/(name+'.svg')).read_text().split('<svg',1)[1].join(['<svg',''])
    cards=''.join(f'<figure>{svg(n)}<a download href="figures/{n}.svg">Download figure</a></figure>' for n in ['01_cohort','06_contact_presence','02_chemistry_counts','03_opportunity','04_atoms','05_sensitivity','07_target'])
    template=(H/'template.html').read_text();data={'structures':A,'estimates':json.loads(P.to_json(orient='records'))}
    output=template.replace('@@FIGURES@@',cards).replace('@@DATA@@',json.dumps(data,ensure_ascii=False).replace('</','<\\/'))
    (R/'report.html').write_text(output)
    print('Saved seven SVG/PNG figures and offline report')
if __name__=='__main__':main()
