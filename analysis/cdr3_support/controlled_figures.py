"""Exportable figures with distinct definitions and direct denominators."""
import json,os
from pathlib import Path
os.environ.setdefault("MPLCONFIGDIR",str(Path(__file__).resolve().parents[2]/".cache/matplotlib"))
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from figures import plt,C1,C2,C3,FWC,INK,BLUE,SOFT,BG
from controlled_common import DEST,RES,BIO
from controlled_maps import LABELS,length_bin

SITE_COLORS={'42':'#7541a5','52':'#dd7800','55':'#20874b','57':'#0078c2','66':'#d33870'}
BIO_COLORS={'positive':'#2472c8','negative':'#d3463b','aromatic':'#8b55a7','aliphatic':'#b08b4d','polar':'#249e93','cysteine':'#e4b91e','glycine':'#9ba7b0','proline':'#d46b9b','histidine':'#3f535e','unknown':'#dddddd'}
def save(fig,name):
    for ext in ['png','pdf','svg']:fig.savefig(RES/(name+'.'+ext),dpi=180,bbox_inches='tight')
    plt.close(fig)
def region_color(p):return C1 if 27<=int(p)<=38 else C2 if 56<=int(p)<=65 else FWC

def anchors():
    s=pd.read_csv(RES/'stem_contact_positions.csv',dtype={'position':str});positions=['2','4','36','37','38','39','40','42','52','55','57','66','104','118'];stems=['N1','N2','N3','C3','C2','C1'];mat=s.pivot(index='stem',columns='position',values='contact_frequency').reindex(index=stems,columns=positions).fillna(0).to_numpy();fig=plt.figure(figsize=(12,8.6));gs=fig.add_gridspec(2,2,left=.13,right=.9,top=.79,bottom=.18,height_ratios=[1.5,1],hspace=.6,wspace=.5);ax=fig.add_subplot(gs[0,:]);im=ax.imshow(mat,cmap='Blues',vmin=0,vmax=1,aspect='auto');ax.set_xticks(range(len(positions)),positions);ax.set_yticks(range(6),['First 1','First 2','First 3','Last −3','Last −2','Last −1']);ax.tick_params(length=0);ax.set_xlabel('Outside position (IMGT)',labelpad=9)
    for t,p in zip(ax.get_xticklabels(),positions):t.set_color(region_color(p))
    for i in range(6):
        for j in range(len(positions)):
            if mat[i,j]>=.1:ax.text(j,i,f'{mat[i,j]*100:.0f}',ha='center',va='center',fontsize=10,color='white'if mat[i,j]>.57 else INK)
    ax.axhline(2.5,color=BG,lw=5);cb=fig.colorbar(im,cax=fig.add_axes([.925,.48,.014,.28]));cb.set_ticks([0,.5,1],labels=['0%','50%','100%']);cb.set_label('Structures with this contact',fontsize=10)
    fig.text(.04,.96,'A conserved base, with extra contacts along longer loops',fontsize=18,weight='medium');fig.text(.04,.913,'674 unique experimental VHHs · first and last three CDR3 residues · nonlocal contacts within 4.5 Å',fontsize=11,color=FWC)
    fig.text(.13,.85,'CDR3:   First 1 — First 2 — First 3    · · · variable interior · · ·    Last −3 — Last −2 — Last −1',fontsize=12,color=C3)
    z=pd.read_csv(RES/'contact_growth_by_zone.csv');ax=fig.add_subplot(gs[1,0])
    for field,label,col in [('N_stem_partners','First three','#7541a5'),('C_stem_partners','Last three',C3),('interior_partners','Interior',BLUE)]:
        v=z[z.contact_zone==field].set_index('length_bin').reindex(LABELS).mean_edges;ax.plot(range(4),v,'o-',color=col,label=label,lw=2.5)
    ax.set_xticks(range(4),LABELS,fontsize=10);ax.set_ylabel('Mean residue-pair contacts');ax.set_xlabel('CDR3 length');ax.set_ylim(0,30);ax.legend(frameon=False,fontsize=9,ncol=3,loc='upper left',bbox_to_anchor=(-.1,1.22));ax.grid(axis='y',alpha=.2)
    ax=fig.add_subplot(gs[1,1]);ax.axis('off');ax.text(0,1,'Why the locations persist',fontsize=13,weight='medium',va='top');ax.text(0,.76,'First 1 → position 40: 100%\nFirst 2 → position 38: 99%\nFirst 3 → position 38: 99%',fontsize=12,linespacing=1.8,va='top');ax.text(0,.2,'93–100% of these three contacts have\nbackbone atoms as the closest pair.',fontsize=10,color=FWC,va='top')
    fig.legend(handles=[Patch(facecolor=c,label=l)for c,l in [(C1,'CDR1'),(C2,'CDR2'),(FWC,'Framework')]],ncol=3,loc='lower center',bbox_to_anchor=(.5,.065),frameon=False)
    fig.text(.04,.035,'Percentages use observed outside positions as denominators. Backbone proximity does not by itself establish a hydrogen bond.',fontsize=10,color=FWC);save(fig,'conserved-stem-contacts')

def growth():
    p=pd.read_parquet(DEST/'site_observations.parquet');p['length_bin']=p.length.map(length_bin);t=pd.read_csv(RES/'position_trends.csv',dtype={'position':str});fig,axs=plt.subplots(1,3,figsize=(13,6));fig.subplots_adjust(left=.07,right=.98,top=.69,bottom=.27,wspace=.32);fig.text(.04,.95,'The clearest growth is at positions 57 and 66',fontsize=18);fig.text(.04,.9,'Raw curves below; statistical conclusions account for study, species and candidate-masked V/J ancestry proxies.',fontsize=11,color=FWC)
    for ax,outcome,title,scale,ylim in zip(axs,['any_contact','partner_count','partner_fraction'],['Does this site touch CDR3?','How many CDR3 partners?','What fraction of CDR3?'],[100,1,100],[(0,105),(0,5.5),(0,30)]):
        for pos,col in SITE_COLORS.items():
            g=p[p.position==pos].groupby('length_bin')[outcome].mean().reindex(LABELS)*scale;ax.plot(range(4),g,'o-',color=col,lw=2.2,ms=5,label=pos)
        ax.set_xticks(range(4),LABELS,fontsize=10);ax.set_xlabel('CDR3 length');ax.set_ylim(*ylim);ax.set_title(title,loc='left',fontsize=12,pad=13);ax.grid(axis='y',alpha=.2)
    axs[0].set_ylabel('Structures with contact (%)');axs[1].set_ylabel('Mean distinct partner residues');axs[2].set_ylabel('Eligible CDR3 residues contacted (%)')
    fig.legend(handles=[Line2D([],[],color=c,lw=3,label=f'IMGT {p}')for p,c in SITE_COLORS.items()],ncol=5,loc='upper left',bbox_to_anchor=(.055,.84),frameon=False)
    fig.text(.04,.15,'After multiple-testing correction: 52 gains contact probability; 55 gains partners; 57 and 66 gain both.',fontsize=11);fig.text(.04,.105,'Only 57 also passes the primary per-residue fraction test. Its fraction result is weaker at 4 Å and after CDR3 deduplication.',fontsize=10,color=FWC);fig.text(.04,.06,'42 is already near saturation. 52 weakens after also controlling its amino-acid identity; 55 is less robust to sensitivity checks.',fontsize=10,color=FWC);fig.text(.04,.015,'All 107 eligible positions × 3 outcomes were tested. These are associations among solved structures, not minimum folding requirements.',fontsize=10,color=FWC);save(fig,'length-contact-followup')

def amino_acids():
    c=pd.read_csv(RES/'site_composition.csv',dtype={'position':str});c=c[c.kind=='aa'];fig,axs=plt.subplots(5,2,figsize=(13,10));fig.subplots_adjust(left=.12,right=.98,top=.85,bottom=.16,wspace=.32,hspace=.66);fig.text(.04,.965,'Which amino acids occupy the more-contacted sites?',fontsize=18);fig.text(.04,.925,'Letters identify amino acids; colours identify biochemical classes. These frequency comparisons are descriptive.',fontsize=11,color=FWC)
    for i,pos in enumerate(SITE_COLORS):
        g=c[c.position==pos].copy();g['order']=g.value.map(lambda a:list(BIO_COLORS).index(BIO.get(a,'unknown')));g=g.sort_values(['order','value'])
        for j,groups in enumerate([['short','long'],['no_contact','contact']]):
            ax=axs[i,j];left=np.zeros(2)
            for row in g.itertuples():
                vals=np.array([getattr(row,k+'_frequency')for k in groups])*100;ax.barh([1,0],vals,left=left,color=BIO_COLORS[BIO.get(row.value,'unknown')],height=.65,edgecolor=BG,lw=.7)
                for y,v,l in zip([1,0],vals,left):
                    if v>=5.8:ax.text(l+v/2,y,row.value,ha='center',va='center',fontsize=10,color='white'if BIO.get(row.value)not in ['cysteine','glycine']else INK,weight='bold')
                left+=np.nan_to_num(vals)
            den=[int(g[k+'_denominator'].iloc[0])for k in groups];labels=['9–16 aa','17–26 aa']if j==0 else['No contact','Contact'];ax.set_yticks([1,0],[f'{v} · n={n}'for v,n in zip(labels,den)],fontsize=9);ax.set_xlim(0,100);ax.set_xticks([0,50,100],['0%','50%','100%']);ax.tick_params(length=0,labelsize=9);ax.spines[['left','bottom']].set_visible(False);ax.set_title(f'IMGT {pos}  ·  '+('loop length'if j==0 else'contact status'),loc='left',fontsize=11,color=SITE_COLORS[pos],pad=8)
    fig.legend(handles=[Patch(facecolor=c,label=l.title())for l,c in BIO_COLORS.items()],ncol=5,loc='lower center',bbox_to_anchor=(.5,.055),frameon=False,fontsize=10);fig.text(.04,.018,'No-contact position 42 has only nine observations. Histidine is separate because its charge depends on its environment.',fontsize=10,color=FWC);save(fig,'site-amino-acid-frequencies')

def maps():
    d=pd.read_csv(RES/'normalized_contact_maps.csv',dtype={'position':str});positions=['2','4','28','35','36','37','38','39','40','42','50','52','55','56','57','58','64','66','104','118'];fig,axs=plt.subplots(4,2,figsize=(13,11));fig.subplots_adjust(left=.08,right=.91,top=.84,bottom=.13,hspace=.52,wspace=.18);fig.text(.04,.97,'Stable positions remain after correcting the colour scale',fontsize=18);fig.text(.04,.93,'A longer loop places more residues in each relative bin. The right column gives each eligible residue equal opportunity.',fontsize=11,color=FWC);fig.text(.08,.875,'Any contact in the bin',fontsize=13,weight='medium');fig.text(.53,.875,'Contact fraction per residue in the bin',fontsize=13,weight='medium')
    for i,lab in enumerate(LABELS):
        for j,field in enumerate(['any_contact','per_residue_contact']):
            ax=axs[i,j];a=d[d.length_bin==lab].pivot(index='relative_bin',columns='position',values=field).reindex(index=range(10),columns=positions);im=ax.imshow(a,cmap='Blues',vmin=0,vmax=1,aspect='auto');ax.set_title('CDR3 '+lab+' aa',loc='left',fontsize=11,pad=10);ax.set_yticks([0,4.5,9],['Start','Middle','End']if j==0 else['','','']);ax.set_xticks(range(len(positions)),positions,fontsize=8);ax.tick_params(length=0)
            for t,p in zip(ax.get_xticklabels(),positions):t.set_color(region_color(p))
    cb=fig.colorbar(im,cax=fig.add_axes([.94,.32,.013,.36]));cb.set_ticks([0,.25,.5,.75,1],labels=['0%','25%','50%','75%','100%']);fig.text(.04,.065,'Columns: IMGT positions outside CDR3. Rows: ten equal relative CDR3 bins. Both columns use the same 0–100% scale.',fontsize=10,color=FWC);fig.text(.04,.025,'Each domain has equal weight. Bins without eligible residues are omitted. Fixed first/last-offset maps are also included in the data tables.',fontsize=10,color=FWC);save(fig,'normalized-contact-map')

def prediction():
    j=json.loads((RES/'stem_prediction.json').read_text())['framework_class'];m=pd.read_csv(RES/'stem_motifs.csv');ab=pd.read_csv(RES/'end_position_ablation.csv');fig=plt.figure(figsize=(13.3,6.6));gs=fig.add_gridspec(1,3,left=.16,right=.98,top=.70,bottom=.25,wspace=.65,width_ratios=[1.1,1.1,1]);fig.text(.04,.96,'End residues help predict placement; exact rules remain unconfirmed',fontsize=17);fig.text(.04,.91,'499 contacting/detached midpoint examples · publication-or-PDB/CDR3-group holdouts · species and V/J ancestry proxies included',fontsize=10.5,color=FWC)
    ax=fig.add_subplot(gs[0,0]);keys=['ancestry','ancestry_N','ancestry_C','ancestry_both','ancestry_pairs'];vals=[j['scores'][k]['auc']for k in keys];ax.barh(range(5),np.array(vals)-.5,left=.5,color=[FWC,C1,C2,C3,BLUE],height=.6);ax.set_yticks(range(5),['Baseline','+ first three','+ last three','+ both ends','+ end pairs'],fontsize=10);ax.invert_yaxis();ax.set_xlim(.5,.91);ax.set_xlabel('Held-out AUC');ax.set_title('Predictive signal',loc='left',fontsize=12,pad=14)
    for i,v in enumerate(vals):ax.text(v+.012,i,f'{v:.3f}',fontsize=10,va='center')
    ax=fig.add_subplot(gs[0,1]);patterns=['N1=A','N1=N & C1=Y','N1=A & N3=T','C2=D & C1=Y'];names=['First 1 = A','First 1=N, last 1=Y','First 1=A, first 3=T','Last 2=D, last 1=Y']
    for i,pattern in enumerate(patterns):
        q=m[m.pattern==pattern].iloc[0];ax.scatter(q.raw_risk_difference*100,i-.1,color=SOFT,edgecolor=FWC,s=35);ax.errorbar(q.adjusted_effect*100,i+.12,xerr=[[100*(q.adjusted_effect-q.adjusted_low)],[100*(q.adjusted_high-q.adjusted_effect)]],fmt='o',color=BLUE,ms=4,capsize=3)
    ax.set_yticks(range(4),names,fontsize=9);ax.invert_yaxis();ax.axvline(0,color=FWC,lw=.7);ax.set_xlim(-90,85);ax.set_xlabel('Change in contacting probability\n(percentage points)',fontsize=10);ax.set_title('Illustrative motifs: none confirmed',loc='left',fontsize=11,pad=14);ax.legend(handles=[Line2D([],[],marker='o',color='none',markerfacecolor=SOFT,markeredgecolor=FWC,label='Raw'),Line2D([],[],marker='o',color=BLUE,label='Adjusted ±95% CI')],loc='upper left',bbox_to_anchor=(-.05,1.30),frameon=False,fontsize=8,ncol=2)
    ax=fig.add_subplot(gs[0,2]);v=ab.brier_increase_when_removed.to_numpy();ax.barh(range(6),v,color=[C1]*3+[C2]*3,height=.6);ax.set_yticks(range(6),['First 1','First 2','First 3','Last −3','Last −2','Last −1'],fontsize=10);ax.invert_yaxis();ax.axvline(0,color=FWC,lw=.7);ax.set_xlabel('Prediction error added\nwhen position is removed',fontsize=10);ax.set_title('Which ends add information?',loc='left',fontsize=11,pad=14);ax.ticklabel_format(axis='x',style='sci',scilimits=(0,0))
    fig.text(.04,.13,'Six end residues improve Brier error by 0.0197 (group-bootstrap 95% interval 0.0113–0.0282). Pair interactions add uncertain benefit.',fontsize=10,color=FWC);fig.text(.04,.08,'None of 184 eligible motif tests survives correction. Strict study × ancestry × length-bin matches offer at most three informative studies.',fontsize=10,color=FWC);fig.text(.04,.03,'“Contacting” describes the CDR3 midpoint touching framework. It is not a universal folded-back/extended angle classification.',fontsize=10,color=FWC);save(fig,'stem-prediction-controls')

if __name__=='__main__':anchors();growth();amino_acids();maps();prediction()
