"""Length, location and charge views of the measured contact graph."""
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap
from figures import save,C1,C2,C3,FWC,INK,BLUE,SOFT,BG
from common import OUT,RESULTS

def counts():
    r=json.loads((RESULTS/'contact_atlas.json').read_text());c=r['conditional_curve'];d=pd.read_parquet(OUT/'contact_counts.parquet');fig,axs=plt.subplots(1,2,figsize=(12,6));fig.subplots_adjust(left=.07,right=.98,top=.72,bottom=.24,wspace=.3)
    fig.text(.04,.95,'CDR3 length predicts a contact range, not a required quota',fontsize=17);fig.text(.04,.89,'674 experimental domains · nonlocal residue contacts ≤4.5 Å · adjacent peptide contacts excluded',fontsize=11,color=FWC)
    ax=axs[0];rng=np.random.default_rng(20261123);ax.scatter(d.cdr3_length+rng.uniform(-.15,.15,len(d)),d.supporting_sites,s=13,color=FWC,alpha=.17,edgecolors='none');ax.fill_between(c['length'],c['p10'],c['p90'],color=BLUE,alpha=.13,label='Fitted 10th–90th percentiles');ax.plot(c['length'],c['median'],color=BLUE,lw=2.5,label='Fitted median');ax.scatter([20],[c['median'][11]],color=BLUE,s=50);ax.annotate('20-aa CDR3:\n~20 sites; range ~15–24',(20,c['median'][11]),xytext=(13,27),arrowprops={'arrowstyle':'-','color':FWC},fontsize=10);ax.set_ylim(5,32);ax.set_xlim(8.6,26.4);ax.set_xlabel('CDR3 length (amino acids)');ax.set_ylabel('Distinct contacting residues elsewhere in VHH');ax.legend(frameon=False,loc='upper left',bbox_to_anchor=(0,1.27),fontsize=10);ax.grid(axis='y',alpha=.2)
    ax=axs[1];order=['9–12','13–16','17–20','21–26'];ss={s['group']:s for s in r['summary']};x=np.arange(4);bottom=np.zeros(4)
    for key,label,color in [('framework_sites','Framework',FWC),('CDR1_sites','CDR1',C1),('CDR2_sites','CDR2',C2)]:
        vals=np.array([ss[k][key]['mean']for k in order]);ax.bar(x,vals,bottom=bottom,color=color,width=.62,label=label)
        for i,(v,b)in enumerate(zip(vals,bottom)):
            if v>=1:ax.text(i,b+v/2,f'{v:.1f}',ha='center',va='center',color='white',fontsize=10)
        bottom+=vals
    ax.set_ylim(0,25);ax.set_xticks(x,order);ax.set_xlabel('CDR3 length (amino acids)');ax.set_ylabel('Average number of contacting residues');ax.legend(frameon=False,ncol=3,loc='upper left',bbox_to_anchor=(0,1.23),fontsize=10)
    fig.text(.04,.105,'Each site is one residue outside CDR3. One CDR3 residue can contact several sites; a site can contact several CDR3 residues.',fontsize=10,color=FWC);fig.text(.04,.06,'Left: curve and range fitted to solved structures, weighted by publication/CDR3 group. Held-out median error: 2.22 sites.',fontsize=10,color=FWC);fig.text(.04,.02,'These are successful-structure observations—not minimum folding requirements, energy estimates or independent constraints.',fontsize=10,color=FWC);save(fig,'length-contact-range')

def maps():
    m=pd.read_csv(RESULTS/'contact_matrix.csv',dtype={'other_position':str});positions=['2','4','28','30','35','36','37','38','39','40','42','49','50','52','54','55','56','57','58','64','65','66','67','68','104','118','119']
    colors=[C1 if 27<=int(p)<=38 else C2 if 56<=int(p)<=65 else FWC for p in positions];labels=['9–12','13–16','17–20','21–26'];n={'9–12':118,'13–16':196,'17–20':272,'21–26':88};cmap=LinearSegmentedColormap.from_list('contact_probability',[BG,'#c1d6ed',BLUE])
    fig,axs=plt.subplots(4,1,figsize=(12,11));fig.subplots_adjust(left=.13,right=.89,top=.87,bottom=.12,hspace=.5)
    fig.text(.04,.97,'Where CDR3 contacts the rest of the VHH',fontsize=18);fig.text(.04,.93,'Rows: position along CDR3. Columns: IMGT positions outside CDR3. Darker = contact in more structures.',fontsize=11,color=FWC)
    for ax,lab in zip(axs,labels):
        sub=m[m.length_bin==lab];arr=np.array([[sub[(sub.cdr3_bin==b)&(sub.other_position==p)].fraction.iloc[0]if len(sub[(sub.cdr3_bin==b)&(sub.other_position==p)])else np.nan for p in positions]for b in range(10)]);im=ax.imshow(arr,aspect='auto',cmap=cmap,vmin=0,vmax=1,interpolation='none')
        ax.set_xticks(np.arange(len(positions)),positions);ax.tick_params(axis='x',length=0,labelsize=10);ax.set_yticks([0,4.5,9],['Start','Middle','End']);ax.tick_params(axis='y',length=0);ax.set_title(f'CDR3 length {lab} amino acids  ·  n={n[lab]}',loc='left',pad=13,fontsize=12)
        for t,col in zip(ax.get_xticklabels(),colors):t.set_color(col)
        for edge in [1.5,7.5,15.5,20.5,24.5]:ax.axvline(edge,color=BG,lw=2)
        ax.spines[['left','bottom']].set_visible(False)
    cb=fig.colorbar(im,cax=fig.add_axes([.92,.30,.016,.39]));cb.set_ticks([0,.25,.5,.75,1],labels=['0%','25%','50%','75%','100%']);cb.set_label('Domains with a contact in this cell',labelpad=8)
    fig.legend(handles=[Patch(facecolor=c,label=l)for c,l in [(C1,'CDR1 positions'),(C2,'CDR2 positions'),(FWC,'Framework positions')]],loc='lower center',bbox_to_anchor=(.5,.053),ncol=3,frameon=False)
    fig.text(.04,.025,'Ten relative CDR3 bins; denominator excludes unobserved positions. Displayed sites are a subset; full matrix is retained.',fontsize=10,color=FWC);save(fig,'contact-location-map')

def chemistry():
    r=json.loads((RESULTS/'contact_atlas.json').read_text());s=r['summary'][0];ct=s['chemistry_edge_counts'];total=sum(ct.values());order=['neither charged','one charged','histidine involved','opposite charge','like charge'];labels=['Neither residue charged','One residue charged','Histidine involved','Opposite-charge residues','Same-sign charged residues'];v=[ct[k]/total*100 for k in order]
    fig,axs=plt.subplots(1,2,figsize=(12,5.1));fig.subplots_adjust(left=.24,right=.98,top=.72,bottom=.28,wspace=.65)
    fig.text(.04,.95,'Contact chemistry is more than charge matching',fontsize=17);fig.text(.04,.89,f'{total:,} nonlocal CDR3-to-rest residue-pair contacts · 674 experimental domains',fontsize=11,color=FWC)
    ax=axs[0];ax.barh(np.arange(5),v,color=[FWC,SOFT,C2,BLUE,C3],height=.6);ax.set_yticks(np.arange(5),labels);ax.invert_yaxis();ax.set_xlim(0,90);ax.set_xlabel('Share of residue-pair contacts (%)')
    for i,x in enumerate(v):ax.text(x+1,i,f'{x:.1f}%',va='center',fontsize=10)
    ax=axs[1];vals=[s['has_ionic_contact_fraction']*100,(1-s['has_ionic_contact_fraction'])*100];ax.bar([0,1],vals,color=[BLUE,SOFT],width=.58);ax.set_ylim(0,100);ax.set_xticks([0,1],['≥1 putative\nionic contact','No such contact\nobserved']);ax.set_ylabel('Experimental VHH domains (%)')
    for i,x in enumerate(vals):ax.text(i,x+2,f'{x:.1f}%',ha='center',fontsize=11)
    fig.text(.04,.125,'Putative ionic contact: K/R versus D/E, with the charged side-chain atoms within 4.0 Å. Histidine is treated separately.',fontsize=10,color=FWC);fig.text(.04,.08,'“Neither charged” includes polar, aromatic and hydrophobic residues. Opposite charges do not automatically form a salt bridge.',fontsize=10,color=FWC);fig.text(.04,.035,'Counts do not measure energetic importance: a rare contact can still matter strongly in a particular VHH.',fontsize=10,color=FWC);save(fig,'contact-chemistry')

if __name__=='__main__':counts();maps();chemistry()
