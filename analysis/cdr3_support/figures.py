"""Scientific figures from measured coordinates and saved validation outputs."""
import os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[2]/'.cache/matplotlib'))
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from common import OUT,RESULTS
from midpoint import getrows,window

C1='#158b92';C2='#ae7e08';C3='#cc3c8d';FWC='#64717a';INK='#172b36';BLUE='#1664c0';SOFT='#dde2e5';PURPLE='#7955ae';BG='#fbfcfc'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.labelcolor':INK,'text.color':INK,'axes.edgecolor':SOFT,'xtick.color':INK,'ytick.color':INK,'axes.spines.top':False,'axes.spines.right':False,'axes.facecolor':BG,'figure.facecolor':BG,'savefig.facecolor':BG,'svg.fonttype':'none'})

def save(fig,name):
    for ext in ['png','pdf','svg']:fig.savefig(RESULTS/(name+'.'+ext),dpi=180,bbox_inches='tight')
    plt.close(fig)

def midpoint_chart():
    r=json.loads((RESULTS/'midpoint_summary.json').read_text());by={s['group']:s for s in r['summary']};order=['≤12','13–16','17–20','≥21'];ss=[by[k]for k in order];x=np.arange(4)
    fig,axs=plt.subplots(1,2,figsize=(12,6.2));fig.subplots_adjust(left=.075,right=.98,top=.68,bottom=.23,wspace=.34)
    fig.text(.04,.96,'The CDR3 middle changes its contacts as the loop gets longer',size=17,weight='medium');fig.text(.04,.90,'674 unique experimental VHH domains · midpoint ±2 residues · contacts within 4.5 Å',size=11,color=FWC)
    ax=axs[0];series=[('framework',FWC,'Framework'),('CDR1',C1,'CDR1'),('CDR2',C2,'CDR2'),('self_nonlocal',C3,'Within CDR3')]
    for key,color,label in series:
        vals=np.array([s[key+'_mean_mid_fraction']for s in ss])*100;ax.plot(x,vals,'o-',color=color,lw=2.3,ms=7,label=label)
    ax.set_ylim(0,100);ax.set_yticks([0,25,50,75,100],['0%','25%','50%','75%','100%']);ax.set_xticks(x,['9–12','13–16','17–20','21–26']);ax.set_xlabel('CDR3 length (amino acids)');ax.set_ylabel('Average fraction of midpoint residues contacting');ax.grid(axis='y',alpha=.3);ax.set_title('What touches the midpoint?',loc='left',pad=15,weight='medium');ax.legend(loc='upper left',bbox_to_anchor=(0,1.45),ncol=2,frameon=False,fontsize=10)
    ax=axs[1];bottom=np.zeros(4)
    for key,color,label,hatch in [('contacting',BLUE,'≥ half touch framework',None),('mixed',SOFT,'Some, but < half touch framework',None),('detached',PURPLE,'None touch framework','//')]:
        vals=np.array([s['framework_classes'].get(key,0)/s['n']*100 for s in ss]);ax.bar(x,vals,bottom=bottom,color=color,width=.62,label=label,hatch=hatch,edgecolor=BG if hatch else'none',linewidth=0)
        for a,v,b in zip(x,vals,bottom):
            if v>12:ax.text(a,b+v/2,f'{v:.0f}%',ha='center',va='center',color=INK if key=='mixed'else'white',weight='medium')
        bottom+=vals
    ax.set_ylim(0,105);ax.set_yticks([0,25,50,75,100],['0%','25%','50%','75%','100%']);ax.set_xticks(x,[f'{lab}\nn={s["n"]}'for lab,s in zip(['9–12','13–16','17–20','21–26'],ss)]);ax.set_xlabel('CDR3 length (amino acids)');ax.set_ylabel('VHHs in each contact class');ax.set_title('How much of the middle touches framework?',loc='left',pad=15,fontsize=11,weight='medium');ax.legend(loc='upper left',bbox_to_anchor=(0,1.45),frameon=False,fontsize=9.5)
    fig.text(.04,.065,'“Within CDR3” excludes neighbours fewer than four positions apart. Categories can overlap in the left panel.',fontsize=10,color=FWC)
    fig.text(.04,.025,'Contacts describe geometry, not stabilizing energy. No extrapolation beyond 26 residues; solved structures are a selected sample.',fontsize=10,color=FWC);save(fig,'midpoint-support')

def structural_examples():
    allrows={r['instance']:r for r in getrows()};rs=[allrows[s]for s in ['pdb_00007on5-A','pdb_00004jvp-A']];df=pd.read_parquet(OUT/'midpoint_domains.parquet').set_index('instance');ref=rs[0]
    def ca(r):return {t['position']:np.array(t['xyz'])for t in r['ca_trace']}
    rc=ca(ref);fkeys=[t['position']for t in ref['ca_trace']if t['region']in ['framework','FR2']];origin=np.mean([rc[p]for p in fkeys],axis=0)
    y=(rc['104']+rc['118'])/2-origin;y/=np.linalg.norm(y)
    c1=np.mean([t['xyz']for t in ref['ca_trace']if t['region']=='CDR1'],axis=0);c2=np.mean([t['xyz']for t in ref['ca_trace']if t['region']=='CDR2'],axis=0);x=c2-c1;x-=x.dot(y)*y;x/=np.linalg.norm(x);z=np.cross(x,y);rot=np.column_stack([x*.866+z*.5,y])
    projections=[]
    for r in rs:
        cc=ca(r);common=[p for p in fkeys if p in cc];A=np.array([cc[p]for p in common]);B=np.array([rc[p]for p in common]);ac=A.mean(0);bc=B.mean(0);u,_,vt=np.linalg.svd((A-ac).T@(B-bc));R=u@vt
        if np.linalg.det(R)<0:u[:,-1]*=-1;R=u@vt
        transform=lambda v:((np.array(v)-ac)@R+bc-origin)@rot
        projections.append((np.array([transform(v['xyz'])for v in r['ca_trace']]),{v['position']:transform(v['xyz'])for v in r['cys_sg']},transform))
    allxy=np.vstack([p[0]for p in projections]);xmin,xmax=allxy[:,0].min()-6,allxy[:,0].max()+6;ymin,ymax=allxy[:,1].min()-5,allxy[:,1].max()+4
    fig=plt.figure(figsize=(11,7.3));fig.text(.04,.96,'Same CDR3 length. Same hallmark. Different placement.',fontsize=17,weight='medium');fig.text(.04,.91,'Two experimental examples · both 20 amino acids · both FERG · aligned on their frameworks',fontsize=11,color=FWC)
    for k,(r,(xy,sg,transform))in enumerate(zip(rs,projections)):
        left=.05+k*.48;ax=fig.add_axes([left,.16,.43,.62]);ax.set_xlim(xmin,xmax);ax.set_ylim(ymin,ymax);ax.set_aspect('equal');ax.axis('off')
        colors={'framework':FWC,'FR2':FWC,'CDR1':C1,'CDR2':C2,'CDR3':C3}
        for i in range(len(xy)-1):
            a,b=r['ca_trace'][i:i+2]
            if np.linalg.norm(np.array(a['xyz'])-np.array(b['xyz']))>4.5:continue
            reg=b['region'];ax.plot(xy[i:i+2,0],xy[i:i+2,1],color=colors[reg],lw=2.5 if reg in ['framework','FR2']else 3.6,alpha=.72 if reg in ['framework','FR2']else 1,solid_capstyle='round',zorder=1 if reg in ['framework','FR2']else 3)
        mids=set(df.loc[r['instance'],'mid_positions']);points=[xy[i]for i,v in enumerate(r['ca_trace'])if v['position']in mids];points=np.array(points);ax.scatter(points[:,0],points[:,1],s=38,facecolors=BG,edgecolors=INK,lw=1.2,zorder=5)
        cmap={v['position']:xy[i]for i,v in enumerate(r['ca_trace'])}
        for b in r['bonds']:
            for p in [b['a'],b['b']]:
                if p in cmap:ax.plot([cmap[p][0],sg[p][0]],[cmap[p][1],sg[p][1]],color='#ed791a',lw=1.8,zorder=4)
            p,q=sg[b['a']],sg[b['b']];ax.plot([p[0],q[0]],[p[1],q[1]],color='#ed791a',lw=3,zorder=4)
        seq=r['cdr3'];mask=window(len(seq));start=left+.035
        for j,(aa,m)in enumerate(zip(seq,mask)):
            fig.text(start+j*.018,.835,aa,fontfamily='DejaVu Sans Mono',fontsize=12,color=INK if m else C3,weight='medium'if m else'normal',bbox={'facecolor':'#e4e9eb','edgecolor':'none','pad':2}if m else None)
        label='Projecting midpoint'if k==0 else'Framework-contacting midpoint';fig.text(left+.02,.79,label,fontsize=12,weight='medium')
        q=df.loc[r['instance']];nmid=len(q.mid_positions);count=round(q.framework_mid_fraction*nmid);pdb=r['pdb'].replace('pdb_0000','').upper();fig.text(left+.02,.125,f'{pdb} · chain {r["chain"]} · {r["resolution"]:.2f} Å',fontsize=11,weight='medium');fig.text(left+.02,.085,f'{count}/{nmid} midpoint residues touch framework · reach {q.reach:.1f} Å',fontsize=10,color=FWC)
    handles=[Line2D([0],[0],color=c,lw=3,label=n)for n,c in [('CDR1',C1),('CDR2',C2),('CDR3',C3),('Framework',FWC),('Disulfide', '#ed791a')]]+[Line2D([0],[0],marker='o',color='none',markerfacecolor=BG,markeredgecolor=INK,label='Midpoint')]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.015),ncol=6,frameon=False,fontsize=10);save(fig,'midpoint-examples')

def prediction_chart():
    s=json.loads((RESULTS/'structural_summary.json').read_text());b=json.loads((RESULTS/'benchmark.json').read_text());fig,axs=plt.subplots(1,2,figsize=(12,5));fig.subplots_adjust(left=.07,right=.98,top=.74,bottom=.18,wspace=.6)
    fig.text(.04,.95,'Extra bonds mark longer loops; prediction remains imprecise',fontsize=17,weight='medium');fig.text(.04,.89,'Experimental bonds on the left · studies held out of model training on the right',fontsize=11,color=FWC)
    ax=axs[0]
    for key,color,label in [('one_bond',FWC,'One disulfide'),('two_bonds',C3,'Two disulfides')]:
        q=s[key];xs=np.arange(5,27);ys=[q['length_counts'].get(str(x),0)/q['n']*100 for x in xs];ax.plot(xs,ys,color=color,lw=2,drawstyle='steps-mid',label=f'{label} · n={q["n"]}');ax.axvline(q['mean'],color=color,ls=':',lw=1.2);ax.text(q['mean']+.2,16.5 if key=='one_bond'else 14.5,f'Mean {q["mean"]:.1f}',color=color,fontsize=10)
    ax.set_ylim(0,19);ax.set_xlabel('CDR3 length (amino acids)');ax.set_ylabel('Fraction of each bond group (%)');ax.legend(frameon=False,loc='upper left',bbox_to_anchor=(0,1.24),fontsize=10);ax.grid(axis='y',alpha=.25)
    ax=axs[1];keys=['baseline','loop_lengths','cdr2','cdr1','cdr12_joint','cdr12_cys','all_support'];labels=['No sequence features','CDR1/2 lengths only','CDR2 sequence','CDR1 sequence','CDR1 + CDR2','Loops + external cysteines','Framework + loops'];colors=[SOFT,SOFT,C2,C1,BLUE,BLUE,BLUE];vals=[b[k]['macro']['mae']for k in keys]
    ax.barh(np.arange(len(keys)),vals,color=colors,height=.62);ax.set_yticks(np.arange(len(keys)),labels);ax.invert_yaxis();ax.set_xlim(0,4.3);ax.set_xlabel('Mean absolute error (amino acids) ↓');ax.grid(axis='x',alpha=.2);ax.set_axisbelow(True)
    for i,v in enumerate(vals):ax.text(v+.05,i,f'{v:.2f}',va='center',fontsize=10)
    fig.text(.04,.065,'One/two groups require canonical + fully observed disulfide geometry; sequence counts alone are insufficient.',fontsize=10,color=FWC);fig.text(.04,.025,'Prediction: 353,200 representatives; 13 research programmes weighted equally. CDR3 itself is excluded from every length predictor.',fontsize=10,color=FWC);save(fig,'support-length-benchmark')

if __name__=='__main__':midpoint_chart();structural_examples();prediction_chart()
