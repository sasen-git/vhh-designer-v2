"""Export the verified VHH reference alignment as two readable vector pages."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.backends.backend_pdf import PdfPages

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=ROOT/'output/pdf';OUT.mkdir(parents=True,exist_ok=True)
D=json.loads((HERE/'results/vhh17/alignment.json').read_text())
base=next(r for r in D['references'] if r['name']=='IGHV3S65*01')
rows=[base]+[r for r in D['references'] if r is not base]
REG={'FR1':'#e9edf1','CDR1':'#caeae9','FR2':'#e9edf1','CDR2':'#ffe0be','FR3':'#e9edf1'}
INK='#192b39';MUTED='#64727b';DIFF='#ead5ef';T='#235bc4';V='#7e3da6'
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'ps.fonttype':42})

def figure(variable):
    cols=[c for c in D['columns'] if not variable or c['variable']]
    n=len(cols);fig,ax=plt.subplots(figsize=(20,9.8));fig.patch.set_facecolor('white')
    ax.set_position([.035,.16,.935,.65]);left=11 if not variable else 5.5
    ax.set_xlim(-left,n+5);ax.set_ylim(18.0,-3.9);ax.axis('off')
    fig.text(.035,.945,'17 alpaca VHH germline references',fontsize=23,color=INK,weight='medium')
    fig.text(.035,.906,('Variable positions only' if variable else 'Complete comparable V region')+'  |  IMGT numbering  |  baseline: IGHV3S65*01',fontsize=13,color=INK)
    fig.text(.035,.868,'65 / 96 occupied sites identical in all 17    |    31 variable sites    |    pairwise identity: 79.2-99.0%',fontsize=12,color=MUTED)
    start=0
    while start<n:
        end=start+1
        while end<n and cols[end]['region']==cols[start]['region']:end+=1
        r=cols[start]['region'];ax.add_patch(Rectangle((start-.5,-3.8),end-start,.75,facecolor=REG[r],edgecolor='none'))
        ax.text((start+end-1)/2,-3.43,r,ha='center',va='center',fontsize=11,color=INK)
        start=end
    ax.text(-left,-2.4,'IMGT position',fontsize=9,color=MUTED,va='center')
    ax.text(-left,-1.55,'Tetrad',fontsize=9,color=INK,va='center')
    ax.text(-left,-.93,'Vernier',fontsize=9,color=INK,va='center')
    for i,c in enumerate(cols):
        ax.text(i,-2.4,str(c['position']),ha='center',va='center',fontsize=9 if variable else 7.7,rotation=0 if variable else 90,color=INK)
        for k,y,color,symbol in [('tetrad',-1.55,T,'T'),('vernier',-.93,V,'V')]:
            if c[k]:
                ax.add_patch(Rectangle((i-.42,y-.25),.84,.5,facecolor=color,alpha=.16,edgecolor='none'))
                ax.text(i,y,symbol,ha='center',va='center',color=color,fontsize=8)
    ax.text(n+1,-1.1,'Tetrad',ha='left',va='center',fontsize=10,color=INK)
    for y,r in enumerate(rows):
        ax.text(-left,y,r['name'],ha='left',va='center',fontsize=11,color=INK,weight='medium' if y==0 else 'normal')
        ax.text(n+1,y,r['tetrad'],ha='left',va='center',fontsize=11,fontfamily='DejaVu Sans Mono',color=INK)
        for i,c in enumerate(cols):
            aa=r['aligned'][c['position']-1];same=aa==base['aligned'][c['position']-1]
            fill='#e6ebf0' if y==0 else DIFF if not same else None
            if fill:ax.add_patch(Rectangle((i-.46,y-.38),.92,.76,facecolor=fill,edgecolor='none'))
            label=aa if y==0 or not same else '.'
            if aa=='-':label='-'
            ax.text(i,y,label,ha='center',va='center',fontsize=10.5 if variable else 9,fontfamily='DejaVu Sans Mono',color=INK if y==0 or not same else '#849099')
        if y==0:ax.plot([-.5,n-.5],[.5,.5],color='#b7c0c7',lw=.7)
    fig.text(.035,.116,'Purple cells: different from the baseline    . = identical amino acid    - = alignment gap    T/V = selected position sets',fontsize=10,color=INK)
    fig.text(.035,.087,'V references only: CDR3 and FR4 excluded. Shared gaps omitted; one-sided gaps count as differences in pairwise identity.',fontsize=10,color=MUTED)
    fig.text(.035,.061,'Sources: Wang et al. 2024, supplementary Table S3 (doi:10.3389/fimmu.2024.1447212); IMGT alpaca IGHV snapshot, 21 Nov 2026.',fontsize=9,color=MUTED)
    fig.text(.035,.035,'Project vernier set: 2, 4, 41, 47, 52, 66, 67, 68, 69, 71, 76, 78, 82, 87, 89, 91, 94. Tetrad: 42, 49, 50, 52. All references are *01 alleles.',fontsize=9,color=MUTED)
    fig.text(.97,.035,'1 / 2' if variable else '2 / 2',ha='right',fontsize=9,color=MUTED)
    return fig

with PdfPages(OUT/'vhh-17-germline-alignment.pdf') as pdf:
    for variable in [True,False]:
        f=figure(variable);pdf.savefig(f);plt.close(f)
print(OUT/'vhh-17-germline-alignment.pdf')
