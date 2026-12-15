"""Coverage-aware figures; masked cells are insufficient data, not zero association."""
import os,json
from pathlib import Path
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR',str(HERE.parents[1]/'.cache/matplotlib'))
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matrices import FW

def main():
 short=json.loads((HERE/'discovery_shortlist.json').read_text());min_n=.5*short['conditional_rows'];pairs=pd.read_csv(HERE/'framework_pair_mi.csv');cdr=pd.read_csv(HERE/'cdr_framework_mi.csv')
 mats=[np.full((len(FW),len(FW)),np.nan) for _ in range(2)]
 for r in pairs.itertuples():
  if r.valid_pair_records<min_n:continue
  i,j=FW.index(r.p),FW.index(r.q)
  for m,v in zip(mats,[r.pooled_mi_bits,r.conditional_mi_bits]):m[i,j]=m[j,i]=v
 for m in mats:np.fill_diagonal(m,0)
 cmap=plt.colormaps['magma'].copy();cmap.set_bad('#d9dee5')
 plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})
 fig,axes=plt.subplots(1,2,figsize=(13,6.4),layout='constrained');limit=max(.15,np.nanquantile(mats[0],.99))
 for ax,m,title in zip(axes,mats,['Pooled framework association','Within study + hallmark tetrad']):
  im=ax.imshow(m,cmap=cmap,vmin=0,vmax=limit)
  ticks=[FW.index(p) for p in [1,13,26,47,66,84,104,128]];ax.set_xticks(ticks,[FW[i] for i in ticks],fontsize=8);ax.set_yticks(ticks,[FW[i] for i in ticks],fontsize=8);ax.set(xlabel='IMGT framework position',ylabel='IMGT framework position',title=title)
  for boundary in [25.5,42.5,81.5]:ax.axvline(boundary,color='white',lw=.5,alpha=.5);ax.axhline(boundary,color='white',lw=.5,alpha=.5)
 fig.colorbar(im,ax=axes,label='Mutual information (bits; descriptive)');fig.suptitle('Discovery studies only · grey = less than 50% observed coverage',fontsize=11)
 for ext in ['png','svg']:fig.savefig(HERE/f'framework_matrices.{ext}',dpi=180)
 plt.close(fig)
 names=list(dict.fromkeys(cdr.feature));matrix=np.full((len(names),len(FW)),np.nan)
 for r in cdr.itertuples():
  if r.valid_records>=min_n:matrix[names.index(r.feature),FW.index(r.position)]=r.conditional_mi_bits
 fig,ax=plt.subplots(figsize=(14,7.5),layout='constrained');im=ax.imshow(matrix,aspect='auto',cmap=cmap);ax.set_yticks(range(len(names)),names,fontsize=8);ax.set_xticks(range(0,len(FW),5),FW[::5],fontsize=8);ax.set(xlabel='IMGT framework position',title='CDR characteristic × framework residue · within study + hallmark');fig.colorbar(im,ax=ax,label='Mutual information (bits)');fig.suptitle('Discovery only · missing positions masked · associations require study replication',fontsize=11)
 for ext in ['png','svg']:fig.savefig(HERE/f'cdr_framework_matrix.{ext}',dpi=180)
 plt.close(fig)
if __name__=='__main__':main()
