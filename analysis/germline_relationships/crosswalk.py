"""Descriptive crosswalk; inferred ancestry is not a compatibility assay."""
import json,re,hashlib,os
from pathlib import Path
import antpack,numpy as np,pandas as pd
os.environ.setdefault('MPLCONFIGDIR','/tmp/vhh-germline-mplconfig')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

ROOT=Path(__file__).resolve().parents[2];OUT=Path(__file__).resolve().parent/'results';OUT.mkdir(exist_ok=True)
D=ROOT/'data_library/derived/cdr3-support-v1/residue_switches'
VERNIER=[2,4,41,47,52,66,67,68,69,71,76,78,82,87,89,91,94]
AA='ACDEFGHIKLMNPQRSTVWY'
FOCUS=['IGHV3-3*01','IGHV3S53*01','IGHV3S61*01','IGHV3S65*01','IGHV3S66*01']

def main():
 q=pd.read_parquet(D/'cohort.parquet');calls=pd.read_parquet(D/'provider_gene_calls.parquet');raw=np.load(D/'raw.npz')['raw']
 assert len(q)==len(raw)and q.id.is_unique and calls.id.is_unique
 q=q.copy();q['vernier']=[''.join(AA[int(v)-1]if v else'-'for v in row)for row in raw[:,np.array(VERNIER)-1]]
 for col in['cdr1','cdr2']:q[col+'_length']=q[col].str.len()
 d=q.merge(calls,on='id',validate='one_to_one');d=d[d.consistent_primary_VJ].copy()
 strict=d[d.all_V_species_match].copy();assert len(strict)==31720 and set(strict.species_call)=={'alpaca'}
 grouped=[];lengths=[];subfamilies=[]
 for label,cohort in [('consistent_provider_calls',d),('matching_V_reference_species',strict)]:
  keys=['species_call','V_call_reference_species','V_call']
  z=cohort.groupby(keys+['tetrad']).agg(n=('id','size'),studies=('programme','nunique')).reset_index();z['cohort']=label;z['recurrent_display_cell']=(z.n>=30)&(z.studies>=3);grouped.append(z)
  for key,g in cohort.groupby(keys):
   row=dict(zip(keys,key));row.update(cohort=label,n=len(g),studies=g.programme.nunique(),tetrads_observed=g.tetrad.nunique())
   for col in['cdr1_length','cdr2_length','L']:
    row.update({col+'_'+k:float(v)for k,v in zip(['p05','median','p95'],g[col].quantile([.05,.5,.95]))})
   lengths.append(row)
  complete=cohort[~cohort.vernier.str.contains('-',regex=False)]
  z=complete.groupby(keys+['tetrad','vernier']).agg(n=('id','size'),studies=('programme','nunique')).reset_index();z['cohort']=label;subfamilies.append(z)
 pd.concat(grouped).to_csv(OUT/'gene_tetrad_counts.csv',index=False)
 pd.DataFrame(lengths).to_csv(OUT/'gene_cdr_length_summary.csv',index=False)
 pd.concat(subfamilies).to_csv(OUT/'gene_tetrad_vernier_counts.csv.gz',index=False,compression='gzip')
 d.groupby(['species_call','V_call_reference_species']).size().rename('n').reset_index().to_csv(OUT/'organism_reference_species_counts.csv',index=False)
 # These translations preserve IMGT gaps; independently check with fresh numbering.
 source=ROOT/'analysis/association_atlas/references/translated.json';refs=json.loads(source.read_text());an=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');rr=[]
 for r in refs['functional_references']:
  if r['name']not in FOCUS:continue
  seq=r['aa'].replace('-','');numbered=an.analyze_seq(seq);m=dict(zip(numbered[0],seq))
  for i,a in enumerate(r['aa'][:104]):
   if a!='-':assert m.get(str(i+1))==a,(r['name'],i+1)
  loops=[''.join(a for lab,a in m.items()if re.match(r'^\d+',lab)and lo<=int(re.match(r'^\d+',lab)[0])<=hi)for lo,hi in[(27,38),(56,65)]]
  rr.append({'reference_species':'alpaca','V_allele':r['name'],'accession':r['accession'],'tetrad':''.join(m.get(str(p),'-')for p in[42,49,50,52]),'site55':m.get('55'), 'cdr1':loops[0],'cdr2':loops[1],'cdr1_length':len(loops[0]),'cdr2_length':len(loops[1]),'vernier':''.join(m.get(str(p),'-')for p in VERNIER),'position2':m.get('2'),'position66':m.get('66')})
 pd.DataFrame(rr).to_csv(OUT/'alpaca_reference_features.csv',index=False)
 # Compact observed overlap matrix. Selection, rather than an estimated natural distribution, is foregrounded.
 cols=['FERG','FARG','FGRG','FERA','FQRG','LERG','FQRL','YQRV','FERY','LERF']
 z=pd.concat(grouped);z=z[(z.cohort=='matching_V_reference_species')&z.V_call.isin(FOCUS)]
 mat=z.pivot(index='V_call',columns='tetrad',values='n').reindex(index=FOCUS,columns=cols).fillna(0)
 st=z.pivot(index='V_call',columns='tetrad',values='studies').reindex(index=FOCUS,columns=cols).fillna(0)
 show=(mat>=30)&(st>=3);masked=np.ma.masked_where(~show.to_numpy(),mat.to_numpy())
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False})
 fig,ax=plt.subplots(figsize=(13.5,5.7));fig.patch.set_facecolor('#fbfaf7');ax.set_facecolor('#eceeec')
 cmap=plt.colormaps['Blues'].copy();cmap.set_bad('#eceeec');ax.imshow(masked,cmap=cmap,norm=LogNorm(vmin=30,vmax=max(15000,float(mat.max().max()))),aspect='auto')
 ax.set_xticks(range(len(cols)),cols);ax.set_yticks(range(len(FOCUS)),FOCUS);ax.tick_params(length=0,pad=10);ax.xaxis.tick_top()
 for i in range(len(FOCUS)):
  for j in range(len(cols)):
   val=int(mat.iloc[i,j]);ns=int(st.iloc[i,j]);label=f'{val:,}\n{ns} studies'if show.iloc[i,j]else'—'
   ax.text(j,i,label,ha='center',va='center',fontsize=10,color='white'if val>2200 else'#20333c')
 ax.set_xticks(np.arange(-.5,len(cols),1),minor=True);ax.set_yticks(np.arange(-.5,len(FOCUS),1),minor=True);ax.grid(which='minor',color='white',linewidth=3);ax.tick_params(which='minor',length=0)
 fig.suptitle('One inferred V-gene ancestry can appear in several tetrads',x=.03,y=.97,ha='left',fontsize=18,fontweight='bold',color='#16313b')
 fig.text(.03,.895,'Observed examples from the selected residue-switch cohort · all rows here are alpaca',fontsize=11,color='#415761')
 fig.text(.03,.07,'Numbers = sequence representatives; second line = contributing study groups. Gray = fewer than 30 rows or fewer than 3 studies.',fontsize=10,color='#415761')
 fig.text(.03,.028,'Selected tetrads only; common unselected tetrads are absent. These are inferred calls, not verified ancestors or folding-compatibility tests.',fontsize=10,color='#415761')
 fig.subplots_adjust(left=.17,right=.985,top=.76,bottom=.18)
 for ext in['png','svg','pdf']:fig.savefig(OUT/f'germline-tetrad-overlap.{ext}',dpi=180,facecolor=fig.get_facecolor())
 plt.close(fig)
 meta={'date':'2026-11-26','original_selected_cohort':len(q),'consistent_call_rows':len(d),'matching_V_reference_species_rows':len(strict),'matching_species':sorted(strict.species_call.unique()),'matching_studies':strict.programme.nunique(),'matching_V_calls':strict.V_call.nunique(),'matching_tetrads':strict.tetrad.nunique(),'reference_alleles_checked':len(rr),'vernier_positions':VERNIER,'reference_source':refs['source'],'reference_download_date':refs['download_date'],'reference_file_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'nature':'Descriptive crosswalk. No hypothesis tests, causal claims, genotype validation, or estimates of impossible CDR lengths.','limitations':['Selected residue-switch tetrads, not the full repertoire; common unselected tetrads including FERF/YQRL are absent.','Provider V/J calls include target residues and can be ambiguous or wrong. Matching species does not verify donor genotype.','Near-CDR3 representatives are not verified clones; study groups are not independent animals.','Observed CDR-length percentiles describe this selected cohort, not natural species distributions or physical limits.','Vernier groups use this project’s operational 17-position definition.']}
 (OUT/'summary.json').write_text(json.dumps(meta,indent=2)+'\n')
 print(json.dumps(meta,indent=2));print(pd.DataFrame(rr).query('V_allele in @FOCUS').to_string(index=False))

if __name__=='__main__':main()
