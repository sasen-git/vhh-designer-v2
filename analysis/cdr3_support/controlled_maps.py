"""Remove relative-bin opportunity inflation and keep absolute stem offsets."""
import collections,json
import antpack
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from common import log
from midpoint import getrows
from controlled_common import DEST,RES

LABELS=['9–12','13–16','17–20','21–26']
def length_bin(L):return LABELS[0 if L<=12 else 1 if L<=16 else 2 if L<=20 else 3]

def run():
    d=pd.read_parquet(DEST/'domains.parquet');p=pd.read_parquet(DEST/'site_observations.parquet');e=pd.read_parquet(DEST/'partner_edges.parquet');rr={r['instance']:r for r in getrows()};ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');values=collections.defaultdict(list);offsets=collections.defaultdict(list)
    for r in d.itertuples():
        s,nums,_,_=ann.trim_alignment(r.sequence,ann.analyze_seq(r.sequence));ix={p:i for i,p in enumerate(nums)};c3=rr[r.instance]['cdr3_residue_support'];by=collections.defaultdict(set)
        for v in rr[r.instance]['nonlocal_contact_edges']:
            if v['distance']<=4.5:by[v['other_position']].add(v['cdr3_index'])
        L=r.cdr3_length;lb=length_bin(L)
        for pos in rr[r.instance]['position_contacts']:
            pn=pos['position'];eligible=[v['index']for v in c3 if abs(ix[pn]-ix[v['position']])>=4];hit=by[pn];bins=collections.defaultdict(list)
            for j in eligible:bins[min(9,int((j+.5)*10/L))].append(j)
            for b,jj in bins.items():
                n=sum(j in hit for j in jj);values[(lb,pn,b)].append((int(n>0),n/len(jj),len(jj)))
            for j in range(6):
                if j in eligible:offsets[(lb,pn,'N'+str(j+1))].append(int(j in hit))
                k=L-1-j
                if k in eligible:offsets[(lb,pn,'C'+str(j+1))].append(int(k in hit))
    out=[{'length_bin':lb,'position':pos,'relative_bin':b,'n':len(v),'any_contact':float(np.mean([x[0]for x in v])),'per_residue_contact':float(np.mean([x[1]for x in v])),'mean_eligible_residues':float(np.mean([x[2]for x in v]))}for (lb,pos,b),v in values.items()];pd.DataFrame(out).to_csv(RES/'normalized_contact_maps.csv',index=False)
    pd.DataFrame([{'length_bin':lb,'position':pos,'offset':off,'n':len(v),'contact_probability':np.mean(v)}for(lb,pos,off),v in offsets.items()]).to_csv(RES/'fixed_end_contact_maps.csv',index=False)
    # Conserved anchors are selected without using length: >=80% across all structures.
    stem=pd.read_csv(RES/'stem_contact_positions.csv',dtype={'position':str});anchors=stem[(stem.contact_frequency>=.8)&(stem.observed_denominator>=100)];anchor_keys=set(zip(anchors.stem,anchors.position));anchor_rates=[]
    for lab in LABELS:
        for st,pos in anchor_keys:
            v=offsets.get((lab,pos,st),[])
            if v:anchor_rates.append({'length_bin':lab,'stem':st,'position':pos,'n':len(v),'contact_probability':float(np.mean(v))})
    pd.DataFrame(anchor_rates).to_csv(RES/'conserved_anchor_contacts.csv',index=False)
    regionstats=[];p['length_bin']=p.length.map(length_bin)
    for label,g in p.groupby('length_bin',sort=False):
        for field in ['N_stem_partners','C_stem_partners','interior_partners']:
            bydomain=g.groupby('instance')[field].sum();regionstats.append({'length_bin':label,'contact_zone':field,'mean_edges':float(bydomain.mean()),'n':len(bydomain)})
    pd.DataFrame(regionstats).to_csv(RES/'contact_growth_by_zone.csv',index=False)
    sites=p.groupby(['length_bin','position']).agg(rate=('any_contact','mean'),n=('any_contact','size')).reset_index();wide=sites.pivot(index='position',columns='length_bin',values='rate');counts=sites.pivot(index='position',columns='length_bin',values='n');usable=(counts.min(axis=1)>=30)&(wide.max(axis=1)>0);wide=wide[usable];correlations=[]
    for lab in LABELS[1:]:
        corr=float(spearmanr(wide[LABELS[0]],wide[lab]).statistic);topa=set(wide[LABELS[0]].nlargest(10).index);topb=set(wide[lab].nlargest(10).index);correlations.append({'reference_bin':LABELS[0],'comparison_bin':lab,'spearman':corr,'top10_shared':len(topa&topb),'positions':len(wide)})
    summary={'anchor_count':len(anchors),'anchor_bin_min_rate':min(x['contact_probability']for x in anchor_rates),'anchor_bin_max_rate':max(x['contact_probability']for x in anchor_rates),'site_rank_correlations':correlations,'note':'Anchors selected from pooled >=80% contacts, so conservation is descriptive. Relative maps normalize within each domain before averaging. Fixed offsets avoid positional warping.'};(RES/'map_summary.json').write_text(json.dumps(summary,indent=2));log(summary)

if __name__=='__main__':run()
