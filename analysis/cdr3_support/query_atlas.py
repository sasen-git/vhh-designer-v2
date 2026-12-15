"""Query measured contact arrangements for a requested CDR3 length."""
import argparse,collections,json
import numpy as np
import pandas as pd
from common import OUT,RESULTS
from midpoint import getrows,wilson

def query(length,radius=0,kind='any',midpoint_only=False):
    counts=pd.read_parquet(OUT/'contact_counts.parquet');selected=counts[counts.cdr3_length.between(length-radius,length+radius)];ids=set(selected.instance)
    edges=pd.read_parquet(OUT/'nonlocal_contacts.parquet');edges=edges[edges.instance.isin(ids)]
    if midpoint_only:edges=edges[abs(edges.cdr3_index-(edges.length-1)/2)<=2]
    if kind=='ionic':edges=edges[(edges.chemistry=='opposite charge')&edges.charged_atom_distance.notna()&(edges.charged_atom_distance<=4)]
    elif kind=='opposite_charge':edges=edges[edges.chemistry=='opposite charge']
    elif kind=='neither_charged':edges=edges[edges.chemistry=='neither charged']
    elif kind!='any':raise ValueError(kind)
    rows={r['instance']:r for r in getrows()if r['instance']in ids};support=edges.groupby('instance').other_position.nunique().reindex(selected.instance,fill_value=0).to_numpy();sites=[]
    for position,g in edges.groupby('other_position'):
        den=sum(any(q['position']==position for q in r['position_contacts'])for r in rows.values());num=g.instance.nunique();pairs=g.groupby(['cdr3_aa','other_aa']).instance.nunique().sort_values(ascending=False)
        sites.append({'outside_IMGT_position':position,'region':g.other_region.iloc[0],'contacting_domains':int(num),'observed_domains':den,'frequency':num/den,'sequence_level_wilson_interval':wilson(num,den),'low_support':den<20,'CDR3_relative_position_median':float(g.cdr3_relative.median()),'common_residue_pairs':[{'CDR3':a,'outside':b,'domains':int(n)}for(a,b),n in pairs.head(3).items()]})
    sites.sort(key=lambda v:-v['sequence_level_wilson_interval'][0]);out={'length':length,'radius':radius,'kind':kind,'midpoint_only':midpoint_only,'n_domains':len(selected),'n_publications':selected.citation.nunique(),'contacting_sites_median':float(np.median(support))if len(support)else None,'contacting_sites_p10_p90':np.quantile(support,[.1,.9]).tolist()if len(support)else None,'sites':sites,'interpretation':'Empirical arrangements among observed structures, with zero-contact domains retained. Not required contact sites or a folding probability. Site intervals are descriptive sequence-level Wilson intervals and do not account for publication/clone dependence.'}
    return out

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--length',type=int,required=True);parser.add_argument('--radius',type=int,default=0);parser.add_argument('--kind',choices=['any','ionic','opposite_charge','neither_charged'],default='any');parser.add_argument('--midpoint-only',action='store_true');parser.add_argument('--output');a=parser.parse_args();out=query(a.length,a.radius,a.kind,a.midpoint_only);txt=json.dumps(out,indent=2)
    if a.output:__import__('pathlib').Path(a.output).write_text(txt)
    else:print(txt)
