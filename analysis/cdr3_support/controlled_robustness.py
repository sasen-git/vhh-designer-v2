"""All-position sensitivity analyses, never only the winning sites."""
import json
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from common import log
from midpoint import getrows
from controlled_common import DEST,RES,ancestry,nuisance,fixed_effect,bh
from controlled_contacts import position_key

def run():
    d=pd.read_parquet(DEST/'domains.parquet');raw=np.load(DEST/'positions.npz')['raw'];p=pd.read_parquet(DEST/'site_observations.parquet');eligible=pd.read_csv(RES/'position_eligibility.csv',dtype={'position':str});positions=set(eligible.loc[eligible.eligible,'position']);rr={r['instance']:r for r in getrows()};unique=set(d.sort_values(['resolution','instance'],na_position='last').drop_duplicates('cdr3').instance);out=[]
    with threadpool_limits(limits=1):
        for variant in ['cutoff_4.0','cutoff_5.0','one_per_exact_CDR3','also_control_site_AA','also_control_extra_disulfides','known_publications_only','closer_ancestry_matches']:
            cutoff=float(variant.split('_')[1])if variant.startswith('cutoff_')else 4.5
            counts={}
            for instance in d.instance:
                for e in rr[instance]['nonlocal_contact_edges']:
                    if e['distance']<=cutoff:counts[(instance,e['other_position'])]=counts.get((instance,e['other_position']),0)+1
            for pos,g in p[p.position.isin(positions)].groupby('position',sort=False):
                if variant=='one_per_exact_CDR3':g=g[g.instance.isin(unique)]
                if variant=='known_publications_only':g=g[g.citation.str.startswith(('pmid:','doi:'))]
                if variant=='closer_ancestry_matches':g=g[g.instance.isin(d[(d.V_coverage>=.95)&(d.V_mismatches<=12)].instance)]
                idx=g.row.to_numpy();df=d.iloc[idx].copy()
                for key,value in ancestry(raw[idx],exclude=[position_key(pos)[0]]).items():df[key]=value
                z=nuisance(df)
                if variant=='also_control_site_AA':z=np.column_stack([z,pd.get_dummies(g.aa,dtype=float).to_numpy()])
                if variant=='also_control_extra_disulfides':z=np.column_stack([z,df.n_extra_bonds.to_numpy()])
                count=np.array([counts.get((i,pos),0)for i in g.instance]);ys={'any_contact':(count>0).astype(float),'partner_count':count,'partner_fraction':count/g.eligible.to_numpy()}
                for outcome,y in ys.items():out.append({'variant':variant,'position':pos,'outcome':outcome,'n_total':len(g),**fixed_effect(g.length.to_numpy()/4,y,z,df.citation.to_numpy())})
            log(variant)
    result=pd.DataFrame(out);result['q']=result.groupby('variant').p.transform(lambda p:bh(p));result['supported']=(result.q<.05)&(result.contributing_publications>=8)&(result.effect>0);result.to_csv(RES/'position_sensitivity.csv',index=False)
    primary=pd.read_csv(RES/'position_trends.csv',dtype={'position':str});wins=primary[primary.positive_supported][['position','outcome']];summary=result.merge(wins,on=['position','outcome']);summary.to_csv(RES/'selected_position_sensitivity.csv',index=False);log(summary[['variant','position','outcome','effect','q','supported']].to_string(index=False))

if __name__=='__main__':run()
