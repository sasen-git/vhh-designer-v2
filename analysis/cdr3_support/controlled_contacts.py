"""Position-wise length/contact associations, composition and partner identities."""
import json,re,collections
import antpack
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from common import OUT,log
from midpoint import getrows
from controlled_common import DEST,RES,BIO,charge,ancestry,nuisance,fixed_effect,clustered_slope,bh

def position_key(p):
    m=re.match(r'(\d+)(.*)',str(p));return(int(m[1]),m[2])

def prepare():
    d=pd.read_parquet(DEST/'domains.parquet');rows={r['instance']:r for r in getrows()};ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');long=[];edges=[]
    for k,r in d.iterrows():
        s,nums,_,_=ann.trim_alignment(r.sequence,ann.analyze_seq(r.sequence));ix={p:i for i,p in enumerate(nums)};rr=rows[r.instance];c3=rr['cdr3_residue_support'];ee=[e for e in rr['nonlocal_contact_edges']if e['distance']<=4.5];by=collections.defaultdict(list)
        for e in ee:
            by[e['other_position']].append(e);j=e['cdr3_index'];zone='N stem'if j<3 else'C stem'if j>=r.cdr3_length-3 else'interior'
            edges.append({'instance':r.instance,'citation':r.citation,'length':r.cdr3_length,'long':r.cdr3_length>=17,'zone':zone,'N_offset':j+1,'C_offset':j-r.cdr3_length,'other_bio':BIO.get(e['other_aa'],'unknown'),'cdr3_bio':BIO.get(e['cdr3_aa'],'unknown'),'other_charge':charge(e['other_aa']),'cdr3_charge':charge(e['cdr3_aa']),**e})
        for pos in rr['position_contacts']:
            p=pos['position'];eligible=[v for v in c3 if abs(ix[p]-ix[v['position']])>=4];n=len(eligible);partners=by[p];count=len(partners)
            long.append({'row':k,'instance':r.instance,'citation':r.citation,'position':p,'aa':pos['aa'],'bio':BIO.get(pos['aa'],'unknown'),'charge':charge(pos['aa']),'region':pos['region'],'length':r.cdr3_length,'long':r.cdr3_length>=17,'eligible':n,'any_contact':int(count>0),'partner_count':count,'partner_fraction':count/n if n else np.nan,'N_stem_partners':sum(v['cdr3_index']<3 for v in partners),'C_stem_partners':sum(v['cdr3_index']>=r.cdr3_length-3 for v in partners),'interior_partners':sum(3<=v['cdr3_index']<r.cdr3_length-3 for v in partners)})
    p=pd.DataFrame(long);e=pd.DataFrame(edges);p.to_parquet(DEST/'site_observations.parquet',index=False);e.to_parquet(DEST/'partner_edges.parquet',index=False)
    log(f'Prepared {len(p)} observed sites and {len(e)} unique residue pairs')

def trends():
    d=pd.read_parquet(DEST/'domains.parquet');raw=np.load(DEST/'positions.npz')['raw'];p=pd.read_parquet(DEST/'site_observations.parquet');out=[];eligibility=[]
    with threadpool_limits(limits=1):
        for pos,g in p.groupby('position',sort=False):
            nshort=int((~g.long).sum());nlong=int(g.long.sum());eligible=len(g)>=100 and min(nshort,nlong)>=30
            eligibility.append({'position':pos,'region':g.region.iloc[0],'n_observed':len(g),'n_short':nshort,'n_long':nlong,'eligible':eligible})
            if not eligible:continue
            idx=g.row.to_numpy();df=d.iloc[idx].copy();a=ancestry(raw[idx],exclude=[position_key(pos)[0]])
            for name,v in a.items():df[name]=v
            z=nuisance(df);x=g.length.to_numpy()/4
            for outcome in ['any_contact','partner_count','partner_fraction']:
                y=g[outcome].to_numpy();fit=fixed_effect(x,y,z,df.citation.to_numpy());unadj=clustered_slope(x,y,df.citation.to_numpy());ss=g[~g.long];ll=g[g.long]
                out.append({'position':pos,'region':g.region.iloc[0],'outcome':outcome,'n':len(g),'n_short':nshort,'n_long':nlong,'short_mean':float(ss[outcome].mean()),'long_mean':float(ll[outcome].mean()),'raw_long_minus_short':float(ll[outcome].mean()-ss[outcome].mean()),**{'adjusted_'+k:v for k,v in fit.items()},**{'marginal_'+k:v for k,v in unadj.items()}})
    t=pd.DataFrame(out);t['adjusted_q']=bh(t.adjusted_p);t['marginal_q']=bh(t.marginal_p);t['dependence_robust_BY_q']=np.minimum(1,t.adjusted_q*sum(1/np.arange(1,t.adjusted_p.notna().sum()+1)));t['positive_supported']=(t.adjusted_effect>0)&(t.adjusted_q<.05)&(t.adjusted_contributing_publications>=8);t['negative_supported']=(t.adjusted_effect<0)&(t.adjusted_q<.05)&(t.adjusted_contributing_publications>=8)
    t.to_csv(RES/'position_trends.csv',index=False);pd.DataFrame(eligibility).to_csv(RES/'position_eligibility.csv',index=False)
    highlight=set(t.loc[t.positive_supported,'position'])|{'42','52','55'};(RES/'highlight_positions.json').write_text(json.dumps(sorted(highlight,key=position_key)))
    summary={'eligible_positions':len(eligibility)and sum(x['eligible']for x in eligibility),'total_positions_observed':len(eligibility),'tests':len(t),'positive_supported':t[t.positive_supported][['position','outcome','adjusted_effect','adjusted_q','adjusted_contributing_publications']].to_dict('records'),'negative_supported':t[t.negative_supported][['position','outcome','adjusted_effect','adjusted_q','adjusted_contributing_publications']].to_dict('records')};(RES/'position_summary.json').write_text(json.dumps(summary,indent=2));log(summary)

def composition():
    p=pd.read_parquet(DEST/'site_observations.parquet');e=pd.read_parquet(DEST/'partner_edges.parquet');d=pd.read_parquet(DEST/'domains.parquet').set_index('instance');out=[]
    # Every site is included, so a new selection never requires recomputing frequency tables.
    for pos,g in p.groupby('position',sort=False):
        for kind in ['aa','bio','charge']:
            for value,h in g.groupby(kind):
                rec={'position':pos,'region':h.region.iloc[0],'kind':kind,'value':value,'n':len(h),'publications':h.citation.nunique(),'contact_rate':h.any_contact.mean(),'mean_partners':h.partner_count.mean()}
                for name,mask in [('short',~g.long),('long',g.long),('contact',g.any_contact==1),('no_contact',g.any_contact==0)]:
                    den=int(mask.sum());n=int((mask&(g[kind]==value)).sum());rec[name+'_n']=n;rec[name+'_denominator']=den;rec[name+'_frequency']=n/den if den else np.nan
                out.append(rec)
    pd.DataFrame(out).to_csv(RES/'site_composition.csv',index=False)
    tables=[]
    for grouping in [['other_position','other_aa','cdr3_aa','zone'],['other_position','other_bio','cdr3_bio','zone'],['other_position','other_charge','cdr3_charge','zone']]:
        rec=e.groupby(grouping).agg(edges=('instance','size'),domains=('instance','nunique'),publications=('citation','nunique'),mean_distance=('distance','mean')).reset_index();tables.append(rec)
    for name,tab in zip(['partner_amino_acids','partner_biochemistry','partner_charge'],tables):tab.to_csv(RES/(name+'.csv'),index=False)
    offset=e.groupby(['other_position','other_aa','cdr3_aa','N_offset','C_offset']).agg(domains=('instance','nunique'),publications=('citation','nunique'),mean_distance=('distance','mean')).reset_index();offset.to_csv(RES/'partner_offsets.csv',index=False)
    # Degree-preserving within-loop, within-zone composition expectation.
    # Anchors are already separated by zone; local backbone neighbours were removed upstream.
    # For positions near CDR3 boundaries, the eligible pool excludes the same near neighbours.
    rows={r['instance']:r for r in getrows()};ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');index={}
    for instance in e.instance.unique():
        r=d.loc[instance];s,nums,_,_=ann.trim_alignment(r.sequence,ann.analyze_seq(r.sequence));index[instance]=({p:i for i,p in enumerate(nums)},rows[instance]['cdr3_residue_support'])
    expected=collections.Counter();observed=collections.Counter();domains=collections.defaultdict(set);pubs=collections.defaultdict(set)
    for (instance,pos,aa,zone),g in e.groupby(['instance','other_position','other_aa','zone'],sort=False):
        ix,c3=index[instance];L=int(g.length.iloc[0]);eligible=[v for v in c3 if abs(ix[pos]-ix[v['position']])>=4 and ('N stem'if v['index']<3 else'C stem'if v['index']>=L-3 else'interior')==zone]
        freq=collections.Counter(v['aa']for v in eligible)
        for partner,num in freq.items():expected[(pos,aa,partner,zone)]+=len(g)*num/len(eligible)
        for partner,h in g.groupby('cdr3_aa'):
            key=(pos,aa,partner,zone);observed[key]+=len(h);domains[key].add(instance);pubs[key].add(str(d.loc[instance,'citation']))
    enrichment=[]
    for key in sorted(set(expected)|set(observed)):
        n=observed[key];ex=expected[key];enrichment.append(dict(zip(['position','outside_aa','cdr3_aa','zone'],key))|{'observed_edges':n,'expected_edges':ex,'composition_adjusted_lift':n/ex if ex else np.nan,'domains':len(domains[key]),'publications':len(pubs[key]),'interpretation':'descriptive composition-adjusted pairing; not an energy or causal effect'})
    pd.DataFrame(enrichment).to_csv(RES/'partner_composition_lift.csv',index=False)
    # First and last three CDR3 residues: denominators include all structures with observed outside site.
    stem=e[(e.N_offset<=3)|(e.C_offset>=-3)].copy();stem['stem']=np.where(stem.N_offset<=3,'N'+stem.N_offset.astype(str),'C'+(-stem.C_offset).astype(str));den=p.groupby('position').size();records=[]
    for (st,pos),g in stem.groupby(['stem','other_position']):
        n=g.instance.nunique();records.append({'stem':st,'position':pos,'region':g.other_region.iloc[0],'domains':n,'observed_denominator':int(den[pos]),'contact_frequency':n/den[pos],'publications':g.citation.nunique(),'most_common_pair':(g.other_aa+'–'+g.cdr3_aa).value_counts().index[0],'backbone_backbone_fraction':(g.atom_contact_type=='backbone–backbone').mean()})
    pd.DataFrame(records).to_csv(RES/'stem_contact_positions.csv',index=False)
    stem.groupby(['stem','other_position','other_aa','cdr3_aa']).agg(domains=('instance','nunique'),publications=('citation','nunique')).reset_index().to_csv(RES/'stem_partner_amino_acids.csv',index=False)
    log('Composition, biochemical groupings, stem partners and composition-adjusted pairings written')

if __name__=='__main__':
    prepare();trends();composition()
