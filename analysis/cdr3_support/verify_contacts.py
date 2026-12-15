"""Checks for graph identity, nonlocality, denominators and quantile validation."""
import json
import antpack
import numpy as np
import pandas as pd
from common import OUT,RESULTS,weights
from midpoint import getrows

def main():
    ed=pd.read_parquet(OUT/'nonlocal_contacts.parquet');counts=pd.read_parquet(OUT/'contact_counts.parquet');r=json.loads((RESULTS/'contact_atlas.json').read_text());checks=[]
    def check(ok,text):assert bool(ok),text;checks.append(text)
    check(not ed.duplicated(['instance','cdr3_position','other_position']).any(),'Each structure has at most one edge per residue pair')
    check((ed.distance<=4.5).all()and (ed.distance>0).all(),'Every primary contact is within 4.5 Å')
    rows={x['instance']:x for x in getrows()if x['cdr3_length']>=9};ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
    for instance,g in ed.groupby('instance'):
        raw=rows[instance];seq,nums,_,_=ann.trim_alignment(raw['sequence'],ann.analyze_seq(raw['sequence']));lookup={p:i for i,p in enumerate(nums)}
        for e in g.itertuples():
            assert abs(lookup[e.cdr3_position]-lookup[e.other_position])>=4
            assert seq[lookup[e.cdr3_position]]==e.cdr3_aa and seq[lookup[e.other_position]]==e.other_aa
        q=counts[counts.instance==instance].iloc[0];assert q.supporting_sites==g.other_position.nunique();assert q.contacted_cdr3_residues==g.cdr3_position.nunique();assert q.contact_edges==len(g)
    check(True,'Independent numbering confirms nonlocal separation, amino-acid labels and distinct-site counts')
    check((counts.supporting_sites==counts.CDR1_sites+counts.CDR2_sites+counts.framework_sites).all(),'Regional distinct-site counts sum to the total')
    opp=ed[ed.chemistry=='opposite charge'];check((((opp.cdr3_aa.isin(list('KR')))&opp.other_aa.isin(list('DE')))|((opp.cdr3_aa.isin(list('DE')))&opp.other_aa.isin(list('KR')))).all(),'Opposite-charge edges have the stated residue chemistry')
    ions=opp[opp.charged_atom_distance.notna()&(opp.charged_atom_distance<=4)];check(len(ions)==counts.ionic_edges.sum()and ions.instance.nunique()==sum(counts.ionic_edges>0),'Ionic-contact edges and domain rates reconstruct from charged-atom distances')
    matrix=pd.read_csv(RESULTS/'contact_matrix.csv');check((matrix.contacting_domains<=matrix.observed_domains).all()and np.allclose(matrix.fraction,matrix.contacting_domains/matrix.observed_domains),'Every matrix probability has an explicit valid observed-domain denominator')
    z=np.load(OUT/'contact_count_oof.npz');w=weights(z['group']);check(abs(np.average(abs(z['y']-z['prediction']),weights=w)-r['validation']['median_predictor_mae'])<1e-10,'Held-out mean absolute contact-count error recalculates')
    coverage=np.average((z['y']>=z['lower'])&(z['y']<=z['upper']),weights=w);check(abs(coverage-r['validation']['held_out_interval_coverage'])<1e-10,'Held-out reference-interval coverage recalculates')
    for group in np.unique(z['group']):assert len(set(z['fold'][z['group']==group]))==1
    check(True,'Contact-count prediction holds every publication/CDR3 group in a single test fold')
    example=json.loads((RESULTS/'example_length20.json').read_text());selected=counts[counts.cdr3_length==20];check(example['n_domains']==len(selected)and example['contacting_sites_median']==selected.supporting_sites.median(),'Exact-length query reproduces the saved underlying structural subset')
    check(all(x['observed_domains']>=x['contacting_domains']and x['low_support']==(x['observed_domains']<20)for x in example['sites']),'Query exposes sparse site support rather than treating n=1 as a robust rule')
    (RESULTS/'contact_verification.json').write_text(json.dumps({'passed':len(checks),'checks':checks},indent=2));print(f'{len(checks)} contact checks passed')

if __name__=='__main__':main()
