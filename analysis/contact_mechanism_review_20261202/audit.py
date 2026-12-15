"""Composition/cohort audit only. Reproduce existing E22 fits, not new hypothesis tests."""
from pathlib import Path
import sys,json,hashlib
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2];OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'analysis/compatibility_followup_20261130'))
from stats import _fit,codes
D=ROOT/'data_library/derived/compatibility-followup-20261130'
source=ROOT/'analysis/compatibility_followup_20261130/results/contact_partner_records.csv'
e=pd.read_csv(source);s=pd.read_parquet(D/'structures.parquet');obs=pd.read_parquet(D/'contact_observations.parquet')
rows=[];members={};checks=[];backbone={'N','CA','C','O','OXT'}
for site in [57,66,38]:
    q=obs[obs.site.eq(site)&obs.cutoff.eq(4.5)&obs.known_publication&obs.near_clean].copy()
    informative=q[q.groupby('citation').cdr3_length.transform('nunique')>1].copy();members[site]=set(informative.instance)
    if site in [57,66]:
        z=np.column_stack([q[['mismatch_surface','J_mismatches']].to_numpy(float),pd.get_dummies(q[['species','V_surface','J_surface','aa']].fillna('unknown').astype(str),dtype=float).to_numpy()])
        fit=_fit(q.length4,q.any_contact,codes(q,['citation']),q.citation,z)
        assert np.array_equal(fit['x'],informative.length4.to_numpy()) and np.array_equal(fit['g'],informative.citation.to_numpy())
        previous=pd.read_csv(ROOT/'analysis/compatibility_followup_20261130/results/primary_results.csv');previous=previous[previous.label.eq(f'{site}:any_contact')].iloc[0]
        assert fit['n']==int(previous.n)==262 and abs(fit['beta']-previous.effect)<1e-10
        checks.append(dict(site=site,n=fit['n'],reproduced_effect=fit['beta'],active_publications=int(fit['active'].sum()),fit_reproduced=True))
    for name,eligible in [('broad_673',set(s.instance)),('E22_informative_262',members[site])]:
        q=e[e.site.eq(site)&e.instance.isin(eligible)];opposite=q[q.chemistry.eq('opposite charge')];tight=opposite[opposite.charged_atom_distance.le(3)]
        rows.append(dict(cohort=name,site=site,eligible_domains=len(eligible),contact_domains=q.instance.nunique(),contact_edges=len(q),neither_charged_edges=int(q.chemistry.eq('neither charged').sum()),opposite_charge_domains=opposite.instance.nunique(),opposite_charge_publication_or_PDB_labels=opposite.citation.nunique(),charged_distance_le3_domains=tight.instance.nunique(),charged_distance_le3_publication_or_PDB_labels=tight.citation.nunique(),closest_pair_involves_sidechain_percent=100*q.atom_contact_type.ne('backbone–backbone').mean(),outside_atom_sidechain_percent=100*(~q.other_atom.isin(backbone)).mean(),CDR3_atom_sidechain_percent=100*(~q.cdr3_atom.isin(backbone)).mean()))
pd.DataFrame(rows).to_csv(OUT/'composition_by_cohort.csv',index=False)
tight=e[e.site.eq(57)&e.chemistry.eq('opposite charge')&e.charged_atom_distance.le(3)].merge(s[['instance','known_publication','near_clean','species','framework_key','V_surface','J_surface']],on='instance',validate='many_to_one')
tight['in_E22_informative_cohort']=tight.instance.isin(members[57]);tight.to_csv(OUT/'six_short_charged_contacts_at57.csv',index=False)
assert len(tight)==6 and tight.framework_key.nunique()==6 and tight.in_E22_informative_cohort.sum()==2
assert e.citation.nunique()==463 and s.loc[s.known_publication,'citation'].nunique()==360
summary=dict(date='2026-12-02',scope='Composition/cohort checks and reproduction of existing E22 fits only; no mechanism-specific slopes or new significance tests.',contacts=len(e),domains=e.instance.nunique(),citation_or_PDB_labels=e.citation.nunique(),known_publications=s.loc[s.known_publication,'citation'].nunique(),fallback_labels=s.loc[~s.known_publication,'citation'].nunique(),six_motif_examples=dict(exact_frameworks=6,known_publications=5,unresolved_publication_records=1,retained_in_E22=['8IM0-B','8YVO-A']),existing_fit_checks=checks,source_sha256=hashlib.sha256(source.read_bytes()).hexdigest())
(OUT/'audit_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
