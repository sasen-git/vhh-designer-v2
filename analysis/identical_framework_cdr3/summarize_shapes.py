"""Descriptive shape/contact summaries; never treat predicted pairs as replicates."""
from common import *
import duckdb, collections, re

examples=json.loads((R/'experimental_pair_examples.json').read_text())
exp=pd.read_csv(R/'experimental_exact_framework_pairs.csv')
cal=pd.read_csv(R/'structure_calibration.csv')
pred=pd.read_csv(R/'predicted_exact_framework_pairs.csv')
meta=pd.read_parquet(D/'predicted_domains.parquet')
coords={r['id']:r for r in json.loads((D/'predicted_coordinates.json').read_text())}
rep=pred[pred.source=='repertoire']
same=exp[exp.same_length]
known=same[same.both_known_publication]

summary={
 'experimental_same_length_pairs':len(same),
 'experimental_same_length_frameworks':same.framework_id.nunique(),
 'experimental_same_length_max_rmsd':same.cdr3_shape_rmsd.max(),
 'experimental_known_same_length_pairs':len(known),
 'experimental_known_same_length_frameworks':known.framework_id.nunique(),
 'experimental_known_same_length_median_rmsd':known.cdr3_shape_rmsd.median(),
 'experimental_known_same_length_max_rmsd':known.cdr3_shape_rmsd.max(),
 'experimental_known_same_length_median_contact_jaccard':known.contact_jaccard.median(),
 'framework_superposition_outliers':exp.loc[exp.framework_rmsd>2.5,['instance_a','instance_b','framework_rmsd']].to_dict('records'),
 'model_repertoire_pairs':len(rep),
 'model_repertoire_shape_rmsd_median':rep.shape_rmsd.median(),
 'model_repertoire_shape_rmsd_max':rep.shape_rmsd.max(),
 'model_repertoire_contact_jaccard_median':rep.contact_jaccard.median(),
 'model_repertoire_unanimous':int(meta[meta.source=='repertoire'].unanimous_architecture.sum()),
 'model_repertoire_n':int(meta.source.eq('repertoire').sum()),
 'calibration_accuracy':cal.correct_class.mean(),
 'calibration_majority_baseline':cal.observed_class.value_counts(normalize=True).max(),
 'calibration_balanced_accuracy':cal.groupby('observed_class').correct_class.mean().mean(),
 'calibration_unanimous_n':int(cal.unanimous.sum()),
 'calibration_unanimous_correct':int(cal.loc[cal.unanimous,'correct_class'].sum()),
 'calibration_confusion':pd.crosstab(cal.observed_class,cal.predicted_class).to_dict(),
}

# Bucket properties are calculated only after geometry defines the membership.
buckets=pd.read_csv(R/'predicted_shape_buckets.csv');groups=[]
for (source,cut,bucket),g in buckets.groupby(['source','threshold_angstrom','shape_bucket']):
 ids=list(g.id);s=[coords[x]for x in ids];pairs=pred[pred.id_a.isin(ids)&pred.id_b.isin(ids)]
 groups.append({'source':source,'threshold_angstrom':cut,'shape_bucket':bucket,'framework_id':g.framework_id.iloc[0],'cdr3_length':int(g.length.iloc[0]),'domains':len(g),'distinct_cdr3':len(set(x['cdr3']for x in s)),'min_cdr3_difference':pairs.cdr3_difference.min(),'max_cdr3_difference':pairs.cdr3_difference.max(),'max_shape_rmsd':pairs.shape_rmsd.max(),'mean_charge':np.mean([charge(x['cdr3'])for x in s]),'sd_charge':np.std([charge(x['cdr3'])for x in s]),'cysteine_counts':';'.join(map(str,sorted(set(x['cdr3'].count('C')for x in s)))),'min_contact_jaccard':pairs.contact_jaccard.min(),'unanimous_domains':sum(x['unanimous_architecture']for x in s)})
pd.DataFrame(groups).to_csv(R/'shape_bucket_properties.csv',index=False)

# Exact experimental contact conservation in aligned equal-length pairs.
rows=[]
def fp(edges,L):
 return {(e['other_position'],'N'+str(e['cdr3_index']+1)if e['cdr3_index']<3 else'C'+str(L-e['cdr3_index'])if e['cdr3_index']>=L-3 else'interior')for e in edges}
for x in examples:
 if not x['same_length']:continue
 A={p['position']:p for p in x['trace_a']};B={p['position']:p for p in x['trace_b']}
 ea,eb=x['contacts_a'],x['contacts_b'];sites={e['other_position']for e in ea+eb}
 for site in sites:
  a=[e for e in ea if e['other_position']==site];b=[e for e in eb if e['other_position']==site]
  rows.append({'framework_id':x['framework_id'],'instance_a':x['instance_a'],'instance_b':x['instance_b'],'both_known_publication':x['both_known_publication'],'other_position':site,'region':(A.get(site)or B[site])['region'],'aa_a':A.get(site,{}).get('aa'),'aa_b':B.get(site,{}).get('aa'),'contact_a':bool(a),'contact_b':bool(b),'preserved':bool(a and b),'cdr3_partner_a':';'.join(sorted(set(e['cdr3_position']+e['cdr3_aa']for e in a))),'cdr3_partner_b':';'.join(sorted(set(e['cdr3_position']+e['cdr3_aa']for e in b))),'backbone_involved_a':any('backbone'in e.get('atom_contact_type','')for e in a),'backbone_involved_b':any('backbone'in e.get('atom_contact_type','')for e in b),'cdr3_difference':x['cdr3_difference'],'shape_rmsd':x['cdr3_shape_rmsd']})
contacts=pd.DataFrame(rows);contacts.to_csv(R/'experimental_contact_conservation.csv',index=False)
cg=contacts[contacts.both_known_publication].groupby(['other_position','framework_id']).agg(preserved=('preserved','mean'),pairs=('preserved','size'))
contact_summary=cg.groupby('other_position').agg(frameworks=('pairs','size'),pairs=('pairs','sum'),framework_balanced_conservation=('preserved','mean')).reset_index()
contact_summary['base']=contact_summary.other_position.str.extract(r'(\d+)').astype(int);contact_summary.sort_values('base').drop(columns='base').to_csv(R/'experimental_contact_sites.csv',index=False)

# Model confidence of individual contact sites across all four ensemble members.
# The geometry output stores only selected-member contacts, so that field is
# explicitly not claimed to have per-contact ensemble certainty.
model_rows=[]
for r in coords.values():
 for e in r['contacts']:
  model_rows.append({'id':r['id'],'source':r['source'],'framework_id':r['framework_id'],'cdr3_length':r['length'],'architecture':r['framework_class'],'architecture_unanimous':r['unanimous_architecture'],**e})
pd.DataFrame(model_rows).to_csv(R/'predicted_contacts.csv',index=False)

c=duckdb.connect();depth=[]
for level in ['framework','cdr2','cdr1','both']:
 file=D/('framework_catalogue.parquet'if level=='framework'else'bins_'+level+'.parquet')
 for n in [2,5,10,50,100]:
  row=c.execute(f"SELECT count(*) groups,count(*) FILTER(WHERE min_cdr3<max_cdr3)variable_length_groups,median(max_cdr3-min_cdr3)median_length_range FROM read_parquet('{file}')WHERE n_domains>=?",[n]).df().iloc[0].to_dict()
  depth.append({'level':level,'minimum_domains':n,**row})
pd.DataFrame(depth).to_csv(R/'length_diversity_by_observation_depth.csv',index=False)
summary['identical_outside_length_variable_fraction']=247097/1249456
(R/'findings_summary.json').write_text(json.dumps(summary,indent=2))
log(summary)
