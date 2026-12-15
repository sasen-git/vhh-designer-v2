"""Descriptive paired comparisons with framework-cluster uncertainty."""
from common import *
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
from sklearn.metrics import adjusted_rand_score
cal=pd.read_csv(R/'calibration.csv');o=pd.read_csv(R/'overlap_combined.csv');dates=pd.read_csv(R/'reference_dates.csv');cal=cal.drop(columns=['release_date','deposition_date']);cal['pdb']=cal.instance.str.split('-').str[0].str[-4:];cal=cal.merge(dates[['pdb','release_date','deposition_date']],on='pdb',validate='many_to_one').merge(o[['id','combined_tier']],on='id',validate='many_to_one')
source=pd.read_csv(ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_summary.csv').rename(columns={'INSTANCE':'instance'});cal=cal.merge(source[['instance','antigen_name','antigen_type','antigen_chain']],on='instance',validate='many_to_one');cal.to_csv(R/'calibration_audited.csv',index=False)
def summary(g):
 return {'n':len(g),'frameworks':g.framework_id.nunique(),'publications_or_pdb_labels':g.citation.nunique(),'median_cdr3_rmsd':float(g.cdr3_rmsd.median()),'mean_cdr3_rmsd':float(g.cdr3_rmsd.mean()),'p90_cdr3_rmsd':float(g.cdr3_rmsd.quantile(.9)),'fraction_under_2A':float((g.cdr3_rmsd<=2).mean()),'class_accuracy':float(g.correct_class.mean()),'balanced_accuracy_present_classes':float(g.groupby('observed_class').correct_class.mean().mean()),'majority_baseline':float(g.observed_class.value_counts().max()/len(g)),'median_site_jaccard':float(g.site_jaccard.median()),'median_edge_jaccard':float(g.edge_jaccard.median()),'observed_classes':g.observed_class.value_counts().to_dict()}
result={'all':{m:summary(g)for m,g in cal.groupby('model')},'by_combined_overlap':{tier:{m:summary(g)for m,g in h.groupby('model')}for tier,h in cal.groupby('combined_tier')},'native_models':'Four members each, native reference-free winner; no optional external refinement. Accuracy is selected-set calibration, not a prospective benchmark.'}
pivot=cal.pivot(index=['id','framework_id','combined_tier'],columns='model',values='cdr3_rmsd').reset_index();pivot['delta']=pivot.NanoBodyBuilder2-pivot.IgFold;rng=np.random.default_rng(2811);contrasts=[]
for name,g in [('all',pivot),*list(pivot.groupby('combined_tier'))]:
 # One mean error difference per exact framework, then equal-weight framework bootstrap.
 x=g.groupby('framework_id').delta.mean().to_numpy();bs=rng.choice(x,(10000,len(x)),replace=True).mean(1);contrasts.append({'subset':name,'n':len(g),'frameworks':len(x),'framework_equal_weight_mean_delta_NBB2_minus_IgFold':float(x.mean()),'bootstrap_95_low':float(np.quantile(bs,.025)),'bootstrap_95_high':float(np.quantile(bs,.975)),'caution':'Descriptive cluster bootstrap; selected sample and overlapping study histories limit generalization.'})
result['paired_framework_contrasts']=contrasts
rep=pd.read_csv(R/'model_comparison.csv');rep=rep[rep.source=='repertoire'];geom=pd.read_csv(R/'model_geometry.csv');result['repertoire']={'n':len(rep),'frameworks':rep.framework_id.nunique(),'same_contact_category_n':int(rep.same_class.sum()),'same_contact_category_fraction':float(rep.same_class.mean()),'median_between_model_cdr3_rmsd':float(rep.cdr3_rmsd.median()),'p90_between_model_cdr3_rmsd':float(rep.cdr3_rmsd.quantile(.9)),'median_edge_jaccard':float(rep.edge_jaccard.median()),'native_ensemble_unanimous':geom[geom.source=='repertoire'].groupby('model').ensemble_unanimous.sum().to_dict()}
pairs=pd.read_csv(R/'matched_pairs.csv');pairs=pairs[pairs.source=='repertoire'];clusters=[];co=[]
for cutoff in [1.5,2.,3.]:
 co.append({'cutoff_A':cutoff,'pairs':len(pairs),'agreement':float(((pairs.nbb2_rmsd<=cutoff)==(pairs.igfold_rmsd<=cutoff)).mean()),'nbb2_close_fraction':float((pairs.nbb2_rmsd<=cutoff).mean()),'igfold_close_fraction':float((pairs.igfold_rmsd<=cutoff).mean())})
 for (fw,L),g in pairs.groupby(['framework_id','length']):
  ids=sorted(set(g.id_a)|set(g.id_b));index={x:i for i,x in enumerate(ids)};labels=[];numbers=[]
  for model in ['nbb2','igfold']:
   d=np.zeros((len(ids),len(ids)))
   for row in g.itertuples():d[index[row.id_a],index[row.id_b]]=d[index[row.id_b],index[row.id_a]]=getattr(row,model+'_rmsd')
   assert len(g)==len(ids)*(len(ids)-1)//2
   lab=fcluster(linkage(squareform(d,checks=True),method='complete'),cutoff,criterion='distance');labels.append(lab);numbers.append(len(set(lab)))
  clusters.append({'framework_id':fw,'cdr3_length':int(L),'n':len(ids),'cutoff_A':cutoff,'nbb2_buckets':numbers[0],'igfold_buckets':numbers[1],'adjusted_rand_index':float(adjusted_rand_score(*labels))})
pd.DataFrame(clusters).to_csv(R/'shape_bucket_agreement.csv',index=False);result['matched_pair_threshold_agreement']=co;result['mean_within_framework_bucket_ARI']=pd.DataFrame(clusters).groupby('cutoff_A').adjusted_rand_index.mean().to_dict();result['contact_cutoff_sensitivity']={m:{k:float(g['correct_'+k].mean())for k in ['4p0','4p5','5p0']}for m,g in cal.groupby('model')};result['no_close_hit_date_range']=cal[cal.combined_tier=='no close hit detected'].release_date.agg(['min','max']).to_dict()
(R/'summary.json').write_text(json.dumps(result,indent=2));log(result)
