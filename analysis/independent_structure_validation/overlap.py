"""Exact and exhaustive nearest-neighbour audit of published supervision pools."""
from common import *
import subprocess,collections
cases=json.loads((I/'cases.json').read_text())['cases'];train=pd.read_parquet(D/'training_sequences.parquet');failed=pd.read_csv(R/'training_unannotated_sequences.csv');split=pd.read_csv(ROOT/'benchmarks/nanobodybuilder2/references/upstream_nanobody_data.csv')
nbb_train=set(split.loc[split['set']=='train/val','PDB'].str.lower());nbb_test=set(split.loc[split['set']=='test','PDB'].str.lower());ig_pdb={Path(x).stem.lower()for x in train.loc[train.dataset=='sabdab','source_id']}
binary=D/'nearest';subprocess.run(['c++','-O3','-std=c++17',str(HERE/'nearest.cpp'),'-o',str(binary)],check=True)
queries=D/'nearest_queries.tsv';queries.write_text(''.join(c['id']+'\t'+c['sequence']+'\t'+c['cdr3']+'\n'for c in cases));out=[]
for model,slug in [('NanoBodyBuilder2','nbb2'),('IgFold','igfold')]:
 pool=train[train.model==model].drop_duplicates('sequence').reset_index(drop=True);p=D/f'{slug}_nearest_pool.tsv';p.write_text(''.join(str(i)+'\t'+r.sequence+'\t'+r.cdr3+'\n'for i,r in pool.iterrows()));dest=D/f'{slug}_nearest.tsv'
 log('Exhaustive nearest sequence search: '+model);subprocess.run([str(binary),str(queries),str(p),str(dest)],check=True);near=pd.read_csv(dest,sep='\t').set_index(['id','field'])
 raw=train[train.model==model].raw_sequence.tolist()+failed.loc[failed.model==model,'raw_sequence'].tolist()
 for c in cases:
  pdb=c.get('instance','').split('-')[0][-4:].lower()if c.get('instance')else'';a=near.loc[c['id'],'domain'];b=near.loc[c['id'],'cdr3'];ap=pool.iloc[int(a.pool_row)];bp=pool.iloc[int(b.pool_row)]
  q=train[train.model==model];exact=q[q.sequence==c['sequence']];exact_c3=q[q.cdr3==c['cdr3']];exact_fw=q[q.framework_key==c['framework_key']]
  member=(pdb in nbb_train)if model=='NanoBodyBuilder2'else(pdb in ig_pdb)
  rec={'id':c['id'],'source':c['source'],'instance':c.get('instance',''),'model':model,'pdb_in_supervision_pool':member,'pdb_in_author_test':pdb in nbb_test if model=='NanoBodyBuilder2'else False,'exact_domain':len(exact)>0,'full_query_in_raw_sequence':any(c['sequence']in x for x in raw),'exact_cdr3':len(exact_c3)>0,'exact_framework':len(exact_fw)>0,'domain_similarity':float(a.similarity),'domain_edits':int(a.distance),'nearest_domain_source':ap.source_id,'nearest_domain_dataset':ap.dataset,'nearest_domain_sequence':ap.sequence,'cdr3_similarity':float(b.similarity),'cdr3_edits':int(b.distance),'nearest_cdr3_source':bp.source_id,'nearest_cdr3_dataset':bp.dataset,'nearest_cdr3_sequence':bp.cdr3,'exact_domain_sources':';'.join(sorted(set(exact.source_id))),'exact_cdr3_sources':';'.join(sorted(set(exact_c3.source_id)))}
  rec['tier']='direct/exact'if member or rec['exact_domain']or rec['full_query_in_raw_sequence']else'close homologue'if rec['domain_similarity']>=.9 or rec['cdr3_similarity']>=.8 else'no close hit detected';out.append(rec)
 pd.DataFrame(out).to_csv(R/'training_overlap.csv',index=False);log(f'{model} complete')
df=pd.DataFrame(out);tierorder={'direct/exact':0,'close homologue':1,'no close hit detected':2};combined=[]
for cid,g in df.groupby('id'):
 c=next(c for c in cases if c['id']==cid);combined.append({'id':cid,'source':c['source'],'instance':c.get('instance',''),'combined_tier':min(g.tier,key=tierorder.get),'any_exact_cdr3':bool(g.exact_cdr3.any()),'max_domain_similarity':float(g.domain_similarity.max()),'max_cdr3_similarity':float(g.cdr3_similarity.max())})
pd.DataFrame(combined).to_csv(R/'overlap_combined.csv',index=False)
audit=json.loads((R/'training_sequence_audit.json').read_text());audit['annotation']='IMGT via AntPack; 71 unannotated IgFold heavy sequences retained separately and included in exact/substring checks; their CDR3 similarity cannot be assessed.';audit['nbb2_unresolved']='7joo-K has extensive X residues in current public sequence; no reliable full-domain similarity claim for that entry.';audit['similarity']='1 - global unit-cost Levenshtein distance / max(lengths), exhaustive nearest search, including insertions/deletions. Not substitution-matrix identity.';audit['thresholds']={'domain_close':.9,'cdr3_close':.8};audit['threshold_meaning']='Conservative screening thresholds, not established boundaries of model independence; calibration selection was not prospectively held out.'
(R/'training_sequence_audit.json').write_text(json.dumps(audit,indent=2));log(df.groupby(['source','model','tier']).size().to_dict())
