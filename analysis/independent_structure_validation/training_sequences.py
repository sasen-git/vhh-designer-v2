"""Recover auditable heavy-domain sequences, preserving dataset and source membership."""
from common import *
import zipfile,io,collections,antpack,gemmi
from Bio import SeqIO
ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');cache={};rows=[];failed=[];audit=collections.Counter()
def annotate(seq):
 if seq not in cache:
  if not seq or set(seq)-set('ACDEFGHIKLMNPQRSTVWY'):cache[seq]=None
  else:
   a=ann.analyze_seq(seq)
   if a[2]!='H'or a[1]<.65:cache[seq]=None
   else:
    domain,labels,lo,hi=ann.trim_alignment(seq,a);cdr3=''.join(x for x,p in zip(domain,labels)if region(p)=='CDR3');fw='|'.join(''.join(x for x,p in zip(domain,labels)if l<=int(re.match(r'\d+',p)[0])<=h)for l,h in [(1,26),(39,55),(66,104),(118,128)])
    cache[seq]={'sequence':domain,'cdr3':cdr3,'framework_key':fw,'framework_id':hashlib.sha256(fw.encode()).hexdigest(),'imgt_identity':float(a[1])}if cdr3 else None
 return cache[seq]
for archive in ['sabdab','af_oas_paired','af_oas_unpaired']:
 with zipfile.ZipFile(D/'training_archives'/f'{archive}.zip')as z:
  files=[n for n in z.namelist()if n.endswith(('.fasta','.fa'))and not Path(n).name.startswith('._')and '__MACOSX'not in Path(n).parts]
  for name in files:
   for record in SeqIO.parse(io.StringIO(z.read(name).decode()),'fasta'):
    if record.id.endswith(':L'):continue
    seq=str(record.seq);r=annotate(seq);audit[archive+'_heavy_input']+=1
    if r:rows.append({'model':'IgFold','dataset':archive,'source_id':name,'raw_sequence':seq,**r});audit[archive+'_annotated']+=1
    else:
     audit[archive+'_failed_annotation']+=1
     failed.append({'model':'IgFold','dataset':archive,'source_id':name,'raw_sequence':seq})
 log(dict(audit))
split=pd.read_csv(ROOT/'benchmarks/nanobodybuilder2/references/upstream_nanobody_data.csv');train=set(split.loc[split['set']=='train/val','PDB'].str.lower());summary=pd.read_csv(ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_summary.csv');seen=set()
for row in summary.itertuples():
 pdb=row.PDB[-4:].lower()
 if pdb not in train:continue
 r=annotate(row.VH)
 if r:rows.append({'model':'NanoBodyBuilder2','dataset':'author_train_or_validation','source_id':row.INSTANCE,'raw_sequence':row.VH,**r});seen.add(pdb)
for path in sorted((D/'nbb2_missing_references').glob('*.cif')):
 block=gemmi.cif.read(str(path)).sole_block()
 for entity,txt in block.find('_entity_poly.',['entity_id','pdbx_seq_one_letter_code_can']):
  seq=re.sub(r'\s+','',gemmi.cif.as_string(txt));tail=seq;part=0
  while len(tail)>=75:
   r=annotate(tail)
   if r is None:break
   rows.append({'model':'NanoBodyBuilder2','dataset':'author_train_or_validation','source_id':path.stem+':entity'+entity+':domain'+str(part),'raw_sequence':tail,**r});seen.add(path.stem);offset=tail.find(r['sequence'])+len(r['sequence']);tail=tail[offset:];part+=1
pd.DataFrame(failed).to_csv(R/'training_unannotated_sequences.csv',index=False)
data=pd.DataFrame(rows);data.to_parquet(D/'training_sequences.parquet',index=False,compression='zstd');audit.update(nbb2_manifest_pdbs=len(train),nbb2_recovered_pdbs=len(seen),nbb2_sequence_rows=int(data.model.eq('NanoBodyBuilder2').sum()),igfold_unique_domains=data[data.model=='IgFold'].sequence.nunique(),nbb2_unique_domains=data[data.model=='NanoBodyBuilder2'].sequence.nunique())
result={'counts':dict(audit),'nbb2_missing_training_pdbs':sorted(train-seen),'nbb2_manifest_sha256':sha(ROOT/'benchmarks/nanobodybuilder2/references/upstream_nanobody_data.csv'),'nbb2_chain_provenance':'Current public SAbDab/PDB heavy domains from PDB IDs marked train/val; conservative candidate pool, not an original chain-level training dump. Validation is not separable.','igfold_scope':'Published SAbDab and AlphaFold OAS augmentation FASTA archives; train versus validation not separable. AntiBERTy language-model pretraining overlap not fully audited.','annotation':'IMGT via AntPack; retained raw sequence for exact/substring checks even when it differs from trimmed domain. Failed heavy annotations are counted.'}
(R/'training_sequence_audit.json').write_text(json.dumps(result,indent=2));log(result)
