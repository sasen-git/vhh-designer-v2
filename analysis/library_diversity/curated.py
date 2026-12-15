"""Small-source adapters; leave every assay and native record retrievable."""
import csv, gzip, json, re, zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from collections import Counter
from functools import lru_cache
import antpack
import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
from build import PROJECT,LIB,OUT,snapshot,reader,q,log

ANNOTATOR=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
NAMES={'andd':'ANDD','asd':'ASD','avidbase':'AVIDbase','covabdab':'CoV-AbDab',
 'nanolas2':'NanoLAS2','nanomelt_supplements':'NanoMelt','nbthermo_repository':'NbThermo',
 'ncbi_protein':'NCBI Protein','ncbi_nuccore':'NCBI Nucleotide','plabdab_nano':'PLAbDab-nano',
 'therasabdab':'Thera-SAbDab','tnp_repository':'TNP','uniprot':'UniProt','nanosaurus':'NanoSaurus'}

def clean(seq):return re.sub(r'\s+','',seq or '').upper()

@lru_cache(maxsize=150000)
def domains(sequence):
    """Find non-overlapping numbered domains, keeping original construct offsets.

    No missing or ambiguous residue is imputed. Neither H numbering nor the
    consensus score establishes VHH biology; that assertion is source supplied.
    """
    sequence=clean(sequence)
    if not re.fullmatch('[ACDEFGHIKLMNPQRSTVWYX]{80,5000}',sequence):return ()
    todo=[(0,sequence)];out=[]
    while todo and len(out)<12:
        offset,s=todo.pop()
        a=ANNOTATOR.analyze_seq(s)
        if a[2]!='H' or a[1]<0.80:continue
        d,nums,start,end=ANNOTATOR.trim_alignment(s,a)
        if end<=start:continue
        labels=ANNOTATOR.assign_cdr_labels(nums,'H')
        fw=''.join(x for x,l in zip(d,labels)if l.startswith('fmwk'))
        cdr3=''.join(x for x,l in zip(d,labels)if l=='cdr3')
        positions=[int(re.match('[0-9]+',n)[0])for n in nums if re.match('[0-9]+',n)]
        eligible=bool(re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{90,170}',d) and 80<=len(fw)<=105
                      and positions and min(positions)<=3 and max(positions)>=127
                      and all(n in positions for n in [23,41,104,118]))
        out.append((d,fw,len(cdr3),eligible,offset+start,offset+end,a[1],a[3]))
        if start>=80:todo.append((offset,s[:start]))
        if len(s)-end>=80:todo.append((offset+end,s[end:]))
    return tuple(sorted(out,key=lambda x:x[4]))

def choose(src,j,r):
    seq=r.get('sequence_aa');accept=True;reason='source_labelled_vhh';study=''
    if src=='andd':accept=j.get('Ab_or_Nano')=='Nanobody/VHH';seq=j.get('Ab/Nano H_Chain AA');study=str(j.get('Provenance') or '')
    elif src=='asd':seq=j.get('Antibody heavy');study=str(j.get('detailed source')or '')
    elif src=='avidbase':seq=j.get('vhh_sequence');study=str(j.get('publication_doi')or '')
    elif src=='covabdab':accept=j.get('Ab or Nb')=='Nb';seq=j.get('VHorVHH');study=j.get('Sources','')
    elif src=='plabdab_nano':accept=j.get('type') in ['VHH','VHH/sdAb'];study=str(j.get('reference_title')or '')
    elif src=='therasabdab':
        fmt=str(j.get('Format',''))
        accept=bool(re.search('nanobody|VHH|single domains|single domain variable fragment;H',fmt,re.I))
        seq=j.get('HeavySequence');reason='single_domain_heavy_candidate';study=''
        if re.search('nanobody|VHH|camel|llama|alpaca',fmt+' '+str(j.get('Genetics (Bispecifics delimited with semicolon)','')),re.I):reason='source_labelled_vhh'
    elif src=='tnp_repository':accept='/VHH_'in r['source_member'];study='';reason='VHH_descriptor_panel'
    elif src=='nanolas2':seq=j.get('sequence');study=''
    elif src=='nanomelt_supplements':study=str(j.get('Source')or '')
    elif src=='nbthermo_repository':
        study=str(j.get('Info',{}).get('Reference',{}).get('DOI',''))
        seq=j.get('Sequence',{}).get('Raw',{}).get('value')
        if not seq:
            # These are explicitly AHo alignment gaps, not unknown residues.
            seq=(j.get('Sequence',{}).get('Aho',{}).get('value')or '').replace('-','')
    elif src=='nanosaurus':study=json.dumps(j.get('source'),ensure_ascii=False)
    elif src in ['uniprot','ncbi_protein']:reason='keyword_candidate_plus_H_domain'
    elif src=='ncbi_nuccore':accept=False;reason='handled_as_native_CDS_translations'
    return clean(seq),accept,reason,study

SCHEMA=pa.schema([('source',pa.string()),('file_id',pa.string()),('record_row',pa.int64()),
 ('member',pa.string()),('study',pa.string()),('run',pa.string()),('original_sequence',pa.string()),
 ('domain',pa.string()),('framework',pa.string()),('cdr3_length',pa.int16()),('eligible',pa.bool_()),
 ('normalization',pa.string()),('domain_start',pa.int32()),('domain_end',pa.int32()),
 ('annotation_identity',pa.float32()),('annotation_warning',pa.string()),('scope',pa.string()),('native_pointer_json',pa.string())])

def main():
    s=snapshot();p=OUT/'curated_observations.parquet'
    if p.exists():log('Reusing curated observations');return
    db=duckdb.connect();db.execute("SET memory_limit='2GB'; SET threads=2")
    writer=pq.ParquetWriter(str(p)+'.tmp',SCHEMA,compression='zstd');batch=[];qc=Counter()
    def emit(source,seq,file_id,row,member,study,scope,native):
        seq=clean(seq);ds=domains(seq);qc[(source,'input_records')]+=1
        if not ds:qc[(source,'no_numberable_domain')]+=1
        for d,fw,c3,ok,start,end,score,warning in ds:
            qc[(source,'eligible_domains' if ok else 'incomplete_or_ambiguous_domains')]+=1
            batch.append(dict(source=source,file_id=file_id,record_row=row,member=member,study=study,run='',
                original_sequence=seq,domain=d,framework=fw,cdr3_length=c3,eligible=ok,
                normalization='AntPack_0.3.8.6.3_imgt',domain_start=start,domain_end=end,
                annotation_identity=score,annotation_warning=warning,scope=scope,native_pointer_json=json.dumps(native)))
        if len(batch)>=10000:writer.write_table(pa.Table.from_pylist(batch,schema=SCHEMA));batch.clear()
    for src,t in s['curated']['tables'].items():
        if src=='measured_assays':continue # linked separately, not another sequence database
        source=NAMES[src];log('Curated',source)
        for r in pq.read_table(LIB/t['path']).to_pylist():
            j=json.loads(r['record_json'])
            if src=='ncbi_nuccore':
                root=ET.fromstring(j['native_record_xml']);found=0
                for feature in root.findall('.//GBFeature'):
                    if feature.findtext('GBFeature_key')!='CDS':continue
                    qualifiers={v.findtext('GBQualifier_name'):v.findtext('GBQualifier_value')for v in feature.findall('.//GBQualifier')}
                    seq=qualifiers.get('translation')
                    if not seq:continue
                    found+=1
                    emit(source,seq,r['source_file_id'],r['source_row'],r['source_member'],'','native_CDS_translation_candidate',{'accession':j['accession'],'cds_location':feature.findtext('GBFeature_location'),'protein_id':qualifiers.get('protein_id')})
                qc[(source,'records_without_CDS_translation')]+=not found
                continue
            seq,accept,scope,study=choose(src,j,r)
            if not accept:qc[(source,'outside_VHH_scope')]+=1;continue
            emit(source,seq,r['source_file_id'],r['source_row'],r['source_member'],study,scope,{'curated_path':t['path'],'source_row':r['source_row'],'source_member':r['source_member']})
            if src=='therasabdab':
                extra=clean(j.get('HeavySequence(ifbispec)'))
                if len(extra)>=80:
                    emit(source,extra,r['source_file_id'],r['source_row'],r['source_member'],study,scope,{'curated_path':t['path'],'source_row':r['source_row'],'field':'HeavySequence(ifbispec)'})
    # Include non-NGS INDI references once per native source pointer. The index
    # metadata points to complete source tables, including original assay fields.
    paths=next(v['paths']for k,v in s['indi'].items()if k.endswith('sequences_index'))
    sql="SELECT sequence_id,primary_sequence,unnest(list_filter(metadata,lambda x: x['dataset']!='unpaired_ngs')) m FROM "+reader(paths)
    cur=db.execute(sql)
    for b in cur.to_arrow_reader(10000):
        for r in b.to_pylist():
            m=dict(r['m']);meta=json.loads(m['metadata']);study=str(meta.get('bioproject')or meta.get('doi')or '')
            emit('INDI2',r['primary_sequence'],'sequences_index:'+r['sequence_id'],None,m['dataset'],study,'source_labelled_vhh',meta)
    # Native structural metadata from the verified snapshots, not coordinate-only
    # reconstruction (which would confuse absent density with sequence deletions).
    for f in s['files']:
        if f['source']=='sabdab2' and f['relative_path'].endswith('_summary.csv'):
            with (LIB/f['local_path']).open()as handle:
                for n,j in enumerate(csv.DictReader(handle),1):
                    scope='single_domain_heavy_candidate'
                    if re.search('lama|vicugna|camelus|vhh|nanobody',str(j.get('heavy_species',''))+' '+j.get('compound',''),re.I):scope='source_labelled_vhh'
                    emit('SAbDab2',j['VH'],f['id'],n,'', '',scope,{'instance':j['INSTANCE'],'pdb':j['PDB'],'source_file_id':f['id'],'source_row':n})
        if f['source']=='na_structural' and f['relative_path'].endswith('_delta.zip'):
            with zipfile.ZipFile(LIB/f['local_path'])as z:
                active=set()
                for n in sorted(n for n in z.namelist()if re.search(r'_delta_log/\d{20}\.json$',n)):
                    for line in z.read(n).decode().splitlines():
                        act=json.loads(line)
                        if 'add'in act:active.add(act['add']['path'])
                        if 'remove'in act:active.discard(act['remove']['path'])
                for n in sorted(active):
                    actual=next(m for m in z.namelist()if m==n or m.endswith('/'+n))
                    pf=pq.ParquetFile(z.open(actual));cols=[c for c in pf.schema_arrow.names if c not in ['protein','protein1','protein2','pairwise']]
                    for row,j in enumerate(pf.read(columns=cols).to_pylist(),1):
                        emit('NAStructuralDB',j.get('chain_seq')or j.get('nanobody_seq'),f['id'],row,actual,'','source_labelled_vhh',j)
    if batch:writer.write_table(pa.Table.from_pylist(batch,schema=SCHEMA))
    writer.close();Path(str(p)+'.tmp').replace(p)
    (OUT/'curated_qc.json').write_text(json.dumps({src:{k:v for (ss,k),v in qc.items()if ss==src}for src,_ in qc},indent=2))
    log('Finished curated',dict(qc))

if __name__=='__main__':main()
