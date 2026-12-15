"""Index small curated resources while retaining native records and assay context.

Source records remain separate even when their amino-acid hashes match. Numeric
assay values are normalized only for explicitly identified endpoints and units;
the original value, method, conditions and publication fields remain available.
"""
import csv,gzip,hashlib,io,json,os,re,zipfile,xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
import openpyxl
import pyarrow as pa
import pyarrow.parquet as pq
from library import ROOT,connect,now
from index_oas import digest_sequence

DEST=ROOT/'derived/curated-v1'
SCHEMA=pa.schema([('source',pa.string()),('source_file_id',pa.string()),('source_member',pa.string()),('source_row',pa.int64()),('sequence_aa',pa.string()),('aa_sha256',pa.binary(32)),('sequence_nt',pa.string()),('nt_sha256',pa.binary(32)),('evidence_kind',pa.string()),('record_json',pa.string())])
ASSAY_SCHEMA=pa.schema([(k,pa.string())for k in ['source','source_file_id','source_record_id','sequence_aa','endpoint','method','unit','value_original','reference','context_json']]+[('aa_sha256',pa.binary(32)),('value_numeric',pa.float64())])

def string(v):
    return v.isoformat() if hasattr(v,'isoformat') else v
def encoded(v):return json.dumps(v,default=string,ensure_ascii=False,separators=(',',':'))
def full_sequence(record):
    for key in ['Sequence','sequence','Antibody heavy','Ab/Nano H_Chain AA','VH or VHH','VH','Heavy chain','Heavy Sequence','sequence_aa']:
        s=record.get(key)
        if isinstance(s,str) and len(s.strip())>=50 and re.fullmatch(r'[A-Za-z\s*.-]+',s):return ''.join(s.split()).upper()
    return None
def headers(values):
    seen=Counter();out=[]
    for n,v in enumerate(values):
        key=str(v).strip() if v is not None else f'unnamed_{n+1}'
        seen[key]+=1;out.append(key if seen[key]==1 else key+'__'+str(seen[key]))
    return out
def xlsx_records(file,header_row=1):
    book=openpyxl.load_workbook(file,read_only=True,data_only=True)
    try:
        for sheet in book:
            rows=iter(sheet.values)
            for _ in range(header_row-1):next(rows)
            names=headers(next(rows))
            for i,values in enumerate(rows,header_row+1):
                if not any(v is not None for v in values):continue
                yield sheet.title,i,{k:string(v)for k,v in zip(names,values)}
    finally:book.close()
def csv_records(file,delimiter=','):
    reader=csv.reader(file,delimiter=delimiter);names=headers(next(reader))
    for n,values in enumerate(reader,2):
        if not values:continue
        if len(values)>len(names):raise ValueError('CSV row has more values than its header')
        yield '',n,dict(zip(names,values))

class Sink:
    def __init__(self,name,schema=SCHEMA):
        DEST.mkdir(parents=True,exist_ok=True);self.path=DEST/(name+'.parquet');self.tmp=self.path.with_suffix('.parquet.part');self.writer=pq.ParquetWriter(self.tmp,schema,compression='zstd');self.schema=schema;self.batch=[];self.n=0
    def append(self,r):
        self.batch.append(r);self.n+=1
        if len(self.batch)>=2048:self.flush()
    def flush(self):
        if self.batch:self.writer.write_table(pa.Table.from_pylist(self.batch,schema=self.schema));self.batch=[]
    def close(self):self.flush();self.writer.close();os.replace(self.tmp,self.path);return {'rows':self.n,'bytes':self.path.stat().st_size,'path':str(self.path.relative_to(ROOT))}

def numeric(v):
    # Inequalities, ranges and annotations are deliberately not coerced.
    try:return float(v) if re.fullmatch(r'-?\d+(?:\.\d+)?',str(v).strip())else None
    except (ValueError,TypeError):return None
def add_assay(sink,row,record_id,seq,endpoint,method,unit,value,reference,context):
    if value is None or value=='':return
    sink.append({'source':row['source'],'source_file_id':row['id'],'source_record_id':str(record_id),'sequence_aa':seq,'aa_sha256':digest_sequence(seq),'endpoint':endpoint,'method':method,'unit':unit,'value_original':str(value),'value_numeric':numeric(value),'reference':str(reference)if reference is not None else None,'context_json':encoded(context)})

def build():
    with connect() as c:files=[dict(r)for r in c.execute("SELECT * FROM files WHERE status='verified' ORDER BY source,relative_path")]
    sinks={};assays=Sink('measured_assays',ASSAY_SCHEMA);manifest={'updated_at':now(),'tables':{},'raw_sha256':{},'limitations':['Source rows are observations, not independent animals or clones.','Raw field strings and native numbering schemes are preserved; no common numbering is inferred.','Measured assays are not deduplicated across publications or databases.']}
    def add(row,member,n,record,seq=None,kind='curated_metadata',nt=None):
        sink=sinks.setdefault(row['source'],None)
        if sink is None:sink=sinks[row['source']]=Sink(row['source'])
        seq=seq or full_sequence(record)
        sink.append({'source':row['source'],'source_file_id':row['id'],'source_member':member,'source_row':n,'sequence_aa':seq,'aa_sha256':digest_sequence(seq),'sequence_nt':nt,'nt_sha256':digest_sequence(nt),'evidence_kind':kind,'record_json':encoded(record)})
        manifest['raw_sha256'][row['id']]=row['sha256']
        if row['source']=='nanomelt_supplements':
            value=record.get('Measured apparent melting temperature',record.get('Measured Tm (C)'))
            method=record.get('Experimental method used',record.get('Technique'))
            add_assay(assays,row,record.get('Id',record.get('ID')),seq,'apparent_melting_temperature',method,'C',value,record.get('Source'),record)
    selected={'asd','nanolas2','plabdab_nano','therasabdab','covabdab','andd','avidbase','nanomelt_supplements'}
    for row in files:
        p=ROOT/row['local_path'];source=row['source']
        if p.name=='Data_dictionary.csv':continue # Documentation, not sequence observations.
        # Keep every provider export in raw storage; use one equivalent export
        # in the query layer, so CSV/XLSX and subset/all pairs are not doubled.
        if source=='therasabdab' and p.suffix=='.xlsx':continue
        if source=='plabdab_nano' and p.name!='all_sequences.csv.gz':continue
        if source=='avidbase' and p.name=='annotation_input_table_MANUAL.xlsx':continue
        if source in selected and p.name.endswith(('.csv','.csv.gz','.tsv','.xlsx')):
            if p.suffix=='.xlsx':
                h=4 if p.name.endswith('SM6730.xlsx')else 1
                iterator=xlsx_records(p,h)
                for member,n,record in iterator:add(row,member,n,record,kind='experimental_assay_collection'if source=='nanomelt_supplements'else 'mixed_native_annotations')
            else:
                opener=gzip.open if p.suffix=='.gz'else open
                with opener(p,'rt',encoding='utf-8-sig',newline='') as f:
                    for member,n,record in csv_records(f,'\t'if p.suffix=='.tsv'else ','):add(row,member,n,record,kind='mixed_native_annotations')
        elif source=='nbthermo_repository' and p.suffix=='.zip':
            with zipfile.ZipFile(p) as z:
                member=next(n for n in z.namelist()if n.endswith('dashboard/data/database.json'))
                for n,record in enumerate(json.loads(z.read(member)),1):
                    seq=record['Sequence']['Raw']['value'];add(row,member,n,record,seq,'experimental_assay_collection')
                    ref=record['Info']['Reference']['DOI']
                    for method,measurement in record['Tm'].items():
                        refolding=method=='Refolding (%)'
                        add_assay(assays,row,record['id'],seq,'refolding_percentage'if refolding else 'apparent_melting_temperature',method,'%'if refolding else 'C',measurement.get('value'),ref,{'notes':measurement.get('notes'),'origin':record.get('Origin'),'native_record_id':record['id']})
                    for method,measurement in record['Yield (mg/L)'].items():add_assay(assays,row,record['id'],seq,'expression_yield',method,'mg/L',measurement.get('value'),ref,measurement)
        elif source=='tnp_repository' and p.suffix=='.zip':
            with zipfile.ZipFile(p) as z:
                for member in z.namelist():
                    if '/paper_data/'not in member or not member.endswith('.csv'):continue
                    kind='experimental_assay_IgG_fusion'if '/invitro_descriptors/'in member else 'computed_descriptor'
                    with io.TextIOWrapper(z.open(member),encoding='utf-8-sig',newline='')as f:
                        for _,n,record in csv_records(f):add(row,member,n,record,kind=kind)
        elif source=='uniprot' and p.suffix=='.json':
            for n,record in enumerate(json.loads(p.read_text())['results'],1):add(row,'',n,record,record['sequence']['value'],'keyword_candidate_identity_unreviewed')
        elif source in ('ncbi_protein','ncbi_nuccore') and p.suffix=='.xml':
            n=0
            for _,element in ET.iterparse(p,events=('end',)):
                if element.tag!='GBSeq':continue
                n+=1;sequence=element.findtext('GBSeq_sequence');record={'accession':element.findtext('GBSeq_accession-version'),'definition':element.findtext('GBSeq_definition'),'organism':element.findtext('GBSeq_organism'),'native_record_xml':ET.tostring(element,encoding='unicode')}
                add(row,'',n,record,seq=sequence.upper()if source=='ncbi_protein'and sequence else None,nt=sequence.upper()if source=='ncbi_nuccore'and sequence else None,kind='keyword_candidate_identity_unreviewed');element.clear()
    # Pagination can repeat entries: retain every distinct native record version,
    # aggregate its source pointers, and audit coverage against the full FASTA.
    nano={}
    for row in files:
        if row['source']!='nanosaurus' or not row['relative_path'].endswith('.json'):continue
        for n,record in enumerate(json.loads((ROOT/row['local_path']).read_text()).get('results',[]),1):
            key=(record['nanosaurus_id'],hashlib.sha256(encoded(record).encode()).hexdigest())
            if key not in nano:nano[key]=(row,n,record,[])
            nano[key][3].append({'file_id':row['id'],'row':n})
    for row,n,record,pointers in nano.values():add(row,'public_query',n,dict(record,archive_source_pointers=pointers),record['nanobody']['sequence'])
    if nano:
        fasta=ROOT/'catalog/nanosaurus_fasta.txt';ids={line[1:].split('|',1)[0]for line in fasta.read_text().splitlines()if line.startswith('>')}
        got={key[0]for key in nano};manifest['nanosaurus_coverage']={'fasta_ids':len(ids),'metadata_ids':len(got),'record_versions':len(nano),'missing':sorted(ids-got),'extra':sorted(got-ids)}
        if ids!=got:raise ValueError('NanoSaurus metadata/FASTA coverage mismatch')
    for name,sink in sinks.items():manifest['tables'][name]=sink.close()
    manifest['tables']['measured_assays']=assays.close();(ROOT/'catalog/curated_index.json').write_text(json.dumps(manifest,indent=2));return manifest

if __name__=='__main__':print(json.dumps(build(),indent=2))
