"""Verified IMGT alignment of the 17 alpaca VHH references in Wang 2024 Table S3."""
from pathlib import Path
import collections,csv,hashlib,itertools,json,statistics,zipfile
import xml.etree.ElementTree as ET
import antpack
from Bio import SeqIO
from Bio.Seq import Seq

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
OUT=HERE/'results/vhh17';OUT.mkdir(exist_ok=True)
REF=ROOT/'analysis/association_atlas/references'
TETRAD=[42,49,50,52]
VERNIER=[2,4,41,47,52,66,67,68,69,71,76,78,82,87,89,91,94]
REGIONS=[('FR1',1,26),('CDR1',27,38),('FR2',39,55),('CDR2',56,65),('FR3',66,104)]
def region(p):return next(n for n,a,b in REGIONS if a<=p<=b)

# Membership and FR2 sequences come from the published supplementary table.
with zipfile.ZipFile(HERE/'sources/wang_2024_supplement.pptx') as z:
    slide=ET.fromstring(z.read('ppt/slides/slide3.xml'))
ns={'a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
published=[]
for row in slide.findall('.//a:tr',ns):
    cells=[''.join(t.text or '' for t in c.findall('.//a:t',ns)) for c in row.findall('a:tc',ns)]
    if cells and '|IGHV' in cells[0]:
        accession,name=cells[0].split('|');published.append({'name':name,'accession':accession,'fr2':cells[1]})
assert len(published)==17 and len({r['name'] for r in published})==17
raw={r.description.split('|')[1]:r for r in SeqIO.parse(REF/'IGHV.fasta','fasta')}
translated=json.loads((REF/'translated.json').read_text())
old={r['name']:r['aa'] for r in translated['functional_references']}
annot=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
refs=[]
for entry in published:
    record=raw[entry['name']];header=record.description.split('|')
    assert header[0]==entry['accession'] and header[2]=='Vicugna pacos' and header[3]=='F'
    dna=str(record.seq).upper().replace('.','-')
    aa=str(Seq(dna[:312]).translate(gap='-'))
    assert len(aa)==104 and aa==old[entry['name']][:104]
    assert aa[38:55]==entry['fr2']
    expected=[str(i+1) for i,a in enumerate(aa) if a!='-']
    observed=annot.analyze_seq(aa.replace('-',''))[0]
    assert observed==expected,(entry['name'],observed,expected)
    refs.append({**entry,'aligned':aa,'sequence':aa.replace('-',''),
                 'tetrad':''.join(aa[p-1] for p in TETRAD),
                 'vernier':''.join(aa[p-1] for p in VERNIER),
                 'cdr1':aa[26:38].replace('-',''),'cdr2':aa[55:65].replace('-',''),
                 'partial_3prime':"partial in 3'" in record.description})
occupied=[p for p in range(1,105) if any(r['aligned'][p-1]!='-' for r in refs)]
columns=[]
for p in occupied:
    counts=collections.Counter(r['aligned'][p-1] for r in refs)
    columns.append({'position':p,'region':region(p),'tetrad':p in TETRAD,'vernier':p in VERNIER,
                    'counts':dict(sorted(counts.items())),'variable':len(counts)>1,
                    'consensus':sorted(counts,key=lambda x:(-counts[x],x))[0]})
pairs=[]
for a,b in itertools.combinations(refs,2):
    union=[p for p in occupied if a['aligned'][p-1]!='-' or b['aligned'][p-1]!='-']
    changes=[{'position':p,'region':region(p),'a':a['aligned'][p-1],'b':b['aligned'][p-1]} for p in union if a['aligned'][p-1]!=b['aligned'][p-1]]
    pairs.append({'a':a['name'],'b':b['name'],'compared':len(union),'matches':len(union)-len(changes),
                  'identity':(len(union)-len(changes))/len(union),'changes':changes})
identities=[p['identity'] for p in pairs]
summary={'reference_count':17,'occupied_columns':len(occupied),'invariant_columns':sum(not c['variable']for c in columns),
         'variable_columns':sum(c['variable']for c in columns),'pair_count':len(pairs),
         'pair_identity_min':min(identities),'pair_identity_median':statistics.median(identities),
         'pair_identity_max':max(identities),'tetrad_counts':dict(collections.Counter(r['tetrad']for r in refs)),
         'variable_columns_by_region':dict(collections.Counter(c['region']for c in columns if c['variable'])),
         'closest_pairs':[p for p in pairs if p['identity']==max(identities)]}
data={'references':refs,'positions':occupied,'columns':columns,'pairs':pairs,'summary':summary,
      'tetrad_positions':TETRAD,'vernier_positions':VERNIER,'regions':REGIONS,
      'scope':'Alpaca *01 reference alleles listed in Wang et al. 2024 Table S3. IMGT1–104 only; not mature full VHH sequences.',
      'identity_definition':'Exact amino-acid matches / columns occupied in either member of the pair; a one-sided gap is a mismatch; shared gaps are excluded.',
      'provenance':{'membership':'Wang et al. 2024, Table S3 in Presentation1.pptx, slide3',
       'paper':'https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2024.1447212/full',
       'supplement_download':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11588638/supplementaryFiles',
       'reference_url':translated['source'],'reference_download_date':translated['download_date'],
       'fasta_sha256':hashlib.sha256((REF/'IGHV.fasta').read_bytes()).hexdigest(),
       'supplement_sha256':hashlib.sha256((HERE/'sources/wang_2024_supplement.pptx').read_bytes()).hexdigest(),
       'validation':'All 17 membership/accessions and FR2 strings match Table S3; DNA translations match preserved translations; fresh AntPack numbering agrees at every displayed residue.'}}
(OUT/'alignment.json').write_text(json.dumps(data,indent=2)+'\n')
(OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
with (OUT/'aligned_references.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['gene','accession','tetrad','vernier','CDR1','CDR2']+[f'IMGT{p}'for p in range(1,105)])
    for r in refs:w.writerow([r['name'],r['accession'],r['tetrad'],r['vernier'],r['cdr1'],r['cdr2']]+list(r['aligned']))
(OUT/'aligned_references.fasta').write_text(''.join('>'+r['name']+'|'+r['accession']+'|alpaca|IMGT1-104\n'+r['aligned']+'\n'for r in refs))
with (OUT/'pairwise_identity.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['gene_a','gene_b','compared_positions','matches','identity_percent','differences'])
    for p in pairs:w.writerow([p['a'],p['b'],p['compared'],p['matches'],round(100*p['identity'],4),'; '.join(str(c['position'])+':'+c['a']+'>'+c['b']for c in p['changes'])])
print(json.dumps(summary,indent=2))
