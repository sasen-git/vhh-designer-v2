"""Assemble and verify the portable germline-tab handoff; does not build visuals."""
from pathlib import Path
import collections,hashlib,json,shutil,zipfile
from Bio import SeqIO
from Bio.Seq import Seq

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
G=ROOT/'analysis/germline_relationships'
R=G/'results'
def read(p):return json.loads(p.read_text())
def write(p,d):p.write_text(json.dumps(d,indent=2)+'\n')
alignment=read(R/'vhh17/alignment.json');examples=read(R/'visual_examples.json')
worked=read(R/'vdj_example_map.json');provider=read(R/'vdj_example_provider.json')
obs=next(r for r in examples['loops'] if r['L']==16)
worked['sequence']=obs['sequence'];worked['numbered']=obs['numbered']
worked['tetrad']=obs['tetrad'];worked['vernier_signature']=obs['vernier']
ref65=next(r for r in alignment['references'] if r['name']=='IGHV3S65*01')
worked['reference_comparison']={'gene':'IGHV3S65*01','reference_translation_through_C104':ref65['sequence'],
 'matching_amino_acids':95,'compared_amino_acids':96,'differences':[{'imgt':'2','reference':'L','observed':'V'}],
 'interpretation':'Difference from the assigned reference, not a proven mutation event.'}

genomes=[]
for name,acc in [('IGHV3S61*01','AM939757'),('IGHV3S62*01','AM939758')]:
    rec=SeqIO.read(G/'sources'/f'{acc}.embl','embl')
    src=next(f for f in rec.features if f.type=='source')
    cds=next(f for f in rec.features if f.type=='CDS')
    genomes.append({'reference':name,'accession':acc,'dna':str(rec.seq).upper(),'length_nt':len(rec),
        'record_molecule_type':rec.annotations['molecule_type'],'source_qualifiers':src.qualifiers,
        'original_gene':cds.qualifiers['gene'][0],'translation':cds.qualifiers['translation'][0],
        'url':'https://www.ebi.ac.uk/ena/browser/view/'+acc,'sha256':hashlib.sha256((G/'sources'/f'{acc}.embl').read_bytes()).hexdigest()})
diff=[{'ungapped_nt_1based':i+1,'a':a,'b':b}for i,(a,b)in enumerate(zip(genomes[0]['dna'],genomes[1]['dna']))if a!=b]
assert diff==[{'ungapped_nt_1based':271,'a':'A','b':'C'}]
assert all(g['length_nt']==288 for g in genomes)
for g in genomes:assert str(Seq(g['dna']).translate())==g['translation']
assert genomes[0]['dna'][:270]+genomes[0]['dna'][273:]==genomes[1]['dna'][:270]+genomes[1]['dna'][273:]

sources=[
 {'id':'imgt_nomenclature','title':'IMGT gene and allele nomenclature','url':'https://www.imgt.org/IMGTScientificChart/Nomenclature/IMGTnomenclature.php','use':'Species-qualified names; S temporary/unmapped designation; allele identifiers. Checked 27 Nov 2026.'},
 {'id':'imgt_regions','title':'IMGT FR/CDR definitions','url':'https://www.imgt.org/IMGTScientificChart/Nomenclature/IMGT-FRCDRdefinition.html','use':'Region boundaries, insertion-aware numbering, germline versus rearranged CDR3.'},
 {'id':'imgt_v_dna','title':'Alpaca IGHV nucleotide reference snapshot','url':alignment['provenance']['reference_url'],'snapshot_date':'2026-11-21','sha256':alignment['provenance']['fasta_sha256'],'use':'Exact V-reference sequences and functionality categories.'},
 {'id':'imgt_counts','title':'IMGT V-QUEST reference-directory counts','url':'https://www.imgt.org/textes/vquest/VQCOUNT/VQCOUNTCommente.php','use':'84 alpaca V, 8 D and 7 J matching-reference entries; collection counts, not a complete individual genotype.'},
 {'id':'imgt_updates','title':'IMGT gene database updates','url':'https://imgt.org/IMGTgenedbdoc/dataupdates.html','use':'Alpaca 73 F, 1 ORF, 10 P in matching collection; four additional frameshift pseudogenes explain broader count of 88.'},
 {'id':'wang_2024','title':'Wang et al. 2024, Distinct types of VHHs in Alpaca','url':'https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2024.1447212/full','doi':'10.3389/fimmu.2024.1447212','use':'Supplementary Table S3, slide3 of Presentation1.pptx: exact seventeen-reference membership, accessions and FR2 strings. Not a new discovery by this project.'},
 {'id':'achour_2008','title':'Achour et al. 2008, Tetrameric and homodimeric camelid IgGs originate from the same IgH locus','url':'https://pubmed.ncbi.nlm.nih.gov/18641337/','doi':'10.4049/jimmunol.181.3.2001','use':'Historical genomic study cited by both S61/S62 deposits; does not, from the checked partial records alone, resolve their exact phased genomic locations.'},
 {'id':'ena_s61','title':'ENA AM939757, original S61 reference deposit','url':genomes[0]['url'],'use':'Genomic DNA, testis, germline annotation, 288-nt partial sequence.'},
 {'id':'ena_s62','title':'ENA AM939758, original S62 reference deposit','url':genomes[1]['url'],'use':'Genomic DNA, testis, germline annotation, 288-nt partial sequence.'},
 {'id':'airr','title':'AIRR Rearrangement Schema','url':'https://docs.airr-community.org/en/stable/datarep/rearrangements.html','use':'One-based closed alignment coordinates and distinction between junction and CDR3.'},
 {'id':'imgt_junction','title':'IMGT V-J and V-D-J junction analysis','url':'https://www.imgt.org/IMGTeducation/QuestionsAnswers/index.php?article=lesson4&lang=UK','use':'Trimming, additions and the difficulty of assigning short D contributions.'},
 {'id':'oas_nano','title':'OAS-nano: the Observed VHH Space Database, 2026','url':'https://academic.oup.com/nar/advance-article/doi/10.1093/nar/gkag1009/8916834','doi':'10.1093/nar/gkag1009','use':'Provider reference collections, retained alternative V calls, incomplete species coverage and alpaca D/J references.'},
 {'id':'worked_source','title':'OAS-nano Tu_2020, SRR12104911_1_Heavy_IGHG2C','url':'https://oas-nano.opig.stats.ox.ac.uk/download/unpaired/Tu_2020/csv/SRR12104911_1_Heavy_IGHG2C.csv.gz','use':'Original provider record SRR12104911.4583079, source row8425. Source file is large and not needed for rendering; its extracted annotations are included.'},
 {'id':'project_alignment','title':'Project reference-alignment calculation','file':'data/alignment.json','use':'All 17 translations, column variation, 136 pair identities, accession and numbering verification.'},
 {'id':'project_audit','title':'Project S61/S62 assignment audit','file':'data/s61_s62_assignment_audit.json','use':'Selected-cohort alternative-candidate counts; not calibrated assignment errors.'},
]
current=[2,4,41,47,52,66,67,68,69,71,76,78,82,87,89,91,94]
earlier=[66,67,68,69,71,76,78,82,87,89,91,94]
data={
 'metadata':{'schema_version':'1.0','prepared_date':'2026-11-27','reference_snapshot_date':'2026-11-21','purpose':'Data for a Claude Germline & ancestry tab; no new visualization implementation','scope':'Published reference subset plus explicitly selected project examples and audit cohorts; no genotype-labelled confidence calibration'},
 'definitions':{'numbering':'IMGT; preserve observed insertion labels exactly','regions':[{'name':n,'start':a,'end':b}for n,a,b in alignment['regions']]+[{'name':'CDR3','start':105,'end':117,'insertions':True},{'name':'FR4','start':118,'example_end':128}],
  'tetrad_positions':[42,49,50,52],'vernier_current_17':current,'vernier_earlier_12':earlier,'vernier_added_positions':[2,4,41,47,52],
  'tetrad_vernier_overlap':[52],'tetrad_vernier_union_count':20,'origin_codes':{'V':'V-aligned','D':'D-aligned, tentative in worked example','J':'J-aligned','U':'Unassigned; not proven nontemplated additions'}},
 'worked_example':worked,'worked_example_provider':provider,
 'reference_alignment':alignment,
 'reference_counts':{'alpaca_matching_collection':{'V':84,'V_functional':73,'V_ORF':1,'V_pseudogene':10,'D':8,'J':7,'source_ids':['imgt_v_dna','imgt_counts']},
  'alpaca_broader_catalog':{'V':88,'additional_frameshift_pseudogenes':4,'source_id':'imgt_updates'},
  'classical_VHH_reference_subset':{'V_references':17,'source_id':'wang_2024','scope':'A commonly used published subset, not all possible VHH origins or proven separate phased loci'},
  'oas_nano_reported_reference_coverage':{'alpaca_V':84,'dromedary_V':74,'llama_V':'very few; exact count not given here','bactrian_V':'none in the reported source collection','camelid_DJ_reference_species':'alpaca','source_id':'oas_nano','scope':'Matching collections described in the 2026 OAS-nano methods, not a complete census of all repositories or genomes'}},
 's61_s62':{'records':genomes,'nt_differences':diff,'imgt_codon':99,'s61_codon':'ACG','s62_codon':'CCG','s61_aa':'T','s62_aa':'P','additional_synonymous_differences':0,
  'masked_codon_remaining_nt':285,'masked_sequences_identical':True,'separate_phased_loci_established_by_checked_records':False,
  'statement':'Inherited genomic reference support and exact mature-sequence ancestry are different claims. Hypothetical changes must not be depicted as observed historical mutations.'},
 'assignment_audit':read(R/'s61_s62_assignment_audit.json'),
 'examples':examples,'sources':sources}
write(HERE/'germline_tab_data.json',data)
copies={
 R/'vhh17/alignment.json':'data/alignment.json',R/'vhh17/aligned_references.csv':'data/aligned_references.csv',
 R/'vhh17/aligned_references.fasta':'data/aligned_references.fasta',R/'vhh17/pairwise_identity.csv':'data/pairwise_identity.csv',
 R/'s61_s62_assignment_audit.json':'data/s61_s62_assignment_audit.json',
 R/'s61_s62_confidence.md':'methods/s61_s62_confidence.md',R/'vhh17/README.md':'methods/reference_alignment.md',
 R/'README.md':'methods/germline_relationships.md',ROOT/'analysis/association_atlas/ancestry_methods.md':'methods/ancestry_proxy_controls.md',
 G/'sources/AM939757.embl':'sources/AM939757.embl',G/'sources/AM939758.embl':'sources/AM939758.embl',
 ROOT/'analysis/association_atlas/references/IGHV.fasta':'sources/alpaca_IGHV_snapshot.fasta',
 ROOT/'analysis/association_atlas/references/IGHJ.fasta':'sources/alpaca_IGHJ_snapshot.fasta'}
for source,target in copies.items():
    dest=HERE/target;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(source,dest)
write(HERE/'sources/source_registry.json',sources)

# Verify the facts that drive the proposed visuals, independently of a browser.
assert len(alignment['references'])==17 and len(alignment['pairs'])==136
assert alignment['summary']['invariant_columns']==65 and alignment['summary']['variable_columns']==31
assert len(set(current)|{42,49,50,52})==20
assert set(current)-set(earlier)=={2,4,41,47,52}
assert len(worked['sequence'])==123
assert ''.join(r['sequence']for r in worked['regions'])==worked['sequence']
assert len({r['prefix']+r['suffix']for r in examples['loops']})==1
assert {r['L']for r in examples['loops']}=={11,12,15,16,18,19,21}
for c in worked['cdr3_codons']:assert str(Seq(c['nt']).translate())==c['aa']
assert worked['cdr3_codons'][11]['origins']==['D','J','J']
fr={r['name']:r for r in alignment['references']}
assert fr['IGHV3S61*01']['vernier']==fr['IGHV3S66*01']['vernier']
assert fr['IGHV3S61*01']['cdr1']!=fr['IGHV3S66*01']['cdr1']
for c in data['assignment_audit']['calls'].values():assert abs(c['percent_other_in_top3']-100*c['n_other_in_top3']/c['n_sequences'])<1e-10
payload=['START_HERE.md','CLAUDE_GERMLINE_TAB_HANDOFF.md','germline_tab_data.json','sources/source_registry.json']+list(copies.values())
manifest={'prepared_date':'2026-11-27','files':[{'path':p,'bytes':(HERE/p).stat().st_size,'sha256':hashlib.sha256((HERE/p).read_bytes()).hexdigest()}for p in payload],
 'validation':'17 references; 136 pairs; 65 invariant/31 variable columns; exact published feature examples; 123-aa worked translation; codon annotations; seven loop examples; one-base S61/S62 difference and 285-base mask equality; vernier-set definitions; candidate-overlap arithmetic.'}
write(HERE/'manifest.json',manifest)
archive=HERE/'VHH_Germline_Tab_Handoff.zip'
with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
    for p in payload+['manifest.json']:z.write(HERE/p,arcname='VHH_Germline_Tab_Handoff/'+p)
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    for row in manifest['files']:assert hashlib.sha256(z.read('VHH_Germline_Tab_Handoff/'+row['path'])).hexdigest()==row['sha256']
print(json.dumps({'spec_words':len((HERE/'CLAUDE_GERMLINE_TAB_HANDOFF.md').read_text().split()),'payload_files':len(payload)+1,'data_bytes':(HERE/'germline_tab_data.json').stat().st_size,'zip_bytes':archive.stat().st_size,'validation':'passed'},indent=2))
