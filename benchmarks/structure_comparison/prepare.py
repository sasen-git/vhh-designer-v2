"""Pre-register all 33 NBB2 author-test PDBs; choose chains before predictions."""
import csv
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from antpack import SingleChainAnnotator

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent

def main():
    source=ROOT/'benchmarks/nanobodybuilder2/references/upstream_nanobody_data.csv'
    pdbs=sorted(row['PDB'].upper() for row in csv.DictReader(source.open()) if row['set']=='test')
    references=HERE/'references';references.mkdir(exist_ok=True)
    def download(pdb):
        path=references/f'{pdb}.cif'
        if not path.exists():
            response=requests.get(f'https://files.rcsb.org/download/{pdb}.cif',timeout=90)
            response.raise_for_status();path.write_bytes(response.content)
        return pdb
    with ThreadPoolExecutor(max_workers=4) as pool:
        for pdb in pool.map(download,pdbs): print('Reference',pdb,flush=True)
    annotator=SingleChainAnnotator(chains=['H'],scheme='imgt')
    cases=[];exclusions=[]
    for pdb in pdbs:
        path=references/f'{pdb}.cif';data=MMCIF2Dict(str(path));choices=[]
        for sequence,chains in zip(data['_entity_poly.pdbx_seq_one_letter_code_can'],data['_entity_poly.pdbx_strand_id']):
            sequence=sequence.replace('\n','')
            # These two author-test entries contain a VHH in a deposited fusion.
            # Extract its annotated domain instead of excluding the whole construct.
            limit = 1000 if pdb in {'7OMT','7RG7'} else 180
            if not 90<=len(sequence)<=limit or any(x not in 'ACDEFGHIKLMNPQRSTVWY' for x in sequence): continue
            labels,identity,chain,error=annotator.analyze_seq(sequence)
            valid=[i for i,label in enumerate(labels) if label!='-']
            if chain!='H' or not valid or identity<.65: continue
            lo,hi=valid[0],valid[-1]+1;domain=sequence[lo:hi];numbering=labels[lo:hi]
            if '-' in numbering or not 90<=len(domain)<=160:continue
            base=[int(''.join(c for c in label if c.isdigit())) for label in numbering]
            cdr3=''.join(aa for aa,p in zip(domain,base) if 105<=p<=117)
            for auth_chain in chains.split(','):
                choices.append({'auth_chain':auth_chain,'sequence':sequence,'domain_sequence':domain,
                    'imgt_labels':list(numbering),'cdr3_sequence':cdr3,'cdr3_length':len(cdr3)})
        if not choices:
            exclusions.append({'pdb_id':pdb,'reason':'no qualifying complete heavy-variable domain'});continue
        chosen=sorted(choices,key=lambda x:x['auth_chain'])[0]
        chosen.update({'pdb_id':pdb,'upstream_split':'test','title':data['_struct.title'][0],
            'release_date':data.get('_pdbx_audit_revision_history.revision_date',['unknown'])[0],
            'resolution_angstrom':data.get('_refine.ls_d_res_high',[None])[0],
            'reference_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'eligible_chain_count':len(choices),'eligible_unique_sequences':len({x['domain_sequence'] for x in choices}),
            'selection_rule':'lexicographically first eligible author chain; one case per PDB, before predictions'})
        cases.append(chosen)
    manifest={'selection':'all 33 PDBs labelled test in the pinned NBB2 author manifest',
        'upstream_manifest_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
        'igfold_training_overlap':'not established; not claimed as independent held-out for IgFold',
        'cases':cases,'exclusions':exclusions}
    (HERE/'cases.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Cases',len(cases),'excluded',len(exclusions))
    for c in cases:print(c['pdb_id'],c['auth_chain'],c['cdr3_length'],c['release_date'],c['title'])

if __name__=='__main__':main()
