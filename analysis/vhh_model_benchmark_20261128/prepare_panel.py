from pathlib import Path
import json, gzip, tarfile, re, shutil
import pandas as pd
import numpy as np
import gemmi
from Bio.SeqUtils import seq1
H=Path(__file__).resolve().parent;R=H.parents[1]
selected={'pdb_00009vwq-A','pdb_00009y7f-A','pdb_00009w8a-B','pdb_00009yz8-B','pdb_00009qto-F','pdb_00009qjr-F'}
allcases=json.loads((H/'inputs/cases.json').read_text())
(H/'inputs/all_audited_candidates.json').write_text(json.dumps(allcases,indent=2))
original=json.loads((H/'inputs/original_pilot_cases.json').read_text())
for c in original:c['panel']='prior diagnostic'
new=[c for c in allcases if c['instance'] in selected]
assert len(new)==6
audit=pd.read_csv(H/'results/training_audit.csv')
for c in new:
    rows=audit[audit.id==c['id']]
    assert len(rows)==3 and rows.post_cutoff.all() and (rows.cdr3_similarity<.8).all()
    assert float(rows[rows.model=='nbforge'].nbframe_train_cdr3_similarity.iloc[0])<.8
    c['panel']='new exposure-screened'
cases=original+new
meta=pd.read_parquet(R/'data_library/derived/identical-framework-cdr3-v1/experimental_domains.parquet').set_index('instance')
for c in cases:
    r=meta.loc[c['instance']]
    c.update(hallmark=r.hallmark,species=r.species,n_extra_bonds=int(r.n_extra_bonds),topology=r.topology)
outdir=H/'inputs/references';outdir.mkdir(exist_ok=True)
for c in original:
    shutil.copyfile(R/f'data_library/derived/scaffold-conditioned-cdr3-v1/references/{c["id"]}.npz',outdir/f'{c["id"]}.npz')
pdbs={c['instance'].split('-')[0] for c in new};done=set()
with tarfile.open(R/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_structures.tar') as t:
    for m in t:
        pdb=Path(m.name).name.replace('_sabdab.cif.gz','')
        if pdb not in pdbs:continue
        block=gemmi.cif.read_string(gzip.decompress(t.extractfile(m).read())).sole_block()
        for c in new:
            if c['instance'].split('-')[0]!=pdb:continue
            tags=['auth_asym_id','auth_seq_id','pdbx_PDB_ins_code','label_comp_id','label_atom_id','type_symbol','occupancy','Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_model_num']
            idx={p:i for i,p in enumerate(c['imgt_labels'])};chain=str(meta.loc[c['instance'],'chain']);atoms={};occ={}
            for r in block.find('_atom_site.',tags):
                if r[0]!=chain or r[10]!='1' or r[5] in ['H','D'] or float(r[6])<=0:continue
                pos=r[1]+('' if r[2] in ['.','?'] else r[2]);i=idx.get(pos)
                if i is None:continue
                assert seq1(r[3],custom_map={'MSE':'M'})==c['sequence'][i],(c['instance'],pos)
                k=(i,r[4]);v=float(r[6])
                if k not in atoms or v>occ[k]:atoms[k]=[float(r[j]) for j in [7,8,9]];occ[k]=v
            assert all((i,n) in atoms for i,p in enumerate(c['imgt_labels']) if 105<=int(re.match(r'\d+',p)[0])<=117 for n in ['N','CA','C','O']),c['instance']
            keys=sorted(atoms)
            np.savez_compressed(outdir/f'{c["id"]}.npz',indices=[k[0] for k in keys],names=[k[1] for k in keys],xyz=[atoms[k] for k in keys])
            done.add(c['id'])
        if len(done)==len(new):break
assert len(done)==6
(H/'inputs/cases.json').write_text(json.dumps(cases,indent=2))
(H/'inputs/selection.json').write_text(json.dumps({'original_cases':9,'added_cases':6,'selection':'Before inference, choose six post-weight-commit candidates with <80% H3 edit similarity in all three model proxy pools and NbFrame prior training, covering H3 12–23 aa and three extra-disulfide targets. Purposeful mechanistic pilot, not population sample.','screened_candidates':len(allcases),'selected_instances':sorted(selected)},indent=2))
print('prepared',len(cases),'cases;',len(set(c['framework_id'] for c in cases)),'framework groups')
