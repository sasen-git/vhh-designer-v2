"""Coordinate comparisons with explicit residue mapping and coverage."""
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1


def superpose(moving, fixed):
    """Row-vector Kabsch rotation and translation, without reflections."""
    moving, fixed = np.asarray(moving), np.asarray(fixed)
    mc, fc = moving.mean(0), fixed.mean(0)
    u, _, vt = np.linalg.svd((moving-mc).T @ (fixed-fc))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rotation = u @ vt
    return rotation, fc-mc @ rotation


def rmsd(a, b):
    return float(np.sqrt(np.mean(np.sum((np.asarray(a)-np.asarray(b))**2, axis=1))))


def reference_ca(path, case):
    data = MMCIF2Dict(str(path))
    entities = data['_entity_poly.pdbx_strand_id']
    entity = next(i for i, chains in enumerate(entities) if case['auth_chain'] in chains.split(','))
    sequence = data['_entity_poly.pdbx_seq_one_letter_code_can'][entity].replace('\n','')
    if sequence != case['sequence']:
        raise ValueError('Reference sequence differs from the pinned case manifest')
    domain = case['domain_sequence']
    if sequence.count(domain) != 1:
        raise ValueError('Domain is not uniquely located in the deposited sequence')
    offset = sequence.index(domain)
    coords, occupancies = {}, {}
    fields = ['auth_asym_id','label_seq_id','label_atom_id','label_comp_id',
              'Cartn_x','Cartn_y','Cartn_z','occupancy','pdbx_PDB_model_num']
    for chain, label, atom, res, x, y, z, occ, model in zip(*(data['_atom_site.'+f] for f in fields)):
        if chain != case['auth_chain'] or atom != 'CA' or label in ('.','?') or model != '1':
            continue
        index = int(label)-1-offset
        if not 0 <= index < len(domain):
            continue
        if seq1(res) != domain[index]:
            raise ValueError(f'Reference residue mismatch at domain index {index}')
        if index not in coords or float(occ) > occupancies[index]:
            coords[index] = np.array([float(x),float(y),float(z)])
            occupancies[index] = float(occ)
    return coords


def evaluate(path, reference, numbered):
    residues = [r for r in PDBParser(QUIET=True).get_structure('model', str(path))[0]['H'] if r.id[0]==' ']
    by_label = {(r.id[1],r.id[2].strip()):r for r in residues}
    predicted, labels = {}, []
    for i, (label, aa) in enumerate(numbered):
        key = (int(label[0]),str(label[1]).strip()); labels.append(key)
        res = by_label.get(key)
        if res is None or 'CA' not in res or seq1(res.resname) != aa:
            raise ValueError(f'Missing or mismatched predicted residue: {key}')
        predicted[i] = res['CA'].coord.astype(float)
    if len(by_label) != len(numbered):
        raise ValueError('Unexpected residues in predicted structure')
    shared = sorted(set(reference) & set(predicted))
    framework = [i for i in shared if labels[i][0] <= 26 or 39 <= labels[i][0] <= 55
                 or 66 <= labels[i][0] <= 104 or labels[i][0] >= 118]
    if len(framework) < 20:
        raise ValueError('Too few shared framework residues to superpose')
    rotation, translation = superpose([predicted[i] for i in framework],[reference[i] for i in framework])
    aligned = {i:predicted[i] @ rotation+translation for i in shared}
    results = {}
    regions = {'framework':framework,'whole_domain':shared}
    for name,lo,hi in [('cdr1',27,38),('cdr2',56,65),('cdr3',105,117)]:
        regions[name] = [i for i in shared if lo <= labels[i][0] <= hi]
    for name,indices in regions.items():
        if name == 'framework':
            expected = [i for i,(p,_) in enumerate(labels) if p<=26 or 39<=p<=55 or 66<=p<=104 or p>=118]
        elif name == 'whole_domain':
            expected = list(range(len(labels)))
        else:
            lo,hi={'cdr1':(27,38),'cdr2':(56,65),'cdr3':(105,117)}[name]
            expected=[i for i,(p,_) in enumerate(labels) if lo<=p<=hi]
        results[name]={'ca_rmsd_angstrom_after_framework_fit':rmsd([aligned[i] for i in indices],[reference[i] for i in indices]) if indices else None,
                       'observed':len(indices),'expected':len(expected),
                       'missing_reference_imgt':[f'{labels[i][0]}{labels[i][1]}' for i in expected if i not in reference]}
    whole_r,whole_t=superpose([predicted[i] for i in shared],[reference[i] for i in shared])
    results['whole_domain']['ca_rmsd_angstrom_after_whole_domain_fit']=rmsd(
        [predicted[i] @ whole_r+whole_t for i in shared],[reference[i] for i in shared])
    atoms=[atom for r in residues for atom in r if atom.element != 'H']
    finite=bool(np.isfinite([a.coord for a in atoms]).all())
    # All expected protein heavy atoms, excluding optional terminal OXT.
    sidechains={'A':'CB','R':'CB CG CD NE CZ NH1 NH2','N':'CB CG OD1 ND2','D':'CB CG OD1 OD2',
        'C':'CB SG','Q':'CB CG CD OE1 NE2','E':'CB CG CD OE1 OE2','G':'','H':'CB CG ND1 CD2 CE1 NE2',
        'I':'CB CG1 CG2 CD1','L':'CB CG CD1 CD2','K':'CB CG CD CE NZ','M':'CB CG SD CE',
        'F':'CB CG CD1 CD2 CE1 CE2 CZ','P':'CB CG CD','S':'CB OG','T':'CB OG1 CG2',
        'W':'CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2','Y':'CB CG CD1 CD2 CE1 CE2 CZ OH','V':'CB CG1 CG2'}
    missing_atoms=[]
    for label,aa in numbered:
        key=(int(label[0]),str(label[1]).strip()); res=by_label[key]
        for name in ('N CA C O '+sidechains[aa]).split():
            if name not in res: missing_atoms.append(f'{key}:{name}')
    canonical=[by_label.get((p,'')) for p in (23,104)]
    sg_distance=(float(np.linalg.norm(canonical[0]['SG'].coord-canonical[1]['SG'].coord))
        if all(r is not None and 'SG' in r for r in canonical) else None)
    results['geometry']={'finite_coordinates':finite,'missing_heavy_atoms':missing_atoms,
                         'canonical_cysteine_sg_distance_angstrom':sg_distance}
    return results
