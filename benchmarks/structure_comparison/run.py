"""Paired CPU comparison; identical domains, numbering, reference and refinement."""
import argparse
import contextlib
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import random
import re
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'benchmarks/nanobodybuilder2'))


def renumber(source, destination, case):
    from Bio.PDB import PDBParser
    from Bio.SeqUtils import seq1
    residues = list(PDBParser(QUIET=True).get_structure('p', source)[0]['H'])
    assert ''.join(seq1(r.resname) for r in residues) == case['domain_sequence']
    mapping = {r.id[1:]: re.fullmatch(r'(\d+)([A-Z]?)', label).groups()
               for r, label in zip(residues, case['imgt_labels'])}
    lines = []
    for line in Path(source).read_text().splitlines():
        if line.startswith(('ATOM  ', 'HETATM')):
            p, insertion = mapping[(int(line[22:26]), line[26])]
            line = line[:22] + f'{int(p):4d}{insertion or " "}' + line[27:]
            lines.append(line)
    Path(destination).write_text('\n'.join(lines) + '\nEND\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model', choices=['nbb2', 'igfold'], required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--limit', type=int)
    parser.add_argument('--pdb', nargs='+', help='Explicit subset, recorded in results')
    args = parser.parse_args()
    out = args.output.resolve(); out.mkdir(parents=True, exist_ok=False)
    os.environ.update(OPENMM_CPU_THREADS=str(args.threads), OMP_NUM_THREADS=str(args.threads),
                      HF_HOME=str(ROOT / '.cache/huggingface'), HF_HUB_OFFLINE='1')
    os.environ['PATH'] = str(Path(sys.executable).parent) + os.pathsep + os.environ['PATH']
    os.chdir(out)
    import numpy as np
    import torch
    from openmm import app, Platform
    from ImmuneBuilder.refine import refine, bond_check, cis_check, stereo_check, clash_check
    from metrics import reference_ca, evaluate
    torch.set_num_threads(args.threads); torch.set_num_interop_threads(1)
    torch.manual_seed(42); np.random.seed(42); random.seed(42)
    actual_simulation = app.Simulation
    def cpu_simulation(topology, system, integrator, *pos, **kw):
        return actual_simulation(topology, system, integrator, Platform.getPlatformByName('CPU'), {'Threads': str(args.threads)})
    app.Simulation = cpu_simulation
    report = {'model': args.model, 'threads': args.threads, 'device': 'cpu', 'seed': 42,
              'versions': {n: importlib.metadata.version(n) for n in ['igfold','antiberty','ImmuneBuilder','torch','numpy','openmm','pdbfixer','biopython']},
              'refinement': 'common ImmuneBuilder/OpenMM CPU refinement with strain checks; not IgFold native Rosetta refinement',
              'cases_sha256': hashlib.sha256((HERE/'cases.json').read_bytes()).hexdigest(), 'cases': []}
    start = time.perf_counter()
    if args.model == 'nbb2':
        from ImmuneBuilder import NanoBodyBuilder2
        predictor = NanoBodyBuilder2(weights_dir=str(ROOT/'.cache/nanobodybuilder2/weights'), numbering_scheme='imgt')
        assert predictor.device == 'cpu'
    else:
        from igfold import IgFoldRunner
        predictor = IgFoldRunner(device='cpu', num_models=4)
    report['load_seconds'] = time.perf_counter() - start
    cases = json.loads((HERE/'cases.json').read_text())['cases'][:args.limit]
    if args.pdb:
        cases = [c for c in cases if c['pdb_id'] in args.pdb]
    for case in cases:
        cid = case['pdb_id']; folder = out/cid; folder.mkdir()
        record = {'pdb_id': cid, 'auth_chain': case['auth_chain'], 'cdr3_length': case['cdr3_length']}
        print(cid, args.model, 'predicting', flush=True)
        try:
            reference_path = HERE/'references'/f'{cid}.cif'
            assert hashlib.sha256(reference_path.read_bytes()).hexdigest() == case['reference_sha256']
            raw = folder/'native.pdb'; start = time.perf_counter()
            if args.model == 'nbb2':
                prediction = predictor.predict({'H': case['domain_sequence']})
                prediction.save_single_unrefined(str(raw), index=prediction.ranking[0])
                uncertainty = prediction.error_estimates.mean(0).sqrt().cpu().numpy()
                record['selection'] = 'lowest ensemble dispersion; no reference used'
                record['ranked_model_ids'] = [int(x)+1 for x in prediction.ranking]
            else:
                prediction = predictor.fold(str(raw), sequences={'H': case['domain_sequence']}, do_refine=False, do_renum=False)
                uncertainty = prediction.prmsd.detach().cpu().numpy().reshape(-1,4).mean(1)
                record['selection'] = 'lowest 90th percentile predicted RMSD; no reference used'
            record['inference_seconds'] = time.perf_counter()-start
            numbered = [(re.fullmatch(r'(\d+)([A-Z]?)', lab).groups(), aa) for lab,aa in zip(case['imgt_labels'],case['domain_sequence'])]
            mask = np.array([105 <= int(label[0]) <= 117 for label,aa in numbered])
            assert len(uncertainty) == len(mask)
            record['cdr3_model_error_estimate_angstrom'] = float(uncertainty[mask].mean())
            np.save(folder/'model_error_estimate.npy', uncertainty)
            common = folder/'unrefined.pdb'; renumber(raw, common, case)
            reference = reference_ca(reference_path,case)
            record['unrefined'] = evaluate(common,reference,numbered)
            refined = folder/'refined.pdb'; start=time.perf_counter()
            with (folder/'refinement.log').open('w') as log, contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
                record['refinement_success'] = bool(refine(str(common),str(refined),check_for_strained_bonds=True,n_threads=-1))
                pdb=app.PDBFile(str(refined))
                record['geometry_checks'] = {fn.__name__:bool(fn(pdb.topology,pdb.positions)) for fn in [bond_check,cis_check,stereo_check,clash_check]}
            record['refinement_seconds']=time.perf_counter()-start
            record['refined']=evaluate(refined,reference,numbered)
            record['status']='ok' if record['refinement_success'] and all(record['geometry_checks'].values()) else 'geometry_warning'
        except Exception as exc:
            record['status']='error';record['error']=repr(exc)
        record['peak_rss_mib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform=='darwin' else 1024)
        report['cases'].append(record)
        (out/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
        print(cid,record['status'], record.get('error',''), flush=True)
    if any(r['status'] != 'ok' for r in report['cases']):
        raise SystemExit('Completed with exceptions: consult results.json')

if __name__ == '__main__': main()
