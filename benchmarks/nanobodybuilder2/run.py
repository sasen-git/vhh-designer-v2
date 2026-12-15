"""Two public test structures, four-model ensemble, CPU inference and refinement."""
import argparse
import contextlib
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import random
import resource
import sys
import time

BENCH=Path(__file__).resolve().parent
ROOT=BENCH.parents[1]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--threads',type=int,default=4)
    args=parser.parse_args()
    if args.threads<1: parser.error('--threads must be positive')
    output=args.output.resolve()
    output.mkdir(parents=True,exist_ok=False)
    os.environ['OPENMM_CPU_THREADS']=str(args.threads)
    os.environ['OMP_NUM_THREADS']=str(args.threads)
    os.environ['PATH']=str(Path(sys.executable).parent)+os.pathsep+os.environ['PATH']
    os.chdir(output)  # Upstream refinement writes temporary files in the cwd.
    import numpy as np
    import torch
    from openmm import app, Platform
    from ImmuneBuilder import NanoBodyBuilder2
    from ImmuneBuilder.refine import refine, bond_check, cis_check, stereo_check, clash_check, strained_sidechain_bonds_check
    from ImmuneBuilder.util import add_errors_as_bfactors
    from metrics import reference_ca, evaluate

    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    torch.manual_seed(42); np.random.seed(42); random.seed(42)
    inputs=json.loads((BENCH/'input_manifest.json').read_text())
    for entry in inputs:
        path=ROOT/entry['path']
        if hashlib.sha256(path.read_bytes()).hexdigest()!=entry['sha256']:
            raise RuntimeError(f'Input checksum changed: {path.name}')
    versions={name:importlib.metadata.version(name) for name in ('ImmuneBuilder','torch','numpy','scipy','openmm','pdbfixer','biopython')}
    # Explicit CPU platform without positive n_threads: avoids upstream's set/dict
    # typo in one repair path, while leaving its strain and geometry checks enabled.
    real_simulation=app.Simulation
    platforms=[]
    def cpu_simulation(topology, system, integrator, *positional, **kwargs):
        simulation=real_simulation(topology,system,integrator,Platform.getPlatformByName('CPU'),{'Threads':str(args.threads)})
        platforms.append(simulation.context.getPlatform().getName())
        return simulation
    app.Simulation=cpu_simulation
    report={'purpose':'runtime and integration pilot; not folding probability or broad accuracy validation',
        'cases':[],'versions':versions,'platform':platform.platform(),'machine':platform.machine(),
        'threads':args.threads,'seed':42,'model_ids':[1,2,3,4],
        'numbering_scheme':'imgt','reference_manifest':inputs,
        'confidence_metric':{'name':'ensemble coordinate dispersion','unit':'angstrom','direction':'lower','is_plddt':False},
        'refinement_policy':'top ensemble-ranked model, upstream refine with strain checks, explicit CPU platform'}
    start=time.perf_counter()
    predictor=NanoBodyBuilder2(weights_dir=str(ROOT/'.cache/nanobodybuilder2/weights'),numbering_scheme='imgt')
    report['model_load_seconds']=time.perf_counter()-start
    report['inference_device']=predictor.device
    if predictor.device!='cpu': raise RuntimeError('This manifest specifies a CPU benchmark')
    for case in json.loads((BENCH/'cases.json').read_text()):
        cid=case['pdb_id']; folder=output/cid; folder.mkdir()
        print(f'{cid}: predicting four-model ensemble',flush=True)
        record={'pdb_id':cid,'auth_chain':case['auth_chain'],'upstream_split':case['upstream_split']}
        start=time.perf_counter()
        prediction=predictor.predict({'H':case['domain_sequence']})
        record['inference_seconds']=time.perf_counter()-start
        numbered=prediction.numbered_sequences['H']
        if ''.join(aa for _,aa in numbered)!=case['domain_sequence']:
            raise RuntimeError('Model numbering changed the benchmark domain')
        reference=reference_ca(BENCH/'references'/f'{cid}.cif',case)
        dispersion=prediction.error_estimates.mean(0).sqrt().cpu().numpy()
        np.save(folder/'ensemble_dispersion_angstrom.npy',dispersion)
        record['ensemble_rank_model_ids']=[i+1 for i in prediction.ranking]
        for rank,index in enumerate(prediction.ranking):
            prediction.save_single_unrefined(str(folder/f'rank{rank}_unrefined.pdb'),index=index)
        unrefined=folder/'rank0_unrefined.pdb'
        record['unrefined']=evaluate(unrefined,reference,numbered)
        is_cdr3=np.array([105<=int(label[0])<=117 for label,_ in numbered])
        record['dispersion_mean_angstrom']=float(dispersion.mean())
        record['cdr3_dispersion_mean_angstrom']=float(dispersion[is_cdr3].mean())
        print(f'{cid}: refining top ensemble model',flush=True)
        refined=folder/'refined.pdb'; start=time.perf_counter()
        with (folder/'refinement.log').open('w') as log, contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
            try:
                record['refinement_reported_success']=bool(refine(str(unrefined),str(refined),check_for_strained_bonds=True,n_threads=-1))
                pdb=app.PDBFile(str(refined))
                record['geometry_checks']={
                    'peptide_bonds':bool(bond_check(pdb.topology,pdb.positions)),
                    'nonproline_trans_peptides':bool(cis_check(pdb.topology,pdb.positions)),
                    'stereochemistry':bool(stereo_check(pdb.topology,pdb.positions)),
                    'clash_check':bool(clash_check(pdb.topology,pdb.positions)),
                    'no_strained_sidechain_bonds':len(strained_sidechain_bonds_check(pdb.topology,pdb.positions))==0}
                record['refined']=evaluate(refined,reference,numbered)
                add_errors_as_bfactors(str(refined),dispersion,header=['REMARK B FACTOR = ENSEMBLE DISPERSION IN ANGSTROM; LOWER IS BETTER\n'])
                record['status']='ok' if (record['refinement_reported_success'] and all(record['geometry_checks'].values())
                    and record['refined']['geometry']['finite_coordinates']
                    and not record['refined']['geometry']['missing_heavy_atoms']) else 'refinement_failed_checks'
            except Exception as error:
                record['status']='refinement_error'; record['error']=repr(error)
        record['refinement_seconds']=time.perf_counter()-start
        record['process_peak_rss_mib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform=='darwin' else 1024)
        report['cases'].append(record)
        report['observed_openmm_platforms']=sorted(set(platforms))
        (output/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
        print(f"{cid}: {record['status']}; prediction {record['inference_seconds']:.1f}s, refinement {record['refinement_seconds']:.1f}s",flush=True)
    if any(case['status']!='ok' for case in report['cases']):
        raise SystemExit('Benchmark completed with failed refinement checks; see results.json')

if __name__=='__main__': main()
