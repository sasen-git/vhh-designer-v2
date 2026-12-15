"""Finish shared-graph and hierarchical passes, then aggregate and report."""
import argparse,fcntl,json,subprocess,time,sys
from pathlib import Path
from build import OUT,log
from shared_clustering import run,broad_from_fine,prepare,validate

def ready(label):
    p=OUT/('clusters_'+label)/'frameworks_cluster.tsv'
    return p.exists() and p.stat().st_size>0 and not p.with_suffix('.tsv.tmp').exists()

def main(wait_for_running_95=False):
    lock=(OUT/'coordinator.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    record=OUT/'job_coordination.json';state=json.loads(record.read_text())if record.exists()else{}
    log('Waiting for full 95% clustering before broad refinement and final cutoff')
    if not wait_for_running_95 and not ready('095'):
        prepare();validate();run(.95)
    while not ready('095'):time.sleep(15)
    state['shared_0975_state']='stopped; final fine endpoint is exact framework identity';record.write_text(json.dumps(state,indent=2))
    broad_from_fine()
    assert all(ready(s)for s in ['09','095'])
    state['families_parent_state']='replaced by completed shared/hierarchical workflow'
    state['shared_095_state']='finished';record.write_text(json.dumps(state,indent=2))
    for script in ['families.py','report.py']:
        log('Starting',script)
        with (OUT/(script.replace('.py','')+'.log')).open('a')as h:
            subprocess.run([sys.executable,str(Path(__file__).parent/script)],stdout=h,stderr=subprocess.STDOUT,check=True)
        log('Finished',script)
    (OUT/'COMPLETE.json').write_text(json.dumps({'completed_at':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'workflow':'Full exact inventory, 95% clustering, all-member 90% refinement, exact framework endpoint, provenance, assay and coverage reports'},indent=2))
    log('Inventory, framework groups, coverage and report complete')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--wait-for-running-95',action='store_true');a=p.parse_args();main(a.wait_for_running_95)
