"""Finish the already-started local analysis and write reproducible outputs."""
import json,subprocess,time
from pathlib import Path
from build import PROJECT,OUT,log

def main():
    log('Waiting for all normalization shards')
    while not all((OUT/'normalization'/f'part-{i}.parquet').exists()for i in range(33)):
        time.sleep(10)
    for script in ['inventory.py','assays.py','partials.py','study_links.py','coordinate_shared.py']:
        log('Starting',script)
        with (OUT/(script[:-3]+'.log')).open('w')as handle:
            subprocess.run([str(PROJECT/'.venv/bin/python'),str(Path(__file__).parent/script)],stdout=handle,stderr=subprocess.STDOUT,check=True)
        log('Finished',script)
    (OUT/'COMPLETE.json').write_text(json.dumps({'completed_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())},indent=2))

if __name__=='__main__':main()
