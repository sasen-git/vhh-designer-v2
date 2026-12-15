"""Reuse a verified initial Linclust2 candidate graph across compatible cutoffs.

The pinned kmermatcher source uses seqIdThr only to choose k/alphabet. All our
cutoffs fall in [0.9, 0.989), selecting k=14 and alphabet=13. Each cutoff still
runs its own alignment, clustering, representative refinement and final merge.
The equivalence audit compares complete ordinary vs cached workflow partitions.
"""
import argparse,json,os,subprocess,hashlib,fcntl
from pathlib import Path
import duckdb
from build import OUT,log
from families import MMSEQS

VERSION='ab57c0b9cd8893f1063e391c94cc845a3179bab1'
COMMON=['--seq-id-mode','2','--alignment-mode','3','-c','0.98','--cov-mode','0',
        '--cluster-mode','2','--kmer-per-seq','80','--mask','0','--threads','4',
        '--split-memory-limit','6G','--linclust-version','2','--remove-tmp-files','1']

def prepare():
    """Build the common graph once; retain exact input order across cutoffs."""
    folder=OUT/'shared_linclust_pref';folder.mkdir(exist_ok=True)
    if (folder/'pref.dbtype').exists():return
    from families import fasta
    db=duckdb.connect();db.execute("SET memory_limit='3GB'");fa=fasta(db);db.close()
    with (folder/'prepare.log').open('w')as h:
        if not (folder/'input.dbtype').exists():call(['createdb',fa,folder/'input','--createdb-mode','1','--shuffle','0','--write-lookup','0','--threads','4','--mask','0'],h)
        call(['kmermatcher',folder/'input',folder/'pref','--min-seq-id','0.95','-c','0.98','--cov-mode','0','--kmer-per-seq','80','--spaced-kmer-mode','0','--mask','0','--threads','4','--split-memory-limit','6G','--linclust-version','2'],h)

def call(args,handle):
    subprocess.run([str(MMSEQS),*map(str,args)],stdout=handle,stderr=subprocess.STDOUT,check=True)

def seed(pref,folder):
    work=folder/'shared-start';work.mkdir(parents=True,exist_ok=True)
    assert Path(str(pref)+'.dbtype').exists()
    for p in pref.parent.glob(pref.name+'*'):
        suffix=p.name[len(pref.name):]
        if suffix and not (suffix in ['.dbtype','.index']or suffix[1:].isdigit()):continue
        if not p.is_file():continue
        dst=work/('pref'+suffix)
        if not dst.exists():os.link(p,dst)
        assert dst.stat().st_ino==p.stat().st_ino
    latest=folder/'latest'
    if not latest.exists():latest.symlink_to(work.name,target_is_directory=True)
    assert latest.resolve()==work.resolve()

def validate():
    root=OUT/'shared_prefilter_audit';root.mkdir(exist_ok=True)
    if (root/'passed.json').exists():return
    assert subprocess.check_output([str(MMSEQS),'version'],text=True).strip()==VERSION
    d=duckdb.connect();d.execute("SET memory_limit='1GB'");d.execute('SET threads=1')
    rows=d.execute('SELECT lower(hex(framework_id)),framework_aa FROM read_parquet(?) WHERE hash(framework_id)%1000=0 LIMIT 5000',[str(OUT/'frameworks.parquet')]).fetchall();d.close()
    fa=root/'sample.fasta';fa.write_text(''.join('>'+i+'\n'+s+'\n'for i,s in rows))
    audit={};inp=root/'input';pref=root/'candidate'
    with (root/'run.log').open('w')as h:
        if not Path(str(inp)+'.dbtype').exists():call(['createdb',fa,inp,'--shuffle','1'],h)
        if not Path(str(pref)+'.dbtype').exists():call(['kmermatcher',inp,pref,'--min-seq-id','0.9','--kmer-per-seq','80','--mask','0','--threads','2','--split-memory-limit','1G','-c','0.98','--cov-mode','0','--linclust-version','2'],h)
        for threshold in [.95,.975]:
            outputs=[]
            for cached in [False,True]:
                tag=str(threshold)+'-'+str(cached);dest=root/tag;temp=root/(tag+'-tmp')
                args=['linclust',inp,dest,temp,'--min-seq-id',threshold,*COMMON]
                if cached and not Path(str(dest)+'.dbtype').exists():seed(pref,temp);args+=['--force-reuse','1']
                if not Path(str(dest)+'.dbtype').exists():call(args,h)
                tsv=root/(tag+'.tsv')
                if not tsv.exists():call(['createtsv',inp,inp,dest,tsv],h)
                outputs.append(set(tsv.read_text().splitlines()))
            assert outputs[0]==outputs[1],f'Cached clustering differs at {threshold}'
            assert len(outputs[0])==len(rows)
            audit[str(threshold)]={'members':len(outputs[0]),'identical_partition':True,'groups':len({x.split('\t')[0]for x in outputs[0]})}
    (root/'passed.json').write_text(json.dumps({'software_version':VERSION,'frameworks':len(rows),'comparisons':audit,
      'source_evidence':'Pinned src/linclust/kmermatcher.cpp: seqIdThr occurs only in setKmerLengthAndAlphabet; all selected cutoffs use k=14 and alphabet=13.'},indent=2))
    log('Shared prefilter equivalence audit passed',audit)

def run(threshold):
    folder=OUT/('clusters_'+str(threshold).replace('.',''));folder.mkdir(exist_ok=True)
    with (folder/'clustering.lock').open('a')as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        return _run(threshold)

def _run(threshold):
    assert threshold in [.95,.975]
    proof=json.loads((OUT/'shared_prefilter_audit/passed.json').read_text())
    assert proof['software_version']==subprocess.check_output([str(MMSEQS),'version'],text=True).strip()==VERSION
    shared=OUT/'shared_linclust_pref';inp=shared/'input'
    folder=OUT/('clusters_'+str(threshold).replace('.',''));folder.mkdir(exist_ok=True)
    tsv=folder/'frameworks_cluster.tsv'
    if tsv.exists():return
    temp=folder/'shared-workflow';seed(shared/'pref',temp)
    dest=folder/'shared-clusters';args=['linclust',str(inp),str(dest),str(temp),'--min-seq-id',str(threshold),*COMMON,'--force-reuse','1']
    (folder/'shared-command.json').write_text(json.dumps([str(MMSEQS),*args],indent=2))
    with (folder/'shared-run.log').open('w')as h:
        log('Clustering with verified shared prefilter',threshold)
        call(args,h)
        partial=Path(str(tsv)+'.tmp');call(['createtsv',inp,inp,dest,partial],h)
        partial.replace(tsv)
    (folder/'shared-complete.json').write_text(json.dumps({'threshold':threshold,'equivalence_audit':str(OUT/'shared_prefilter_audit/passed.json')},indent=2))
    log('Shared-prefilter clustering finished',threshold)

def broad_from_fine():
    """Merge 95% groups at 90%, checking EVERY member against its new centre.

    This is Linclust2's own all-member refinement gate. It avoids the enormous
    independent 90% candidate-alignment pass; the hierarchy is reported openly.
    """
    folder=OUT/'clusters_09';folder.mkdir(exist_ok=True)
    tsv=folder/'frameworks_cluster.tsv'
    if tsv.exists():return
    work=folder/'hierarchical-workflow';work.mkdir(exist_ok=True)
    inp=OUT/'shared_linclust_pref/input';fine=OUT/'clusters_095/shared-clusters'
    assert Path(str(fine)+'.dbtype').exists()
    rep=work/'representatives';pref=work/'candidates';coarse=work/'merged-representatives';result=folder/'hierarchical-clusters'
    commands=[
      ['createsubdb',fine,inp,rep,'--subdb-mode','1'],
      ['kmermatcher',rep,pref,'--min-seq-id','0.9','-c','0.98','--cov-mode','0','--kmer-per-seq','80','--spaced-kmer-mode','1','--kmer-per-seq-scale','aa:0.100,nucl:0.100','--mask','0','--threads','4','--split-memory-limit','6G','--linclust-version','2'],
      ['align2clust',rep,pref,coarse,'--min-seq-id','0.9','--seq-id-mode','2','--alignment-mode','3','-e','0.001','-c','0.98','--cov-mode','0','--cluster-mode','2','--threads','4','--filter-cludb-file',fine,'--filter-seqdb-file',inp],
      ['mergeclusters',inp,result,fine,coarse,'--threads','4'],
      ['createtsv',inp,inp,result,Path(str(tsv)+'.tmp')]]
    (folder/'hierarchical-commands.json').write_text(json.dumps([[str(MMSEQS),*map(str,c)]for c in commands],indent=2))
    log('Starting broad all-member refinement of the 95% groups')
    with (folder/'hierarchical-run.log').open('w')as h:
        for c in commands:call(c,h)
    Path(str(tsv)+'.tmp').replace(tsv)
    metadata={'threshold':.9,'starting_threshold':.95,'method':'Hierarchical merge of 95% framework groups; every member must meet 90% identity and 98% bidirectional coverage to the new representative. One Linclust2 all-member refinement pass; not an independent full 90% run.'}
    (OUT/'coarse_hierarchy.json').write_text(json.dumps(metadata,indent=2))
    log('Broad hierarchical clustering finished')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--validate',action='store_true');p.add_argument('--run',type=float);a=p.parse_args()
    if a.validate:validate()
    if a.run:run(a.run)
