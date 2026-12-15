"""Operational framework groups and study-incidence diversity diagnostics."""
import json,math,subprocess,time,fcntl
from pathlib import Path
import numpy as np
import duckdb
from build import PROJECT,OUT,connect,copy,q,reader,log
from inventory import ORDER

MMSEQS=PROJECT/'.local-bin/mmseqs-download/mmseqs/bin/mmseqs'
THRESHOLDS=[0.90,0.95,1.0]
RELATED_PROJECTS=['PRJNA1148326','PRJNA1291406']

def deduplicated_programme_sql(counts_path,membership_path,sequences_path,studies_path):
    """Combine related accessions by unique sequence, never by adding row counts."""
    related=','.join(q(s)for s in RELATED_PROJECTS)
    return 'SELECT lower(hex(cluster_id)) cluster_id,study,unique_sequences FROM read_parquet('+q(counts_path)+') WHERE study NOT IN ('+related+') UNION ALL SELECT lower(hex(m.cluster_id)),\'Wang/Zhang programme (two accessions combined)\',count(DISTINCT st.sequence_id) FROM read_parquet('+q(studies_path)+') st JOIN read_parquet('+q(sequences_path)+') s USING(sequence_id) JOIN read_parquet('+q(membership_path)+') m USING(framework_id) WHERE st.study IN ('+related+') GROUP BY m.cluster_id'

def deduplicated_programme_counts(db,*paths):
    return db.execute(deduplicated_programme_sql(*paths)).fetchall()

def incidence_sql(db,sql,study_names,cut):
    assert len(study_names)<=63,'Use wider incidence keys before adding more projects'
    case='CASE study '+ ' '.join('WHEN '+q(s)+' THEN '+str(i)for i,s in enumerate(study_names))+' END'
    rows=db.execute('SELECT mask,count(*) FROM (SELECT cluster_id,bit_or((1::BIGINT)<<('+case+')) mask FROM ('+sql+') WHERE unique_sequences>='+str(cut)+' GROUP BY cluster_id) GROUP BY mask ORDER BY mask').fetchall()
    return incidence_patterns([r[0]for r in rows],[r[1]for r in rows],study_names)

def refresh_programme_sensitivity(summary):
    """Refresh old snapshots too; source mirrors within a programme count once."""
    db=duckdb.connect();db.execute("SET memory_limit='3GB'");db.execute('SET threads=2')
    for t in summary['thresholds']:
        if t.get('programme_sequence_union_deduplicated'):continue
        folder=OUT/('clusters_'+str(t['identity_threshold']).replace('.',''))
        sql=deduplicated_programme_sql(folder/'study_counts.parquet',folder/'membership.parquet',OUT/'sequences.parquet',OUT/'sequence_studies.parquet')
        names=[p['study']for p in t['coverage_by_minimum_sequences_per_project']['1']['project_overlap']if p['study']not in RELATED_PROJECTS]+['Wang/Zhang programme (two accessions combined)']
        t['programme_sensitivity']=incidence_sql(db,sql,names,3)
        t['programme_sequence_union_deduplicated']=True
    db.close()
    (OUT/'families.json').write_text(json.dumps(summary,indent=2))
    return summary

def incidence_summary(matrix,study_names,seed=20261122):
    """Rows=groups, columns=projects. Resampling bands are NOT confidence bounds.

    Chao2 is an assumption-sensitive diagnostic of this sampled repertoire
    universe, never an estimate of all possible or functional VHH sequences.
    """
    matrix=np.asarray(matrix,dtype=bool);matrix=matrix[matrix.any(axis=1)]
    T=matrix.shape[1];assert T<=63
    masks=(matrix.astype(np.uint64)*(np.uint64(1)<<np.arange(T,dtype=np.uint64))).sum(axis=1)
    patterns,weights=np.unique(masks,return_counts=True)
    return incidence_patterns(patterns,weights,study_names,seed)

def incidence_patterns(patterns,weights,study_names,seed=20261122):
    """Exact statistics from repeated overlap patterns; no dense group matrix."""
    T=len(study_names);assert T<=63
    patterns=np.asarray(patterns,dtype=np.uint64);weights=np.asarray(weights,dtype=np.int64)
    keep=(patterns!=0)&(weights>0);patterns=patterns[keep];weights=weights[keep]
    freq=np.array([int(x).bit_count()for x in patterns],dtype=np.int64);S=int(weights.sum())
    q1=int(weights[freq==1].sum());q2=int(weights[freq==2].sum());U=int((weights*freq).sum())
    unseen=(T-1)/T*(q1*q1/(2*q2) if q2 else q1*(q1-1)/2)if T>=2 else None
    A=((T-1)*q1)/((T-1)*q1+2*q2)if q1 and T>1 else 0
    sample_coverage=1-q1/U*A if U and T>=2 else None
    frequency_counts=np.bincount(freq,weights=weights,minlength=T+1)
    expected=[]
    for k in range(1,T+1):
        expected.append(float(sum(n*(1-(math.comb(T-f,k)/math.comb(T,k)if T-f>=k else 0))for f,n in enumerate(frequency_counts)if n)))
    rng=np.random.default_rng(seed);curves=[]
    for _ in range(256):
        seen=0;curve=[]
        for i in rng.permutation(T):
            seen|=1<<int(i);curve.append(int(weights[(patterns&seen)!=0].sum()))
        curves.append(curve)
    quant=np.quantile(curves,[.10,.90],axis=0)if S else np.zeros((2,T))
    projects=[]
    for i,name in enumerate(study_names):
        own=(patterns&(1<<i))!=0;n=int(weights[own].sum());exclusive=int(weights[own&(freq==1)].sum())
        projects.append({'study':name,'groups':n,'exclusive_groups':exclusive,'shared_groups':n-exclusive,'shared_fraction':(n-exclusive)/n if n else None})
    shares=[p['shared_fraction']for p in projects if p['shared_fraction']is not None]
    return {'projects':T,'observed_groups':S,'one_project_groups':q1,'two_project_groups':q2,'incidences':U,
        'chao2_unseen':unseen,'chao2_total':S+unseen if unseen is not None else None,
        'observed_share_of_chao2':S/(S+unseen)if S and unseen is not None else None,
        'incidence_sample_coverage':sample_coverage,
        'rarefaction':[{'projects':k+1,'expected':v,'p10':float(quant[0,k]),'p90':float(quant[1,k])}for k,v in enumerate(expected)],
        'project_overlap':projects,'median_project_shared_fraction':float(np.median(shares))if shares else None,
        'global_vhh_space_coverage':None}

def fasta(db):
    p=OUT/'frameworks.fasta'
    if p.exists():return p
    log('Exporting exact framework sequences')
    with open(str(p)+'.tmp','w')as h:
        sql='SELECT lower(hex(framework_id)) id,framework_aa FROM read_parquet('+q(OUT/'frameworks.parquet')+') ORDER BY framework_aa'
        for batch in db.sql(sql).to_arrow_reader(100000):
            h.writelines('>'+r['id']+'\n'+r['framework_aa']+'\n'for r in batch.to_pylist())
    Path(str(p)+'.tmp').replace(p);return p

def main(thresholds=None,summary_name='families.json'):
    with (OUT/'families.lock').open('a')as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        return _main(THRESHOLDS if thresholds is None else thresholds,summary_name)

def _main(thresholds,summary_name):
    db=connect();fa=fasta(db);summary={'thresholds':[],'definition':'Greedy approximate framework-only sequence clusters; not germline families or B-cell clones.'}
    summary['software_version']=subprocess.check_output([str(MMSEQS),'version'],text=True).strip()
    if (OUT/'coarse_hierarchy.json').exists():summary['coarse_hierarchy']=json.loads((OUT/'coarse_hierarchy.json').read_text())
    inp=reader([OUT/'sequences.parquet'])
    for threshold in thresholds:
        label=str(threshold).replace('.','');folder=OUT/('clusters_'+label);folder.mkdir(exist_ok=True)
        prefix=folder/'frameworks';tsv=Path(str(prefix)+'_cluster.tsv')
        cmd=[str(MMSEQS),'easy-linclust',str(fa),str(prefix),str(folder/'tmp'),
             '--min-seq-id',str(threshold),'--seq-id-mode','2','--alignment-mode','3',
             '-c','0.98','--cov-mode','0','--cluster-mode','2','--kmer-per-seq','80',
             '--mask','0','--threads','4','--split-memory-limit','6G','--remove-tmp-files','1']
        execution={'method':'Exact framework-ID projection; no alignment command'}if threshold==1.0 else {'fallback_command':cmd,'actual_workflow_file':str(folder/('hierarchical-commands.json'if threshold==.9 else 'shared-command.json'))}
        (folder/'command.json').write_text(json.dumps(execution,indent=2))
        if not tsv.exists() and threshold!=1.0:
            log('Clustering frameworks',threshold)
            with (folder/'run.log').open('w')as handle:subprocess.run(cmd,stdout=handle,stderr=subprocess.STDOUT,check=True)
        if threshold==1.0:
            copy(db,'SELECT framework_id cluster_id,framework_id FROM read_parquet('+q(OUT/'frameworks.parquet')+')',f'clusters_{label}/membership.parquet')
        else:
            mapping="read_csv("+q(tsv)+",delim='\t',header=false,columns={'cluster':'VARCHAR','framework':'VARCHAR'})"
            copy(db,'SELECT from_hex(cluster) cluster_id,from_hex(framework) framework_id FROM '+mapping,f'clusters_{label}/membership.parquet')
        m=reader([folder/'membership.parquet'])
        assert db.execute('SELECT count(*),count(distinct framework_id) FROM '+m).fetchone()==db.execute('SELECT count(*),count(*) FROM read_parquet('+q(OUT/'frameworks.parquet')+')').fetchone()
        copy(db,'SELECT m.cluster_id,count(*) unique_sequences, count(DISTINCT s.framework_id) exact_frameworks,bit_or(s.source_mask) source_mask FROM '+inp+' s JOIN '+m+' m USING(framework_id) GROUP BY m.cluster_id',f'clusters_{label}/groups.parquet')
        copy(db,'SELECT m.cluster_id,st.study,count(*) unique_sequences FROM '+inp+' s JOIN '+m+' m USING(framework_id) JOIN read_parquet('+q(OUT/'sequence_studies.parquet')+') st USING(sequence_id) GROUP BY m.cluster_id,st.study',f'clusters_{label}/study_counts.parquet')
        groups=db.execute('SELECT source_mask,count(*),count(*) FILTER(WHERE unique_sequences>=10),sum(unique_sequences) FROM read_parquet('+q(folder/'groups.parquet')+') GROUP BY source_mask').fetchall()
        assert sum(int(r[3])for r in groups)==json.loads((OUT/'inventory.json').read_text())['unique_complete_domains'],'A clustering member failed to map back to the exact inventory'
        total=sum(n for mask,n,supported,seqs in groups);multi=sum(n for mask,n,supported,seqs in groups if mask.bit_count()>1)
        source=[]
        for i,name in enumerate(ORDER):
            n=sum(n for mask,n,_,_ in groups if mask&(1<<i));exclusive=sum(n for mask,n,_,_ in groups if mask==1<<i)
            source.append({'source':name,'groups':n,'exclusive_groups':exclusive,'shared_groups':n-exclusive,
                'supported_groups':sum(k for mask,_,k,_ in groups if mask&(1<<i)),
                'supported_exclusive_groups':sum(k for mask,_,k,_ in groups if mask==1<<i),
                'supported_additional_to_legacy':sum(k for mask,_,k,_ in groups if mask&(1<<i)and not mask&(1<<ORDER.index('Legacy library'))),
                'additional_to_legacy':sum(n for mask,n,_,_ in groups if mask&(1<<i)and not mask&(1<<ORDER.index('Legacy library')))})
        counts_sql='SELECT * FROM read_parquet('+q(folder/'study_counts.parquet')+')'
        study_names=[r[0]for r in db.execute('SELECT DISTINCT study FROM ('+counts_sql+') ORDER BY study').fetchall()]
        coverage={str(cut):incidence_sql(db,counts_sql,study_names,cut)for cut in [1,3,10]}
        # Conservative sensitivity for the related Wang/Zhang sequencing programme.
        paired=[i for i,s in enumerate(study_names)if s in ['PRJNA1148326','PRJNA1291406']]
        programme=None
        if len(paired)==2:
            combined=deduplicated_programme_sql(folder/'study_counts.parquet',folder/'membership.parquet',OUT/'sequences.parquet',OUT/'sequence_studies.parquet')
            programme=incidence_sql(db,combined,[s for s in study_names if s not in RELATED_PROJECTS]+['Wang/Zhang programme (two accessions combined)'],3)
        result={'identity_threshold':threshold,'groups':total,'multi_database_groups':multi,
          'method':'Exact framework amino-acid strings; no alignment or similarity merging'if threshold==1.0 else ('Hierarchical all-member merge of 95% groups'if threshold==.9 else 'Full Linclust2 workflow'),
          'single_database_groups':total-multi,'groups_with_10_sequences':sum(x[2]for x in groups),
          'groups_with_ngs_project_link':coverage['1']['observed_groups'],
          'multi_project_groups':coverage['1']['observed_groups']-coverage['1']['one_project_groups'],
          'groups_without_ngs_project_link':total-coverage['1']['observed_groups'],
          'sources':source,'coverage_by_minimum_sequences_per_project':coverage,'programme_sensitivity':programme,
          'programme_sequence_union_deduplicated':len(paired)==2}
        pairs=[]
        for i,a in enumerate(source):
            for j,b in enumerate(source):
                overlap=sum(n for mask,n,_,_ in groups if mask&(1<<i) and mask&(1<<j))
                supported_overlap=sum(k for mask,_,k,_ in groups if mask&(1<<i) and mask&(1<<j))
                pairs.append({'a':a['source'],'b':b['source'],'shared_groups':overlap,
                  'fraction_of_a':overlap/a['groups'] if a['groups'] else None,
                  'shared_supported_groups':supported_overlap,
                  'fraction_of_supported_a':supported_overlap/a['supported_groups'] if a['supported_groups'] else None})
        result['database_pairs']=pairs
        size_rows=db.execute('SELECT CASE WHEN unique_sequences=1 THEN \'1\' WHEN unique_sequences<10 THEN \'2–9\' WHEN unique_sequences<100 THEN \'10–99\' WHEN unique_sequences<1000 THEN \'100–999\' ELSE \'1,000+\' END size_bin,count(*) groups,sum(unique_sequences) sequences,count(*) FILTER(WHERE bit_count(source_mask)>1) multi_database_groups FROM read_parquet('+q(folder/'groups.parquet')+') GROUP BY size_bin').fetchall()
        result['group_size_bins']=[{'distinct_sequences_per_group':label,'groups':n,'sequences':int(seqs),'multi_database_groups':shared}for label,n,seqs,shared in size_rows]
        result['singleton_groups']=sum(r['groups']for r in result['group_size_bins']if r['distinct_sequences_per_group']=='1')
        supported=[r for r in result['group_size_bins']if r['distinct_sequences_per_group']not in ['1','2–9']]
        result['sequences_in_groups_with_10_sequences']=sum(r['sequences']for r in supported)
        result['multi_database_groups_with_10_sequences']=sum(r['multi_database_groups']for r in supported)
        # Source mirrors do not add a biological sampling unit. Require actual
        # support within each original project as a separate sharing measure.
        result['supported_groups_in_two_projects_with_three_sequences_each']=db.execute(
          'SELECT count(*) FROM read_parquet('+q(folder/'groups.parquet')+') g JOIN '
          '(SELECT cluster_id,count(*) qualifying_projects FROM ('+counts_sql+') '
          'WHERE unique_sequences>=3 GROUP BY cluster_id) p USING(cluster_id) '
          'WHERE g.unique_sequences>=10 AND p.qualifying_projects>=2').fetchone()[0]
        # Largest groups let the user inspect which databases contribute without
        # attempting to draw millions of sequence nodes.
        top=db.execute('SELECT lower(hex(cluster_id)),unique_sequences,exact_frameworks,source_mask FROM read_parquet('+q(folder/'groups.parquet')+') ORDER BY unique_sequences DESC,cluster_id LIMIT 30').fetchall()
        result['largest_groups']=[{'rank':rank,'id':cl,'unique_sequences':n,'exact_frameworks':f,'sources':[ORDER[i]for i in range(len(ORDER))if mask&(1<<i)]}for rank,(cl,n,f,mask)in enumerate(top,1)]
        summary['thresholds'].append(result)
        (OUT/summary_name).write_text(json.dumps(summary,indent=2));log('Framework groups',threshold,total,'multiple databases',multi)
    db.close()

if __name__=='__main__':main()
