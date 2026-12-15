"""Verify persisted inventory, provenance and clustering totals before publication."""
import json,math,time
import duckdb,pyarrow.parquet as pq
from build import OUT

def main(summary_name='families.json',output_name='artifact_checks.json'):
    inv=json.loads((OUT/'inventory.json').read_text());fam=json.loads((OUT/summary_name).read_text())
    assays=json.loads((OUT/'assays.json').read_text());partial=json.loads((OUT/'partials.json').read_text())
    checked=[]
    def check(label,condition):
        assert condition,label
        checked.append(label)
    for file,key in [('sequences','unique_complete_domains'),('observation_links','raw_observations'),('input_domain_map','unique_input_strings'),('frameworks','exact_frameworks')]:
        check(file+' row count',pq.ParquetFile(OUT/(file+'.parquet')).metadata.num_rows==inv[key])
    check('near-complete row count',pq.ParquetFile(OUT/'near_complete_domains.parquet').metadata.num_rows==partial['unique_near_complete_domain_strings'])
    check('sequence-exclusive totals',sum(s['exclusive_sequences']for s in inv['sources'])==inv['unique_complete_domains']-inv['shared_across_databases'])
    check('incremental contributions reconcile',sum(s['added_in_display_order']for s in inv['sources'])==inv['unique_complete_domains'])
    check('average marginal contributions reconcile',abs(sum(s['fair_share']for s in inv['sources'])-inv['unique_complete_domains'])<.1)
    check('measured assay records retained',pq.ParquetFile(OUT/'measured_assay_observations.parquet').metadata.num_rows==assays['measured_observations_retained'])
    ordered=sorted(fam['thresholds'],key=lambda t:t['identity_threshold'])
    check('broader grouping never increases total group count',all(a['groups']<=b['groups']for a,b in zip(ordered,ordered[1:])))
    check('exact endpoint equals distinct framework strings',next(t['groups']for t in ordered if t['identity_threshold']==1.0)==inv['exact_frameworks'])
    source_totals={s['source']:s['unique_sequences']for s in inv['sources']}
    db=duckdb.connect();db.execute("SET memory_limit='2GB'");db.execute('SET threads=2')
    for t in fam['thresholds']:
        label=str(t['identity_threshold']).replace('.','');folder=OUT/('clusters_'+label)
        n,seqs,fw=db.execute('SELECT count(*),sum(unique_sequences),sum(exact_frameworks) FROM read_parquet(?)',[str(folder/'groups.parquet')]).fetchone()
        check(label+' group total',n==t['groups'])
        check(label+' all sequences assigned',seqs==inv['unique_complete_domains'])
        check(label+' all frameworks assigned',fw==inv['exact_frameworks'])
        check(label+' shared/exclusive groups reconcile',t['single_database_groups']+t['multi_database_groups']==n)
        check(label+' source-exclusive group totals',sum(s['exclusive_groups']for s in t['sources'])==t['single_database_groups'])
        check(label+' source groups bounded by source sequences',all(s['groups']<=source_totals[s['source']]for s in t['sources']))
        check(label+' size bins reconcile',sum(r['groups']for r in t['group_size_bins'])==n and sum(r['sequences']for r in t['group_size_bins'])==seqs)
        check(label+' supported groups reconcile',sum(r['groups']for r in t['group_size_bins']if r['distinct_sequences_per_group']not in ['1','2–9'])==t['groups_with_10_sequences'])
        check(label+' supported exclusive groups reconcile',sum(s['supported_exclusive_groups']for s in t['sources'])==t['groups_with_10_sequences']-t['multi_database_groups_with_10_sequences'])
        check(label+' cross-project supported groups bounded',0<=t['supported_groups_in_two_projects_with_three_sequences_each']<=min(t['groups_with_10_sequences'],t['multi_project_groups']))
        pairs={(r['a'],r['b']):r for r in t['database_pairs']}
        check(label+' database overlap symmetric',all(r['shared_groups']==pairs[b,a]['shared_groups'] and r['shared_supported_groups']==pairs[b,a]['shared_supported_groups'] for (a,b),r in pairs.items()))
        check(label+' database overlap diagonals reconcile',all(pairs[r['source'],r['source']]['shared_groups']==r['groups'] and pairs[r['source'],r['source']]['shared_supported_groups']==r['supported_groups'] for r in t['sources']))
        check(label+' database overlap fractions bounded',all(v is None or 0<=v<=1 for r in pairs.values()for v in [r['fraction_of_a'],r['fraction_of_supported_a']]))
        for cut,c in t['coverage_by_minimum_sequences_per_project'].items():
            rr=c['rarefaction'];S=c['observed_groups']
            check(label+' cut '+cut+' accumulation endpoints',abs(rr[-1]['expected']-S)<1e-6 and rr[-1]['p10']==rr[-1]['p90']==S)
            check(label+' cut '+cut+' accumulation monotonic',all(a['expected']<=b['expected']+1e-6 for a,b in zip(rr,rr[1:])))
            check(label+' cut '+cut+' frequency counts',0<=c['one_project_groups']+c['two_project_groups']<=S)
            check(label+' cut '+cut+' global coverage remains unknown',c['global_vhh_space_coverage']is None)
    db.close()
    result={'passed':len(checked),'checks':checked,'verified_at':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())}
    (OUT/output_name).write_text(json.dumps(result,indent=2));return result

if __name__=='__main__':print(json.dumps(main(),indent=2))
