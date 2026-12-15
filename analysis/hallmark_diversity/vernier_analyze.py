"""Nested hallmark + exact vernier groups; every supported group is analyzed."""
import json
import multiprocessing as mp
import os
import shutil
import time

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
from Bio import Align

from annotate import BASE, OUT, RESULTS
from analyze import q, dicts, log, csv_write, similarity
from vernier_annotate import POSITIONS


def pair_batch(rows):
    a = Align.PairwiseAligner()
    a.mode = 'global'
    a.match_score = 0
    a.mismatch_score = -1
    a.open_gap_score = -1
    a.extend_gap_score = -1
    results = []
    for row in rows:
        h, v, samples = row['hallmark'], row['vernier'], row['samples']
        result = {'hallmark': h, 'vernier': v}
        for cdr in ('cdr1', 'cdr2', 'cdr3'):
            d = similarity(samples, h + v, cdr, a, max_pairs=2000)
            result.update({cdr + '_' + k: val for k, val in d.items() if k != 'sampling'})
        results.append(result)
    return results


def main():
    json.loads((OUT / 'vernier_complete.json').read_text())
    hallmark = json.loads((RESULTS / 'hallmark_diversity.json').read_text())
    db = duckdb.connect(str(OUT / 'vernier.duckdb'))
    db.execute("SET memory_limit='6GB';SET threads=4;SET preserve_insertion_order=false")
    db.execute('SET temp_directory=' + q(OUT / 'vernier_spill'))
    db.execute("SET max_temp_directory_size='16GB'")
    (OUT / 'vernier_analysis_pid.json').write_text(json.dumps({'pid':os.getpid(),'temporary_storage_limit':'16GB'}))
    panel = [r['hallmark'] for r in hallmark['patterns']]
    db.execute('CREATE OR REPLACE TABLE panel AS SELECT * FROM (VALUES ' + ','.join('(' + q(h) + ')' for h in panel) + ') t(hallmark)')
    joined = OUT / 'vernier_domains.parquet'
    if not joined.exists():
        log('Linking hallmark, vernier and full CDR annotations')
        db.execute('COPY (SELECT a.*,v.vernier FROM read_parquet(' + q(OUT / 'annotations/*.parquet') +
                   ') a JOIN read_parquet(' + q(OUT / 'vernier_annotations/*.parquet') +
                   ') v USING(sequence_id) JOIN panel USING(hallmark) WHERE a.numbering_matches_inventory AND a.hallmark IS NOT NULL AND v.vernier IS NOT NULL) TO ' +
                   q(joined) + ' (FORMAT PARQUET, COMPRESSION ZSTD)')
    db.execute('CREATE OR REPLACE VIEW domains AS SELECT * FROM read_parquet(' + q(joined) + ')')
    # Position 52 occurs in both labels; confirm the duplicated letter agrees.
    assert db.execute('SELECT count(*) FROM domains WHERE substr(hallmark,4,1)!=substr(vernier,5,1)').fetchone()[0] == 0
    counts = OUT / 'vernier_group_counts.parquet'
    if not counts.exists():
        log('Exact counts for every hallmark + vernier signature')
        db.execute('COPY (SELECT hallmark,vernier,count(*) n FROM domains GROUP BY 1,2) TO ' + q(counts) + ' (FORMAT PARQUET, COMPRESSION ZSTD)')
    db.execute('CREATE OR REPLACE VIEW groups AS SELECT * FROM read_parquet(' + q(counts) + ')')
    db.execute('CREATE OR REPLACE VIEW supported AS SELECT * FROM groups WHERE n>=10')
    group_stats = dicts(db, 'SELECT hallmark,count(*) all_groups,sum(n)::BIGINT all_sequences,count(*) FILTER(WHERE n=1) singleton_groups,count(*) FILTER(WHERE n>=10) supported_groups,sum(n) FILTER(WHERE n>=10)::BIGINT supported_sequences FROM groups GROUP BY 1')
    log('Vernier counts', sum(r['all_groups'] for r in group_stats), 'all;', sum(r['supported_groups'] for r in group_stats), 'with >=10 domains')
    db.execute('CREATE OR REPLACE VIEW supported_domains AS SELECT d.* FROM domains d JOIN supported USING(hallmark,vernier)')
    study_file = OUT / 'vernier_study_counts.parquet'
    if not study_file.exists():
        db.execute('COPY (SELECT d.hallmark,d.vernier,s.study,count(*) n FROM domains d JOIN read_parquet(' + q(BASE / 'sequence_studies.parquet') + ') s USING(sequence_id) GROUP BY 1,2,3) TO ' + q(study_file) + ' (FORMAT PARQUET, COMPRESSION ZSTD)')
    db.execute('CREATE OR REPLACE VIEW studies AS SELECT * FROM read_parquet(' + q(study_file) + ')')
    study_summary = OUT / 'vernier_study_summary.parquet'
    if not study_summary.exists():
        db.execute('COPY (SELECT g.*,coalesce(s.studies_ge1,0) studies_ge1,coalesce(s.studies_ge10,0) studies_ge10,coalesce(s.studies_ge100,0) studies_ge100 FROM groups g LEFT JOIN (SELECT hallmark,vernier,count(*) studies_ge1,count(*) FILTER(WHERE n>=10) studies_ge10,count(*) FILTER(WHERE n>=100) studies_ge100 FROM studies GROUP BY 1,2) s USING(hallmark,vernier)) TO ' + q(study_summary) + ' (FORMAT PARQUET, COMPRESSION ZSTD)')
    db.execute('CREATE OR REPLACE VIEW group_studies AS SELECT * FROM read_parquet(' + q(study_summary) + ')')
    programme_file = OUT / 'vernier_programme_summary.parquet'
    if not programme_file.exists():
        log('Checking related-project sensitivity without double-counting shared domains')
        db.execute("CREATE OR REPLACE TEMP TABLE merged_programme AS SELECT d.hallmark,d.vernier,count(distinct d.sequence_id) n FROM domains d JOIN read_parquet(" + q(BASE / 'sequence_studies.parquet') + ") s USING(sequence_id) WHERE s.study IN ('PRJNA1148326','PRJNA1291406') GROUP BY 1,2")
        pair_counts = ','.join(f'count(*) FILTER(WHERE n>={k}) pair_ge{k}' for k in (1,10,100))
        db.execute("CREATE OR REPLACE TEMP TABLE original_pair AS SELECT hallmark,vernier," + pair_counts + " FROM studies WHERE study IN ('PRJNA1148326','PRJNA1291406') GROUP BY 1,2")
        fields = ','.join(f'g.studies_ge{k}-coalesce(p.pair_ge{k},0)+CASE WHEN m.n>={k} THEN 1 ELSE 0 END programmes_ge{k}' for k in (1,10,100))
        db.execute('COPY (SELECT g.*,' + fields + ' FROM group_studies g LEFT JOIN original_pair p USING(hallmark,vernier) LEFT JOIN merged_programme m USING(hallmark,vernier)) TO ' + q(programme_file) + ' (FORMAT PARQUET, COMPRESSION ZSTD)')
    db.execute('CREATE OR REPLACE VIEW group_studies AS SELECT * FROM read_parquet(' + q(programme_file) + ')')
    replication = dicts(db, 'SELECT hallmark,count(*) supported_groups,' + ','.join(f'count(*) FILTER(WHERE studies_ge{k}>=2) replicated_ge{k},min(studies_ge{k}) minimum_studies_ge{k},max(studies_ge{k}) maximum_studies_ge{k},count(*) FILTER(WHERE programmes_ge{k}>=2) programme_replicated_ge{k}' for k in (1, 10, 100)) + ' FROM group_studies WHERE n>=10 GROUP BY 1')
    csv_write('vernier_replication_by_hallmark.csv', replication)
    # Exact-group aggregation can have a large intermediate state when several
    # DISTINCT and quantile aggregates share millions of input rows. Partition
    # by the grouping key, so no group is split and each state stays bounded.
    partitioned = OUT / 'vernier_supported_partitions'
    if not (partitioned / 'complete.json').exists():
        if partitioned.exists():
            raise RuntimeError('Incomplete supported-domain partition export; inspect before retry')
        log('Partitioning supported groups into 32 bounded, disjoint batches')
        db.execute('COPY (SELECT sequence_id,hallmark,vernier,cdr1,cdr2,cdr3,hash(hallmark || vernier)%32 bucket FROM supported_domains) TO ' + q(partitioned) + ' (FORMAT PARQUET, PARTITION_BY(bucket), COMPRESSION ZSTD)')
        (partitioned / 'complete.json').write_text(json.dumps({'buckets':32}))
    metrics = OUT / 'vernier_cdr_metrics.parquet'
    if not metrics.exists():
        expressions = []
        for cdr in ('cdr1', 'cdr2', 'cdr3'):
            expressions.extend([f'count(distinct {cdr}) {cdr}_distinct', f'avg(length({cdr})) {cdr}_mean_length',
                                f'stddev_pop(length({cdr})) {cdr}_sd_length', f'min(length({cdr})) {cdr}_min_length',
                                f'max(length({cdr})) {cdr}_max_length', f'quantile_disc(length({cdr}),[0.05,0.5,0.95]) {cdr}_length_quantiles'])
        log('Exact CDR diversity and lengths for every >=10-domain vernier group')
        metric_parts = OUT / 'vernier_metrics_parts';metric_parts.mkdir(exist_ok=True)
        for folder in sorted(partitioned.glob('bucket=*')):
            if shutil.disk_usage(OUT).free < 170*1024**3:
                raise RuntimeError('Free-space reserve reached')
            target=metric_parts/(folder.name+'.parquet')
            if target.exists():continue
            db.execute('COPY (SELECT hallmark,vernier,count(*) n,' + ','.join(expressions) + ' FROM read_parquet(' + q(folder/'*.parquet') + ') GROUP BY 1,2) TO ' + q(target.with_suffix('.tmp')) + ' (FORMAT PARQUET, COMPRESSION ZSTD)')
            target.with_suffix('.tmp').replace(target)
            log('Exact CDR metrics',folder.name)
        db.execute('COPY (SELECT * FROM read_parquet(' + q(metric_parts/'*.parquet') + ')) TO ' + q(metrics) + ' (FORMAT PARQUET, COMPRESSION ZSTD)')
    sample_file = OUT / 'vernier_samples.parquet'
    if not sample_file.exists():
        log('Sampling up to 256 full domains per supported vernier group')
        sample_parts = OUT / 'vernier_sample_parts';sample_parts.mkdir(exist_ok=True)
        for folder in sorted(partitioned.glob('bucket=*')):
            if shutil.disk_usage(OUT).free < 170*1024**3:
                raise RuntimeError('Free-space reserve reached')
            target=sample_parts/(folder.name+'.parquet')
            if target.exists():continue
            db.execute('COPY (SELECT hallmark,vernier,min_by(struct_pack(cdr1:=cdr1,cdr2:=cdr2,cdr3:=cdr3),sequence_id,256) samples FROM read_parquet(' + q(folder/'*.parquet') + ') GROUP BY 1,2) TO ' + q(target.with_suffix('.tmp')) + ' (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 2000)')
            target.with_suffix('.tmp').replace(target)
        db.execute('COPY (SELECT * FROM read_parquet(' + q(sample_parts/'*.parquet') + ')) TO ' + q(sample_file) + ' (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 2000)')
    similarity_file = OUT / 'vernier_similarity.parquet'
    if not similarity_file.exists():
        log('Comparing CDR sequences within every supported vernier group')
        batches = (b.to_pylist() for b in pq.ParquetFile(sample_file).iter_batches(batch_size=256))
        start = time.time()
        n = 0
        writer = None
        try:
            with mp.get_context('spawn').Pool(4) as pool:
                for result in pool.imap(pair_batch, batches, chunksize=1):
                    table = pa.Table.from_pylist(result)
                    if writer is None:
                        writer = pq.ParquetWriter(similarity_file.with_suffix('.tmp'), table.schema, compression='zstd')
                    writer.write_table(table.cast(writer.schema))
                    n += len(result)
                    if n % 4096 == 0:
                        status = {'groups': n, 'seconds': round(time.time() - start, 1)}
                        (OUT / 'vernier_similarity_status.json').write_text(json.dumps(status))
                        log('Vernier pairwise progress', status)
        finally:
            if writer is not None:
                writer.close()
        similarity_file.with_suffix('.tmp').replace(similarity_file)
    db.execute('CREATE OR REPLACE VIEW metrics AS SELECT m.*,s.* EXCLUDE(hallmark,vernier),g.* EXCLUDE(hallmark,vernier,n) FROM read_parquet(' + q(metrics) + ') m JOIN read_parquet(' + q(similarity_file) + ') s USING(hallmark,vernier) JOIN group_studies g USING(hallmark,vernier)')
    csv_file = RESULTS / 'vernier_all_supported_groups.csv.gz'
    if not csv_file.exists():
        db.execute('COPY (SELECT * FROM metrics ORDER BY hallmark,n DESC,vernier) TO ' + q(csv_file) + ' (FORMAT CSV, HEADER, COMPRESSION GZIP)')
    # The full catalog stays on disk. The compact inline view shows the 12 most
    # populated signatures of each hallmark, not a fabricated full enumeration.
    top = dicts(db, 'SELECT * FROM metrics QUALIFY row_number() OVER(PARTITION BY hallmark ORDER BY n DESC,vernier)<=12 ORDER BY hallmark,n DESC,vernier')
    top_keys = {(r['hallmark'], r['vernier']) for r in top}
    db.execute('CREATE OR REPLACE TABLE visual_groups AS SELECT hallmark,vernier FROM metrics QUALIFY row_number() OVER(PARTITION BY hallmark ORDER BY n DESC,vernier)<=12')
    top_studies = dicts(db, 'SELECT s.* FROM studies s JOIN visual_groups USING(hallmark,vernier)')
    top_histograms = []
    for cdr in ('cdr1', 'cdr2', 'cdr3'):
        for r in dicts(db, 'SELECT hallmark,vernier,length(' + cdr + ') length,count(*) n FROM domains JOIN visual_groups USING(hallmark,vernier) GROUP BY 1,2,3 ORDER BY 1,2,3'):
            r['cdr'] = cdr
            top_histograms.append(r)
    all_support_summary = dicts(db, 'SELECT count(*) all_groups,sum(n)::BIGINT all_sequences,count(*) FILTER(WHERE n=1) singleton_groups,count(*) FILTER(WHERE n>=10) supported_groups,sum(n) FILTER(WHERE n>=10)::BIGINT supported_sequences FROM groups')[0]
    overall_replication = dicts(db, 'SELECT count(*) supported_groups,' + ','.join(f'count(*) FILTER(WHERE studies_ge{k}>=2) replicated_ge{k},min(studies_ge{k}) minimum_studies_ge{k},max(studies_ge{k}) maximum_studies_ge{k},count(*) FILTER(WHERE programmes_ge{k}>=2) programme_replicated_ge{k}' for k in (1, 10, 100)) + ' FROM group_studies WHERE n>=10')[0]
    result = {'positions': POSITIONS, 'unique_positions_with_hallmarks': 20,
              'totals': all_support_summary, 'replication': overall_replication,
              'by_hallmark': group_stats, 'replication_by_hallmark': replication,
              'top_groups': top, 'top_studies': top_studies, 'top_histograms': top_histograms,
              'minimum_group_size': 10, 'visual_groups_per_hallmark': 12,
              'methods': {
                  'group': 'Exact joint signature of hallmark IMGT 42/49/50/52 and the designer\'s 17 existing vernier positions. Position 52 overlaps: 20 unique positions total. These are project-specific operational categories, not universally accepted biological families.',
                  'scope': 'The same historical 128 hallmark panel. All vernier groups counted; CDR analysis includes every group with >=10 distinct complete domains. Missing vernier positions excluded, not imputed.',
                  'similarity': 'Same normalized Levenshtein similarity as hallmark analysis. Up to 256 SHA256-bottom domains and 2,000 random distinct-domain pairs per CDR; all pairs for small samples. This is descriptive sampled diversity, not clone-adjusted evidence.',
                  'visual': 'Shows the 12 most populated supported subgroups per hallmark. The compressed CSV and local Parquet catalog include every supported subgroup.',
              }}
    (RESULTS / 'vernier_diversity.json').write_text(json.dumps(result, indent=2))
    check = dicts(db, 'SELECT count(*) groups,sum(n)::BIGINT domains,count(*) FILTER(WHERE cdr1_mean IS NULL OR cdr2_mean IS NULL OR cdr3_mean IS NULL) missing_similarity FROM metrics')[0]
    assert check['groups'] == all_support_summary['supported_groups']
    assert check['domains'] == all_support_summary['supported_sequences']
    assert db.execute('SELECT count(*) FROM group_studies WHERE studies_ge100>studies_ge10 OR studies_ge10>studies_ge1').fetchone()[0] == 0
    (RESULTS / 'vernier_checks.json').write_text(json.dumps(check, indent=2))
    log('Vernier analysis complete', json.dumps(all_support_summary), json.dumps(overall_replication))
    db.close()


if __name__ == '__main__':
    main()
