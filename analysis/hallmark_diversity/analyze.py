"""Exact hallmark/project and CDR-length counts, with sampled edit similarity."""
import csv
import hashlib
import json
import math
import time
from pathlib import Path

import duckdb
import numpy as np
from Bio import Align

from annotate import BASE, OUT, RESULTS


def q(value):
    return "'" + str(value).replace("'", "''") + "'"


def log(*args):
    print(time.strftime('%H:%M:%S'), *args, flush=True)


def dicts(db, sql):
    cur = db.execute(sql)
    names = [d[0] for d in cur.description]
    return [dict(zip(names, row)) for row in cur.fetchall()]


def csv_write(name, rows):
    if not rows:
        return
    with (RESULTS / name).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def length_stats(hist):
    total = sum(hist.values())
    if not total:
        return None
    values = sorted(hist)
    mean = sum(k * v for k, v in hist.items()) / total
    sd = math.sqrt(max(0, sum(v * (k - mean)**2 for k, v in hist.items()) / total))
    def quantile(p):
        target = max(1, math.ceil(p * total))
        cumulative = 0
        for k in values:
            cumulative += hist[k]
            if cumulative >= target:
                return k
    return dict(n=total, mean=mean, sd=sd, minimum=min(values), maximum=max(values),
                p05=quantile(.05), p25=quantile(.25), median=quantile(.5),
                p75=quantile(.75), p95=quantile(.95), mode=min(values, key=lambda k: (-hist[k], k)),
                histogram=[[k, hist[k]] for k in values])


def similarity(samples, hallmark, cdr, aligner, max_pairs=20000):
    sequences = [s[cdr] for s in samples if s[cdr]]
    n = len(sequences)
    if n < 2:
        return {'sample_domains': n, 'pairs': 0, 'mean': None, 'median': None,
                'p10': None, 'p90': None, 'same_length_pairs': 0, 'same_length_identity': None}
    rng = np.random.default_rng(int.from_bytes(hashlib.sha256((hallmark + cdr).encode()).digest()[:8], 'big'))
    if n * (n - 1) // 2 <= max_pairs:
        pairs = [(i, j) for i in range(n) for j in range(i)]
        scheme = 'All unordered pairs in the retained sample'
    else:
        ii = rng.integers(0, n, size=max_pairs)
        jj = rng.integers(0, n - 1, size=max_pairs)
        jj += jj >= ii
        pairs = zip(ii, jj)
        scheme = f'{max_pairs:,} random distinct-domain pairs with replacement from the retained sample'
    scores = []
    same_length = []
    for i, j in pairs:
        a, b = sequences[i], sequences[j]
        scores.append(1 + aligner.score(a, b) / max(len(a), len(b)))
        if len(a) == len(b):
            same_length.append(sum(x == y for x, y in zip(a, b)) / len(a))
    return dict(sample_domains=n, pairs=len(scores), mean=float(np.mean(scores)),
                median=float(np.median(scores)), p10=float(np.quantile(scores, .1)),
                p90=float(np.quantile(scores, .9)), same_length_pairs=len(same_length),
                same_length_identity=float(np.mean(same_length)) if same_length else None,
                sampling=scheme)


def main():
    complete = json.loads((OUT / 'annotation_complete.json').read_text())
    panel = json.loads((RESULTS / 'historical_panel.json').read_text())
    panel_map = {r['hallmark']: r for r in panel['patterns']}
    db = duckdb.connect(str(OUT / 'analysis.duckdb'))
    db.execute("SET memory_limit='6GB'; SET threads=4; SET preserve_insertion_order=false")
    db.execute('SET temp_directory=' + q(OUT / 'spill'))
    db.execute('CREATE OR REPLACE VIEW annotations AS SELECT * FROM read_parquet(' + q(OUT / 'annotations/*.parquet') + ')')
    db.execute('CREATE OR REPLACE VIEW included AS SELECT * FROM annotations WHERE numbering_matches_inventory AND hallmark IS NOT NULL')
    db.execute('CREATE OR REPLACE TABLE panel AS SELECT * FROM (VALUES ' + ','.join('(' + q(h) + ')' for h in panel_map) + ') t(hallmark)')
    db.execute('CREATE OR REPLACE VIEW chosen AS SELECT a.* FROM included a JOIN panel USING(hallmark)')
    log('Counting all hallmark patterns')
    all_counts = dicts(db, 'SELECT hallmark,count(*) unique_sequences FROM included GROUP BY 1 ORDER BY 2 DESC,1')
    csv_write('all_observed_hallmarks.csv', all_counts)
    counts = {r['hallmark']: r['unique_sequences'] for r in all_counts}
    log('Linking original NGS projects')
    study_path = OUT / 'panel_study_links.parquet'
    if not study_path.exists():
        db.execute('COPY (SELECT c.sequence_id,c.hallmark,s.study FROM chosen c JOIN read_parquet(' +
                   q(BASE / 'sequence_studies.parquet') + ') s USING(sequence_id)) TO ' + q(study_path) + ' (FORMAT PARQUET, COMPRESSION ZSTD)')
    db.execute('CREATE OR REPLACE VIEW study_links AS SELECT * FROM read_parquet(' + q(study_path) + ')')
    study_counts = dicts(db, 'SELECT hallmark,study,count(*) unique_sequences FROM study_links GROUP BY 1,2 ORDER BY 1,2')
    csv_write('hallmark_by_study.csv', study_counts)
    linked = dicts(db, 'SELECT hallmark,count(distinct sequence_id) n FROM study_links GROUP BY 1')
    linked_map = {r['hallmark']: r['n'] for r in linked}
    study_totals = json.loads((BASE / 'study_link_coverage.json').read_text())['project_sequence_counts']
    projects = [r['study'] for r in study_totals]
    # Collapse the two known related programme accessions, using unique domains.
    programme_counts = dicts(db, "SELECT hallmark,CASE WHEN study IN ('PRJNA1148326','PRJNA1291406') THEN 'Wang/Zhang programme' ELSE study END programme,count(distinct sequence_id) unique_sequences FROM study_links GROUP BY 1,2")
    csv_write('hallmark_by_programme.csv', programme_counts)
    by_hallmark = {h: {s: 0 for s in projects} for h in panel_map}
    by_programme = {h: {} for h in panel_map}
    for r in study_counts:
        by_hallmark[r['hallmark']][r['study']] = r['unique_sequences']
    for r in programme_counts:
        by_programme[r['hallmark']][r['programme']] = r['unique_sequences']
    length_rows = []
    cdr_results = {h: {} for h in panel_map}
    for cdr in ('cdr1', 'cdr2', 'cdr3'):
        log('Exact length and CDR-sequence counts:', cdr)
        lengths = dicts(db, 'SELECT hallmark,length(' + cdr + ') length,count(*) unique_domains FROM chosen GROUP BY 1,2 ORDER BY 1,2')
        for r in lengths:
            length_rows.append({'cdr': cdr, **r})
        histograms = {h: {} for h in panel_map}
        for r in lengths:
            histograms[r['hallmark']][r['length']] = r['unique_domains']
        diversity = dicts(db, 'WITH counts AS (SELECT hallmark,' + cdr + ' sequence,count(*) n FROM chosen GROUP BY 1,2) SELECT hallmark,count(*) distinct_cdr_sequences,sum(n)::BIGINT domains,sum(n::DOUBLE*(n-1)) identical_ordered_pairs FROM counts GROUP BY 1')
        diversity_map = {r['hallmark']: r for r in diversity}
        for h in panel_map:
            length = length_stats(histograms[h])
            r = diversity_map.get(h, {})
            n = r.get('domains', 0)
            cdr_results[h][cdr] = {'length': length, 'distinct_sequences': r.get('distinct_cdr_sequences', 0),
                                  'identical_pair_fraction': r.get('identical_ordered_pairs', 0) / (n * (n - 1)) if n > 1 else None}
    csv_write('cdr_length_distributions.csv', length_rows)
    log('Selecting deterministic SHA256-bottom samples (up to 2,048 domains per pattern)')
    sample_path = OUT / 'cdr_similarity_samples.parquet'
    if not sample_path.exists():
        db.execute('COPY (SELECT hallmark,unnest(min_by(struct_pack(sequence_id:=sequence_id,cdr1:=cdr1,cdr2:=cdr2,cdr3:=cdr3),sequence_id,2048)) s FROM chosen GROUP BY hallmark) TO ' + q(sample_path) + ' (FORMAT PARQUET, COMPRESSION ZSTD)')
    samples = dicts(db, 'SELECT * FROM read_parquet(' + q(sample_path) + ')')
    sample_map = {h: [] for h in panel_map}
    for r in samples:
        sample_map[r['hallmark']].append(r['s'])
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 0
    aligner.mismatch_score = -1
    aligner.open_gap_score = -1
    aligner.extend_gap_score = -1
    for i, h in enumerate(panel_map):
        for cdr in ('cdr1', 'cdr2', 'cdr3'):
            cdr_results[h][cdr]['similarity'] = similarity(sample_map[h], h, cdr, aligner)
        if i % 16 == 0:
            log('Pairwise CDR similarity', i + 1, '/ 128')
    rows = []
    for h, original in panel_map.items():
        n = counts.get(h, 0)
        studies = by_hallmark[h]
        programme = by_programme[h]
        study_ns = {str(k): sum(v >= k for v in studies.values()) for k in (1, 10, 100)}
        programme_ns = {str(k): sum(v >= k for v in programme.values()) for k in (1, 10, 100)}
        rows.append(dict(hallmark=h, unique_sequences=n, legacy_count=original['legacy_count'],
                         sequences_with_study=linked_map.get(h, 0), sequences_without_study=n-linked_map.get(h, 0),
                         studies=studies, study_counts=study_ns, programme_counts=programme_ns,
                         largest_study=max(studies, key=studies.get),
                         largest_study_fraction=max(studies.values()) / linked_map[h] if linked_map.get(h) else None,
                         cdrs=cdr_results[h]))
    rows.sort(key=lambda r: (-r['unique_sequences'], r['hallmark']))
    totals = dicts(db, 'SELECT count(*) annotated,count(*) FILTER(WHERE NOT numbering_matches_inventory) inventory_mismatches,count(*) FILTER(WHERE hallmark IS NULL) missing_hallmark,count(*) FILTER(WHERE numbering_matches_inventory AND hallmark IS NOT NULL) included FROM annotations')[0]
    totals.update(panel_patterns=128, panel_sequences=sum(r['unique_sequences'] for r in rows),
                  all_observed_patterns=len(all_counts), original_project_groups=len(projects))
    totals['panel_fraction_of_included_sequences'] = totals['panel_sequences'] / totals['included']
    replication = {}
    for threshold in ('1', '10', '100'):
        ns = [r['study_counts'][threshold] for r in rows]
        replication[threshold] = {'replicated_patterns': sum(n >= 2 for n in ns), 'denominator': 128,
                                  'fraction_replicated': sum(n >= 2 for n in ns) / 128,
                                  'minimum_studies': min(ns), 'maximum_studies': max(ns),
                                  'minimum_hallmarks': [r['hallmark'] for r in rows if r['study_counts'][threshold] == min(ns)],
                                  'maximum_hallmarks': [r['hallmark'] for r in rows if r['study_counts'][threshold] == max(ns)],
                                  'merged_programme_replicated_patterns': sum(r['programme_counts'][threshold] >= 2 for r in rows)}
    result = {'created_at': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'totals': totals,
              'replication': replication, 'projects': study_totals, 'patterns': rows,
              'historical_panel': panel, 'annotation_audit': complete,
              'methods': {
                  'hallmark': 'Exact amino acids at IMGT 42/49/50/52; original 128-pattern SUB_Summary panel, all >=5,000 original records.',
                  'count': 'Each complete-domain amino-acid identity counted once globally; read abundance and database mirrors do not multiply counts.',
                  'studies': 'Original NGS project accessions plus one author archive (19 groups), not database names or certified independent donors. Missing project metadata remains unknown.',
                  'length': 'Full AntPack IMGT CDR regions including insertions; exact population histograms. p05-p95 is the central 90% of lengths, not a confidence interval.',
                  'similarity': '1 - Levenshtein edit distance / longer CDR length. Identical strings = 100%; substitutions and insertions/deletions reduce the score. Not structural similarity or a standard alignment-identity percentage.',
                  'similarity_sampling': 'Up to 2,048 deterministic SHA256-bottom distinct full domains per hallmark; 20,000 random distinct-domain pairs per CDR, or all pairs for small samples. Repeated CDR strings remain weighted by their occurrence across unique full domains. Empty CDR strings excluded from similarity only. Pair quantiles are descriptive, not biological confidence intervals.',
                  'same_length_identity': 'Ungapped positional identity among sampled pairs whose CDR lengths match; conditional on equal length and therefore a different comparison population.',
                  'interpretation': 'Pooled descriptive sequence diversity; not clone/germline-adjusted, donor-balanced, causal, functional, or novel-association validation. R50 alone is not proof of autonomous VHH function.',
                  'exclusions': 'Missing hallmark position or disagreement with stored canonical framework/CDR3 numbering excluded and counted explicitly; no raw data or designer rules changed.',
              }}
    (RESULTS / 'hallmark_diversity.json').write_text(json.dumps(result, indent=2))
    summary = []
    for r in rows:
        basic = {k: r[k] for k in ('hallmark', 'unique_sequences', 'sequences_with_study', 'sequences_without_study', 'largest_study', 'largest_study_fraction')}
        basic.update({'studies_ge' + k: v for k, v in r['study_counts'].items()})
        summary.append(basic)
    csv_write('hallmark_counts_and_replication.csv', summary)
    cdr_table = []
    for r in rows:
        for cdr, d in r['cdrs'].items():
            a = {'hallmark': r['hallmark'], 'cdr': cdr, 'unique_full_domains': r['unique_sequences'],
                 'distinct_cdr_sequences': d['distinct_sequences'], 'identical_pair_fraction': d['identical_pair_fraction']}
            if d['length']:
                a.update({'length_' + k: v for k, v in d['length'].items() if k != 'histogram'})
            a.update({'similarity_' + k: v for k, v in d['similarity'].items()})
            cdr_table.append(a)
    csv_write('cdr_variability.csv', cdr_table)
    # Exact count identities; quantitative uncertainty is not inferred from row abundance.
    assert sum(counts.values()) == totals['included']
    assert len(rows) == 128 and len({r['hallmark'] for r in rows}) == 128
    for r in rows:
        assert r['sequences_with_study'] <= r['unique_sequences']
        assert r['study_counts']['1'] >= r['study_counts']['10'] >= r['study_counts']['100']
        for d in r['cdrs'].values():
            assert d['length']['n'] == r['unique_sequences']
            assert 0 <= d['identical_pair_fraction'] <= 1
            assert 0 <= d['similarity']['mean'] <= 1
    checks = {'patterns': len(rows), 'cdr_rows': len(cdr_table), 'annotation_rows': totals['annotated'],
              'histogram_sums_and_diversity_bounds': True, 'study_threshold_monotonicity': True,
              'global_count_partition': True}
    (RESULTS / 'checks.json').write_text(json.dumps(checks, indent=2))
    log('Finished', json.dumps(totals), json.dumps(replication))
    db.close()


if __name__ == '__main__':
    main()
