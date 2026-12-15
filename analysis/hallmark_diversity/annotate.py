"""Reproducible full-CDR annotation of the immutable complete-domain inventory.

The historical 128-pattern panel is recovered from SUB_Summary, not inferred
from the top 128 current patterns. All current patterns remain in the output.
"""
import argparse
import hashlib
import json
import multiprocessing as mp
import shutil
import time
from pathlib import Path

import antpack
import openpyxl
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'data_library/derived/crossdb-v1'
OUT = ROOT / 'data_library/derived/hallmark-v1'
RESULTS = Path(__file__).resolve().parent / 'results'
WORKBOOK = Path('/Users/sasenefrem/Documents/Research/VHH_Designer/20260214_Combined_Subfamily_Analysis.xlsx')
SCHEMA = pa.schema([
    ('sequence_id', pa.binary()), ('hallmark', pa.string()),
    ('cdr1', pa.string()), ('cdr2', pa.string()), ('cdr3', pa.string()),
    ('numbering_matches_inventory', pa.bool_()),
])
ANNOTATOR = None
MASKS = {}


def historical_panel():
    RESULTS.mkdir(parents=True, exist_ok=True)
    workbook = openpyxl.load_workbook(WORKBOOK, read_only=True, data_only=True)
    sheet = workbook['SUB_Summary']
    values = list(sheet.values)
    rows = [dict(zip(values[0], r)) for r in values[1:] if r[0]]
    assert len(rows) == len({r['hallmark'] for r in rows}) == 128
    complete_summary = list(workbook['FW_Summary'].values)
    result = {
        'workbook': str(WORKBOOK),
        'workbook_sha256': hashlib.sha256(WORKBOOK.read_bytes()).hexdigest(),
        'sheet': 'SUB_Summary',
        'patterns': [{'hallmark': r['hallmark'], 'legacy_count': r['n_sequences']} for r in rows],
        'minimum_panel_legacy_count': min(r['n_sequences'] for r in rows),
        'all_fw_summary_rows': len(complete_summary) - 1,
        'note': 'Historical selected analysis panel; not an exhaustive list of every observed tetrad. Historical CDR3 statistics are not reused.',
    }
    (RESULTS / 'historical_panel.json').write_text(json.dumps(result, indent=2))
    workbook.close()


def worker(rg):
    global ANNOTATOR, MASKS
    output = OUT / 'annotations' / f'part-{rg:04d}.parquet'
    if output.exists():
        return json.loads(output.with_suffix('.json').read_text())
    if ANNOTATOR is None:
        ANNOTATOR = antpack.SingleChainAnnotator(chains=['H'], scheme='imgt')
    if shutil.disk_usage(OUT).free < 170 * 1024**3:
        raise RuntimeError('Analysis free-space reserve reached')
    p = pq.ParquetFile(BASE / 'sequences.parquet')
    t = p.read_row_group(rg, columns=['sequence_id', 'sequence_aa', 'framework_aa', 'cdr3_length'])
    started = time.time()
    total = missing = mismatch = 0
    examples = []
    temporary = output.with_suffix('.tmp')
    with pq.ParquetWriter(temporary, SCHEMA, compression='zstd') as writer:
        for b in t.to_batches(max_chunksize=4000):
            ids, seqs, frameworks, c3lengths = [c.to_pylist() for c in b.columns]
            annotations = ANNOTATOR.analyze_seqs(seqs)
            rows = []
            for sid, sequence, framework, c3length, annotation in zip(ids, seqs, frameworks, c3lengths, annotations):
                domain, numbers, lo, hi = ANNOTATOR.trim_alignment(sequence, annotation)
                key = tuple(numbers)
                if key not in MASKS:
                    labels = ANNOTATOR.assign_cdr_labels(numbers, 'H')
                    cdr_indices = [[i for i, label in enumerate(labels) if label == f'cdr{k}'] for k in (1, 2, 3)]
                    fw_indices = [i for i, label in enumerate(labels) if label.startswith('fmwk')]
                    hallmark_indices = [numbers.index(x) if x in numbers else -1 for x in ('42', '49', '50', '52')]
                    MASKS[key] = (cdr_indices, fw_indices, hallmark_indices)
                cdr_indices, fw_indices, hallmark_indices = MASKS[key]
                cdrs = [''.join(domain[i] for i in ix) for ix in cdr_indices]
                hm = ''.join(domain[i] for i in hallmark_indices) if min(hallmark_indices) >= 0 else None
                matches = (domain == sequence and ''.join(domain[i] for i in fw_indices) == framework
                           and len(cdrs[2]) == c3length and annotation[2] == 'H')
                missing += hm is None
                mismatch += not matches
                if not matches and len(examples) < 5:
                    examples.append({'sequence_id': sid.hex(), 'domain_changed': domain != sequence,
                                     'new_cdr3_length': len(cdrs[2]), 'old_cdr3_length': c3length})
                rows.append((sid, hm, *cdrs, matches))
            writer.write_table(pa.Table.from_arrays([pa.array(x, type=f.type) for x, f in zip(zip(*rows), SCHEMA)], schema=SCHEMA))
            total += len(rows)
            if len(MASKS) > 50000:
                MASKS.clear()
    result = {'row_group': rg, 'rows': total, 'missing_hallmark': missing,
              'inventory_mismatches': mismatch, 'seconds': round(time.time() - started, 2), 'examples': examples}
    output.with_suffix('.json').write_text(json.dumps(result, indent=2))
    temporary.replace(output)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    (OUT / 'annotations').mkdir(parents=True, exist_ok=True)
    historical_panel()
    source = pq.ParquetFile(BASE / 'sequences.parquet')
    results = []
    started = time.time()
    with mp.get_context('spawn').Pool(args.workers) as pool:
        for r in pool.imap_unordered(worker, range(source.num_row_groups)):
            results.append(r)
            status = {'finished_parts': len(results), 'total_parts': source.num_row_groups,
                      'rows': sum(v['rows'] for v in results),
                      'inventory_mismatches': sum(v['inventory_mismatches'] for v in results),
                      'elapsed_seconds': round(time.time() - started, 1)}
            (OUT / 'annotation_status.json').write_text(json.dumps(status, indent=2))
            print(time.strftime('%H:%M:%S'), json.dumps(status), flush=True)
    status.update(missing_hallmark=sum(v['missing_hallmark'] for v in results),
                  source_rows=source.metadata.num_rows, schema=str(SCHEMA))
    assert status['rows'] == status['source_rows']
    (OUT / 'annotation_complete.json').write_text(json.dumps(status, indent=2))


if __name__ == '__main__':
    main()
