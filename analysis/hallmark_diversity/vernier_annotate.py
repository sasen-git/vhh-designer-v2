"""Add the designer's existing 17-position vernier signature, without edits to it."""
import json
import multiprocessing as mp
import shutil
import time

import antpack
import pyarrow as pa
import pyarrow.parquet as pq

from annotate import BASE, OUT

POSITIONS = [2, 4, 41, 47, 52, 66, 67, 68, 69, 71, 76, 78, 82, 87, 89, 91, 94]
SCHEMA = pa.schema([('sequence_id', pa.binary()), ('vernier', pa.string())])
A = None
MASKS = {}


def worker(rg):
    global A, MASKS
    output = OUT / 'vernier_annotations' / f'part-{rg:04d}.parquet'
    if output.exists():
        return json.loads(output.with_suffix('.json').read_text())
    if A is None:
        A = antpack.SingleChainAnnotator(chains=['H'], scheme='imgt')
    if shutil.disk_usage(OUT).free < 170 * 1024**3:
        raise RuntimeError('Analysis free-space reserve reached')
    t = pq.ParquetFile(BASE / 'sequences.parquet').read_row_group(rg, columns=['sequence_id', 'sequence_aa'])
    total = missing = 0
    started = time.time()
    temporary = output.with_suffix('.tmp')
    with pq.ParquetWriter(temporary, SCHEMA, compression='zstd') as writer:
        for b in t.to_batches(max_chunksize=4000):
            ids, seqs = [x.to_pylist() for x in b.columns]
            rows = []
            for sid, sequence, annotation in zip(ids, seqs, A.analyze_seqs(seqs)):
                d, nums, _, _ = A.trim_alignment(sequence, annotation)
                key = tuple(nums)
                if key not in MASKS:
                    MASKS[key] = [nums.index(str(x)) if str(x) in nums else -1 for x in POSITIONS]
                indices = MASKS[key]
                vernier = ''.join(d[i] for i in indices) if min(indices) >= 0 else None
                rows.append((sid, vernier))
                missing += vernier is None
            writer.write_table(pa.Table.from_arrays([pa.array(x, type=f.type) for x, f in zip(zip(*rows), SCHEMA)], schema=SCHEMA))
            total += len(rows)
            if len(MASKS) > 50000:
                MASKS.clear()
    result = {'row_group': rg, 'rows': total, 'missing_vernier': missing, 'seconds': round(time.time() - started, 2)}
    output.with_suffix('.json').write_text(json.dumps(result))
    temporary.replace(output)
    return result


def main():
    (OUT / 'vernier_annotations').mkdir(parents=True, exist_ok=True)
    source = pq.ParquetFile(BASE / 'sequences.parquet')
    results = []
    start = time.time()
    with mp.get_context('spawn').Pool(4) as pool:
        for r in pool.imap_unordered(worker, range(source.num_row_groups)):
            results.append(r)
            status = dict(finished_parts=len(results), total_parts=source.num_row_groups,
                          rows=sum(x['rows'] for x in results), missing_vernier=sum(x['missing_vernier'] for x in results),
                          elapsed_seconds=round(time.time() - start, 1), positions=POSITIONS)
            (OUT / 'vernier_status.json').write_text(json.dumps(status, indent=2))
            print(time.strftime('%H:%M:%S'), json.dumps(status), flush=True)
    assert status['rows'] == source.metadata.num_rows
    (OUT / 'vernier_complete.json').write_text(json.dumps(status, indent=2))


if __name__ == '__main__':
    main()
