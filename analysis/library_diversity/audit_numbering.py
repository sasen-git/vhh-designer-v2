"""Audit idempotence and uniform domain boundary behavior on a fixed sample."""
import json
import antpack,duckdb
from build import OUT,q,reader,log

def main():
    parts=sorted((OUT/'normalization').glob('*.parquet'))
    c=duckdb.connect();c.execute("SET threads=1;SET memory_limit='1GB'")
    inventory=OUT/'sequences.parquet'
    if inventory.exists():
        rows=c.execute('SELECT sequence_aa,sequence_aa,framework_aa,NULL FROM read_parquet('+q(inventory)+') WHERE hash(sequence_id)%5000=17 LIMIT 10000').fetchall()
        population='Final exact-deduplicated complete inventory'
    else:
        rows=c.execute('SELECT input_sequence,domain,framework,quality_identity FROM '+reader(parts)+" WHERE complete AND hash(input_sequence)%10000=17 LIMIT 10000").fetchall()
        population='Completed normalization shards at audit time'
    A=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');differences=[]
    for original,domain,fw,score in rows:
        a=A.analyze_seq(domain);trimmed,nums,lo,hi=A.trim_alignment(domain,a)
        labels=A.assign_cdr_labels(nums,'H');new_fw=''.join(aa for aa,l in zip(trimmed,labels)if l.startswith('fmwk'))
        if trimmed!=domain or new_fw!=fw or '1'not in nums or '128'not in nums:
            differences.append({'input':original,'domain':domain,'new_domain':trimmed,'framework_changed':new_fw!=fw,'score':a[1]})
    result={'number_of_finished_parts':len(parts),'sampling_population':population,'sample_size':len(rows),'differences':len(differences),'examples':differences[:10]}
    (OUT/'numbering_audit.json').write_text(json.dumps(result,indent=2));log(result)

if __name__=='__main__':main()
