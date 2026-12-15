"""Exhaustive full-inventory exact frameworks, retaining all four boundaries."""
from common import *
import duckdb,pyarrow as pa,pyarrow.parquet as pq,shutil,collections
if shutil.disk_usage(D).free<170*2**30:raise RuntimeError('Preserve 170 GiB reserve')
c=duckdb.connect();c.execute("SET memory_limit='6GB';SET threads=4;SET max_temp_directory_size='24GB';SET preserve_insertion_order=false");c.execute(f"SET temp_directory='{D}/spill'")
base=ROOT/'data_library/derived/crossdb-v1';annotation=ROOT/'data_library/derived/hallmark-v1/annotations/*.parquet';rawfile=D/'concatenated_shared_domains.parquet';out=D/'shared_domains.parquet'
if not rawfile.exists():
    log('Extracting all valid domains in shared concatenated-framework groups')
    c.execute(f"COPY (SELECT s.sequence_id,s.sequence_aa,s.framework_aa,s.framework_id original_framework_id,s.source_mask,a.hallmark,a.cdr1,a.cdr2,a.cdr3 FROM read_parquet('{base}/sequences.parquet')s JOIN read_parquet('{base}/frameworks.parquet')f USING(framework_id) JOIN read_parquet('{annotation}')a USING(sequence_id) WHERE f.unique_sequences>1 AND a.numbering_matches_inventory AND length(a.cdr1)>0 AND length(a.cdr2)>0 AND length(a.cdr3)>0) TO '{rawfile}' (FORMAT PARQUET,COMPRESSION ZSTD)")
audit=collections.Counter();writer=None
if not out.exists():
    for batch in pq.ParquetFile(rawfile).iter_batches(batch_size=100000):
        records=batch.to_pylist();kept=[]
        for r in records:
            audit['attempted']+=1;key=split_framework(r['sequence_aa'],r['cdr1'],r['cdr2'],r['cdr3'],r.pop('framework_aa'))
            if key is None:audit['ambiguous_or_missing_segmentation']+=1;continue
            r['framework_key']=key;r['framework_id']=bytes.fromhex(fw_id(key));r['cdr3_length']=len(r['cdr3']);r['cdr3_charge']=charge(r['cdr3']);r['cdr3_cys']=r['cdr3'].count('C');r['cdr3_aromatic']=sum(r['cdr3'].count(a)for a in 'FYW');r['cdr3_proline']=r['cdr3'].count('P');r['cdr3_glycine']=r['cdr3'].count('G');kept.append(r);audit['segmented']+=1
        table=pa.Table.from_pylist(kept)
        if writer is None:writer=pq.ParquetWriter(out,table.schema,compression='zstd')
        writer.write_table(table)
        if audit['attempted']%1000000==0:log(dict(audit))
    writer.close();(R/'segmentation_audit.json').write_text(json.dumps(audit,indent=2))
c.execute(f"CREATE VIEW domains AS SELECT * FROM read_parquet('{out}')")
fw=D/'framework_catalogue.parquet'
c.execute(f"COPY (SELECT framework_id,any_value(framework_key)framework_key,count(*)n_domains,count(DISTINCT cdr1)n_cdr1,count(DISTINCT cdr2)n_cdr2,count(DISTINCT cdr3)n_cdr3,min(cdr3_length)min_cdr3,max(cdr3_length)max_cdr3,bit_or(source_mask)source_mask FROM domains GROUP BY framework_id) TO '{fw}' (FORMAT PARQUET,COMPRESSION ZSTD)")
for fixed in ['cdr2','cdr1','both']:
    cols='cdr1,cdr2'if fixed=='both'else fixed;columns=cols.split(',');select=', '.join(columns)
    file=D/('bins_'+fixed+'.parquet')
    log('Aggregating exact bins: '+fixed)
    c.execute(f"COPY (SELECT framework_id,{select},count(*)n_domains,count(DISTINCT cdr1)n_cdr1,count(DISTINCT cdr2)n_cdr2,count(DISTINCT cdr3)n_cdr3,min(cdr3_length)min_cdr3,max(cdr3_length)max_cdr3,avg(cdr3_length)mean_length,stddev_pop(cdr3_length)sd_length,avg(cdr3_charge)mean_charge,stddev_pop(cdr3_charge)sd_charge,avg((cdr3_cys>0)::INTEGER)cys_frequency,bit_or(source_mask)source_mask FROM domains GROUP BY framework_id,{select}) TO '{file}' (FORMAT PARQUET,COMPRESSION ZSTD)")
summary={}
for label,file in [('framework',fw)]+[(x,D/('bins_'+x+'.parquet'))for x in ['cdr2','cdr1','both']]:
    summary[label]=c.execute(f"SELECT count(*)all_groups,count(*)FILTER(WHERE n_domains>1)repeated_groups,sum(n_domains)FILTER(WHERE n_domains>1)domains_in_repeated_groups,max(n_domains)largest_group,count(*)FILTER(WHERE n_domains>1 AND min_cdr3!=max_cdr3)repeated_groups_varying_length FROM read_parquet('{file}')").df().iloc[0].to_dict()
    c.execute(f"SELECT * EXCLUDE(framework_id),hex(framework_id)framework_id FROM read_parquet('{file}') WHERE n_domains>1 ORDER BY n_domains DESC LIMIT 100").df().to_csv(R/('largest_'+label+'_bins.csv'),index=False)
summary['inventory_domains']=38509428;summary['verified_nonempty_annotations']=38502148
(R/'catalogue_summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:int(x)))
log(summary)
