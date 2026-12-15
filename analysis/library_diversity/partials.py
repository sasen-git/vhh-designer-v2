"""Deduplicate near-complete domains separately; never guess missing residues."""
import json
import duckdb
from build import OUT,reader,q,copy,log
from inventory import ORDER

def main():
    db=duckdb.connect();db.execute("SET memory_limit='3GB';SET threads=2;SET preserve_insertion_order=false")
    db.execute('SET temp_directory='+q(OUT/'partial_spill'))
    parts=reader(sorted((OUT/'normalization').glob('*.parquet')))
    copy(db,'SELECT n.domain sequence_aa,from_hex(sha256(n.domain)) partial_domain_id,bit_or(m.source_mask) source_mask,sum(m.record_count)::BIGINT observation_count,min(first_position)::SMALLINT first_position_min,max(first_position)::SMALLINT first_position_max,min(last_position)::SMALLINT last_position_min,max(last_position)::SMALLINT last_position_max FROM '+parts+' n JOIN read_parquet('+q(OUT/'input_memberships.parquet')+') m USING(input_sequence) WHERE n.near_complete AND NOT n.complete GROUP BY n.domain','near_complete_domains.parquet')
    groups=db.execute('SELECT source_mask,count(*) FROM read_parquet('+q(OUT/'near_complete_domains.parquet')+') GROUP BY source_mask').fetchall()
    matched=db.execute('SELECT count(*) FROM read_parquet('+q(OUT/'near_complete_domains.parquet')+') p JOIN read_parquet('+q(OUT/'sequences.parquet')+') s ON p.partial_domain_id=s.sequence_id').fetchone()[0]
    result={'unique_near_complete_domain_strings':sum(n for mask,n in groups),'exact_strings_also_in_complete_inventory':matched,
        'sources':[{'source':s,'near_complete_domain_strings':sum(n for mask,n in groups if mask&(1<<i))}for i,s in enumerate(ORDER)],
        'note':'These exact partial-domain strings are also deduplicated, but must not be added to the complete VHH total. Missing residues can hide identity with existing full sequences. No prefix/suffix was imputed; partial-to-full biological equivalence has not been resolved.'}
    (OUT/'partials.json').write_text(json.dumps(result,indent=2));log(result)

if __name__=='__main__':main()
