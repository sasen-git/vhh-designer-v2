"""Exact sequence entities, observation links, and order-independent contribution."""
import hashlib,json,time
from pathlib import Path
import duckdb,pyarrow.parquet as pq
from build import OUT,LIB,PROJECT,connect,copy,reader,q,log

ORDER=['OAS-nano','INDI2','Legacy library','ASD','ANDD','NanoLAS2','PLAbDab-nano','TNP',
       'SAbDab2','AVIDbase','NAStructuralDB','CoV-AbDab','NanoSaurus','NanoMelt','NbThermo',
       'Thera-SAbDab','NCBI Protein','NCBI Nucleotide','UniProt']

def observation_view(db):
    paths=[OUT/(x+'_observations.parquet')for x in ['oas','indi_ngs','legacy','curated']]
    db.execute("CREATE OR REPLACE VIEW observations AS SELECT *, CASE WHEN normalization='AntPack_0.3.8.6.3_imgt' THEN domain ELSE original_sequence END input_sequence FROM "+reader(paths))

def setup(db):
    observation_view(db)
    parts=sorted((OUT/'normalization').glob('*.parquet'))
    expected=set(p.name.split('=')[1]for p in (OUT/'normalization_inputs').glob('shard=*'))
    assert {p.stem.split('-')[1]for p in parts}==expected,'Numbering incomplete'
    for p in parts:
        shard=OUT/'normalization_inputs'/('shard='+p.stem.split('-')[1])
        assert pq.ParquetFile(p).metadata.num_rows==sum(pq.ParquetFile(x).metadata.num_rows for x in shard.glob('*.parquet'))
    db.execute('CREATE OR REPLACE VIEW numbered AS SELECT * FROM '+reader(parts))

def prepare_links(db):
    source_case='CASE source '+ ' '.join('WHEN '+q(s)+' THEN '+str(i)for i,s in enumerate(ORDER))+' END'
    copy(db,f"SELECT source, {source_case}::SMALLINT source_index, from_hex(sha256(input_sequence)) input_id,file_id,record_row,member,study,run,eligible provider_screen,normalization,scope,native_pointer_json,domain_start,domain_end FROM observations",'observation_links.parquet')
    copy(db,f"SELECT input_sequence, bit_or(((1::BIGINT)<<({source_case}))::UINTEGER)::UINTEGER source_mask, count(*) record_count FROM observations GROUP BY input_sequence",'input_memberships.parquet')

def main():
    db=connect();setup(db)
    source_case='CASE source '+ ' '.join('WHEN '+q(s)+' THEN '+str(i)for i,s in enumerate(ORDER))+' END'
    (OUT/'sources.json').write_text(json.dumps([{'source':s,'index':i,'bit':1<<i}for i,s in enumerate(ORDER)],indent=2))
    # SHA256 is an identifier; exact equality of complete strings defines identity.
    copy(db,"SELECT from_hex(sha256(input_sequence)) input_id, input_sequence, CASE WHEN complete THEN from_hex(sha256(domain)) END sequence_id, complete, near_complete, quality_identity, warning, first_position,last_position FROM numbered",'input_domain_map.parquet')
    prepare_links(db)
    copy(db,"SELECT n.domain sequence_aa,from_hex(sha256(n.domain)) sequence_id, min(n.framework) framework_aa, from_hex(sha256(min(n.framework))) framework_id, min(n.cdr3_length)::SMALLINT cdr3_length,bit_or(m.source_mask) source_mask,sum(m.record_count)::BIGINT observation_count,(min(n.framework)!=max(n.framework) OR min(n.cdr3_length)!=max(n.cdr3_length)) annotation_conflict FROM numbered n JOIN read_parquet("+q(OUT/'input_memberships.parquet')+") m USING(input_sequence) WHERE n.complete GROUP BY n.domain",'sequences.parquet')
    conflicts=db.execute('SELECT sequence_aa FROM read_parquet('+q(OUT/'sequences.parquet')+') WHERE annotation_conflict').fetchall()
    if conflicts and not (OUT/'annotation_conflicts_resolved.json').exists():
        import antpack,pyarrow as pa
        A=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');fixes=[]
        for (seq,)in conflicts:
            a=A.analyze_seq(seq);d,nums,lo,hi=A.trim_alignment(seq,a)
            assert d==seq and '1'in nums and '128'in nums,'Canonical boundary conflict needs review'
            labels=A.assign_cdr_labels(nums,'H');fw=''.join(aa for aa,l in zip(d,labels)if l.startswith('fmwk'))
            fixes.append({'sequence_aa':seq,'resolved_framework':fw,'resolved_cdr3_length':sum(l=='cdr3'for l in labels)})
        db.register('framework_fixes',pa.Table.from_pylist(fixes))
        copy(db,'SELECT s.* EXCLUDE(framework_aa,framework_id,cdr3_length),coalesce(f.resolved_framework,s.framework_aa) framework_aa,from_hex(sha256(coalesce(f.resolved_framework,s.framework_aa))) framework_id,coalesce(f.resolved_cdr3_length,s.cdr3_length)::SMALLINT cdr3_length FROM read_parquet('+q(OUT/'sequences.parquet')+') s LEFT JOIN framework_fixes f USING(sequence_aa)','sequences_resolved.parquet')
        (OUT/'sequences_resolved.parquet').replace(OUT/'sequences.parquet')
        (OUT/'annotation_conflicts_resolved.json').write_text(json.dumps({'resolved':len(fixes),'method':'Renumber the exact trimmed canonical domain; assert stable complete boundaries.'},indent=2))
    copy(db,"SELECT framework_aa,framework_id,count(*) unique_sequences,bit_or(source_mask) source_mask FROM read_parquet("+q(OUT/'sequences.parquet')+") GROUP BY framework_aa,framework_id",'frameworks.parquet')
    # Use original project accessions to collapse database mirrors. Literature
    # assay references remain in observation_links; they are not extra NGS studies.
    copy(db,"SELECT DISTINCT n.sequence_id,l.study FROM read_parquet("+q(OUT/'observation_links.parquet')+") l JOIN read_parquet("+q(OUT/'input_domain_map.parquet')+") n USING(input_id) WHERE n.complete AND l.source IN ('OAS-nano','INDI2','Legacy library') AND (regexp_full_match(l.study,'PRJ[A-Z]+[0-9]+') OR l.study='https://doi.org/10.5281/zenodo.18679417')",'sequence_studies.parquet')
    entities=reader([OUT/'sequences.parquet'])
    groups=db.execute('SELECT source_mask,count(*) n FROM '+entities+' GROUP BY source_mask').fetchall()
    legacy_bit=1<<ORDER.index('Legacy library')
    totals={s:{'source':s,'unique_sequences':0,'exclusive_sequences':0,'additional_to_oas':0,'additional_to_legacy':0,'fair_share':0.0,'added_in_display_order':0}for s in ORDER}
    combinations=[]
    for mask,n in groups:
        members=[i for i in range(len(ORDER))if mask&(1<<i)]
        assert members
        combinations.append({'mask':mask,'count':n,'sources':[ORDER[i]for i in members]})
        for i in members:
            x=totals[ORDER[i]];x['unique_sequences']+=n;x['fair_share']+=n/len(members)
            x['exclusive_sequences']+=n if len(members)==1 else 0
            x['additional_to_oas']+=n if not mask&1 else 0
            x['additional_to_legacy']+=n if not mask&legacy_bit else 0
            x['added_in_display_order']+=n if i==min(members)else 0
    pairs=[]
    for i,a in enumerate(ORDER):
        for j,b in enumerate(ORDER):
            overlap=sum(n for mask,n in groups if mask&(1<<i)and mask&(1<<j))
            union=totals[a]['unique_sequences']+totals[b]['unique_sequences']-overlap
            pairs.append({'a':a,'b':b,'shared':overlap,'jaccard':overlap/union if union else 0,'fraction_of_a':overlap/totals[a]['unique_sequences']if totals[a]['unique_sequences']else 0})
    checks=db.execute('SELECT count(*),count(distinct sequence_id),sum(annotation_conflict),sum(observation_count),count(distinct framework_id) FROM '+entities).fetchone()
    assert checks[0]==checks[1], 'Sequence hash collision / grouping failure'
    total=checks[0]
    assert sum(x['added_in_display_order']for x in totals.values())==total
    assert abs(sum(x['fair_share']for x in totals.values())-total)<0.1
    status=db.execute('SELECT complete,near_complete,count(*) FROM numbered GROUP BY 1,2').fetchall()
    stats={'created_at':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'unique_complete_domains':total,
        'legacy_unique_complete_domains':totals['Legacy library']['unique_sequences'],
        'added_beyond_legacy_domains':total-totals['Legacy library']['unique_sequences'],
        'shared_across_databases':sum(n for mask,n in groups if mask.bit_count()>1),
        'raw_observations':db.execute('SELECT count(*) FROM observations').fetchone()[0],
        'unique_input_strings':db.execute('SELECT count(*) FROM numbered').fetchone()[0],
        'accepted_observations':checks[3],'exact_frameworks':checks[4],'framework_annotation_conflicts':checks[2],
        'sources':list(totals.values()),'combinations':sorted(combinations,key=lambda x:-x['count']),
        'pairs':pairs,'normalization_status':[dict(complete=a,near_complete=b,count=n)for a,b,n in status],
        'methods':{'identity':'Exact amino-acid identity of a uniformly numbered complete IMGT 1–128 domain; insertions retained.',
          'qualification':'Source VHH/single-domain candidates; standard 20 AA, length 90–170, AntPack heavy-chain consensus identity ≥0.80, framework length 80–105, numbered anchors 23/41/104/118. Complete means positions 1 and 128 present. Does not prove folding, binding or natural origin.',
          'fair_share':'Each sequence shared by k databases contributes 1/k to each. An order-independent average marginal contribution, not independent biological evidence.'}}
    (OUT/'inventory.json').write_text(json.dumps(stats,indent=2));log('Inventory',total,'complete domains;',checks[4],'exact frameworks')
    # Compact local query catalog, independent of the acquisition catalog writer.
    for name in ['sequences','frameworks','input_domain_map','observation_links','sequence_studies']:
        db.execute('CREATE OR REPLACE VIEW '+name+' AS SELECT * FROM read_parquet('+q(OUT/(name+'.parquet'))+')')
    snap=json.loads((OUT/'input_snapshot.json').read_text())if (OUT/'input_snapshot.json').exists()else None
    if snap:
        native_paths=[LIB/t['path']for name,t in snap['curated']['tables'].items()if name!='measured_assays']
        db.execute('CREATE OR REPLACE VIEW native_curated_records AS SELECT source,source_file_id,source_member,source_row,record_json FROM '+reader(native_paths))
        agab=next(v['paths']for k,v in snap['indi'].items()if k.endswith('/agab/agab'))
        db.execute('CREATE OR REPLACE VIEW indi_native_assays AS SELECT * FROM '+reader(agab))
    db.close()

if __name__=='__main__':main()
