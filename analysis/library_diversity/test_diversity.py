import json,sys
from pathlib import Path
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
sys.path.insert(0,str(Path(__file__).parent))
from families import incidence_summary
from curated import domains,choose
import normalize

SEQ='QVQLVESGGGLVQAGGSLRLTCTASGSIFSTNAMGWHRQAPGKQRELVAAITSGGSTNYADSVKGRLNTTRDNGKTTVHLQMNSLKPEDTAVYYCNAAASSSAAEYDYWGQGTQVTLSS'

def test_same_domain_with_tags_and_missing_end_are_distinguished(tmp_path,monkeypatch):
    monkeypatch.setattr(normalize,'OUT',tmp_path)
    shard=tmp_path/'shard=0';shard.mkdir();(tmp_path/'normalization').mkdir()
    inputs=[SEQ,'GGG'+SEQ+'HHHHHH',SEQ[:-4],SEQ.replace('NAAASSSAAEYDY','NAAASSSGGGGAAEYDY')]
    pq.write_table(pa.table({'input_sequence':inputs}),shard/'a.parquet')
    normalize.worker(shard)
    rows=pq.read_table(tmp_path/'normalization/part-0.parquet').to_pylist()
    assert rows[0]['complete']and rows[1]['complete']
    assert rows[0]['domain']==rows[1]['domain']==SEQ
    assert not rows[2]['complete']
    assert rows[3]['cdr3_length']==rows[0]['cdr3_length']+4
    assert rows[3]['domain']!=SEQ and rows[3]['framework']==rows[0]['framework']

def test_aho_alignment_gaps_are_removed_only_in_declared_alignment():
    j={'Sequence':{'Raw':{'value':None},'Aho':{'value':SEQ[:10]+'---'+SEQ[10:]}}}
    seq,ok,_,_=choose('nbthermo_repository',j,{'sequence_aa':None})
    assert ok and seq==SEQ
    assert domains(SEQ[:10]+'---'+SEQ[10:])==()

def test_construct_domain_offsets_preserve_the_original_sequence_context():
    construct='GGG'+SEQ+'GGGGSGGGGS'+SEQ+'HHHHHH'
    found=domains(construct)
    assert len(found)==2 and all(d[0]==SEQ and d[3]for d in found)
    assert all(construct[d[4]:d[5]]==d[0]for d in found)
    assert found[0][5]<=found[1][4]

def test_incidence_counts_and_order_band_endpoints():
    # A in both studies, B only first, C only second: 3 observed, Q1=2,Q2=1.
    r=incidence_summary(np.array([[1,1],[1,0],[0,1]]),['first','second'])
    assert r['observed_groups']==3 and r['one_project_groups']==2 and r['two_project_groups']==1
    assert r['chao2_unseen']==1 and r['observed_share_of_chao2']==.75
    assert [x['expected']for x in r['rarefaction']]==[2.,3.]
    assert r['rarefaction'][-1]['p10']==r['rarefaction'][-1]['p90']==3
    assert r['global_vhh_space_coverage']is None

def test_weighted_overlap_patterns_preserve_richness_and_project_counts():
    from families import incidence_patterns,incidence_sql
    import duckdb
    r=incidence_patterns([1,2,3],[100,100,50],['a','b'])
    assert r['observed_groups']==250 and r['chao2_unseen']==200
    assert [x['expected']for x in r['rarefaction']]==[150.,250.]
    assert all(x['groups']==150 and x['shared_groups']==50 for x in r['project_overlap'])
    db=duckdb.connect()
    sql="SELECT * FROM (VALUES ('x','a',3),('x','b',4),('y','a',2),('z','b',5)) t(cluster_id,study,unique_sequences)"
    s=incidence_sql(db,sql,['a','b'],3);db.close()
    assert s['observed_groups']==2 and s['one_project_groups']==1 and s['two_project_groups']==1
    assert [x['groups']for x in s['project_overlap']]==[1,2]

def test_zero_doubletons_and_empty_coverage_do_not_divide_by_zero():
    r=incidence_summary(np.eye(3,dtype=bool),['a','b','c'])
    assert r['chao2_unseen']==2
    e=incidence_summary(np.zeros((0,3),dtype=bool),['a','b','c'])
    assert e['observed_share_of_chao2']is None
    one=incidence_summary(np.ones((4,1),dtype=bool),['a'])
    assert one['chao2_total']is None and one['incidence_sample_coverage']is None

def test_related_projects_do_not_duplicate_sequences_in_support_threshold(tmp_path):
    from families import deduplicated_programme_counts,RELATED_PROJECTS
    import duckdb
    c=b'cluster';f=b'framework'
    fixtures={
        'counts':{'cluster_id':[c,c,c],'study':RELATED_PROJECTS+['independent'],'unique_sequences':[2,2,1]},
        'membership':{'cluster_id':[c],'framework_id':[f]},
        'sequences':{'sequence_id':[b'a',b'b',b'c'],'framework_id':[f,f,f]},
        'studies':{'sequence_id':[b'a',b'b',b'a',b'b',b'c'],'study':[RELATED_PROJECTS[0]]*2+[RELATED_PROJECTS[1]]*2+['independent']}}
    for name,data in fixtures.items():pq.write_table(pa.table(data),tmp_path/(name+'.parquet'))
    db=duckdb.connect()
    rows=deduplicated_programme_counts(db,*[tmp_path/(x+'.parquet')for x in ['counts','membership','sequences','studies']]);db.close()
    result={study:n for _,study,n in rows}
    assert result['Wang/Zhang programme (two accessions combined)']==2 # not 4; fails ≥3 support
    assert result['independent']==1

def test_vnar_and_conventional_antibodies_are_not_vhh_candidates():
    assert not choose('plabdab_nano',{'type':'VNAR'},{'sequence_aa':SEQ})[1]
    assert not choose('andd',{'Ab_or_Nano':'Antibody'},{'sequence_aa':SEQ})[1]

def test_assay_context_does_not_replace_native_sequence_record():
    from assays import measurement_sequence
    row={'source':'nbthermo_repository','source_record_id':'00001','sequence_aa':None,'context_json':'{"notes":null}'}
    native={'Sequence':{'Raw':{'value':None},'Aho':{'value':SEQ[:10]+'---'+SEQ[10:]}}}
    assert measurement_sequence(row,{'00001':native})==SEQ

def test_end_to_end_exact_inventory_preserves_provenance_and_study_overlap(tmp_path,monkeypatch):
    import build,inventory,duckdb
    from curated import SCHEMA
    for module in [build,inventory,normalize]:monkeypatch.setattr(module,'OUT',tmp_path)
    altered=SEQ[:14]+'P'+SEQ[15:]
    inputs=[SEQ,'GGG'+SEQ+'HHHHHH',altered,SEQ.replace('A','X',1)]
    shard=tmp_path/'normalization_inputs/shard=0';shard.mkdir(parents=True);(tmp_path/'normalization').mkdir()
    pq.write_table(pa.table({'input_sequence':inputs}),shard/'a.parquet');normalize.worker(shard)
    for stem,source,seqs in [('oas','OAS-nano',[inputs[0],inputs[3]]),('indi_ngs','INDI2',[inputs[1]]),('legacy','Legacy library',[inputs[2]]),('curated','NbThermo',[inputs[0]])]:
        rows=[]
        for i,seq in enumerate(seqs):
            row={field.name:None for field in SCHEMA}
            row.update(source=source,file_id=source+':file',record_row=i,member='native-'+str(i),study='PRJNA1',run='SRR1',
                original_sequence=seq,domain=seq,framework='',eligible=True,normalization='native_test',scope='source_labelled_vhh',native_pointer_json='{}')
            rows.append(row)
        pq.write_table(pa.Table.from_pylist(rows,schema=SCHEMA),tmp_path/(stem+'_observations.parquet'))
    inventory.main()
    result=json.loads((tmp_path/'inventory.json').read_text())
    assert result['unique_complete_domains']==2
    assert result['raw_observations']==5 and result['accepted_observations']==4
    assert result['legacy_unique_complete_domains']==1 and result['added_beyond_legacy_domains']==1
    assert sum(r['additional_to_legacy']for r in result['sources'])==3 # overlaps: not an additive column
    assert sum(r['added_in_display_order']for r in result['sources'])==2
    assert abs(sum(r['fair_share']for r in result['sources'])-2)<1e-9
    d=duckdb.connect()
    assert d.execute('select count(*) from read_parquet(?)',[str(tmp_path/'observation_links.parquet')]).fetchone()[0]==5
    # Repositories mirroring the same project contribute a single study link.
    assert d.execute('select count(*) from read_parquet(?)',[str(tmp_path/'sequence_studies.parquet')]).fetchone()[0]==2
    assert d.execute('select count(distinct file_id) from read_parquet(?)',[str(tmp_path/'observation_links.parquet')]).fetchone()[0]==4
    d.close()
    # The exact-framework endpoint must remain separate from complete-domain
    # identity and retain source overlap without invoking alignment software.
    import families
    monkeypatch.setattr(families,'OUT',tmp_path);monkeypatch.setattr(families,'THRESHOLDS',[1.0])
    monkeypatch.setattr(families.subprocess,'check_output',lambda *args,**kwargs:'test-version')
    families.main()
    t=json.loads((tmp_path/'families.json').read_text())['thresholds'][0]
    assert t['groups']==2 and t['multi_database_groups']==1
    assert t['singleton_groups']==2 and t['groups_with_10_sequences']==0
    assert sum(r['sequences']for r in t['group_size_bins'])==2
    assert t['coverage_by_minimum_sequences_per_project']['1']['observed_share_of_chao2']is None
