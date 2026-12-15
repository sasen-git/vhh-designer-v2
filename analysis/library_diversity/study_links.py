"""Audit original-project linkage separately from database co-occurrence."""
import json
from build import OUT,connect,q,log

def main():
    path=OUT/'study_link_coverage.json';db=connect()
    studies='read_parquet('+q(OUT/'sequence_studies.parquet')+')'
    sequences='read_parquet('+q(OUT/'sequences.parquet')+')'
    if path.exists():result=json.loads(path.read_text())
    else:
        rows=db.execute('SELECT projects,count(*) FROM (SELECT sequence_id,count(*) projects FROM '+studies+' GROUP BY sequence_id) GROUP BY projects ORDER BY projects').fetchall()
        n=sum(r[1]for r in rows);total=json.loads((OUT/'inventory.json').read_text())['unique_complete_domains']
        pairs=db.execute('SELECT projects,bit_count(s.source_mask)>1 shared_databases,count(*) FROM (SELECT sequence_id,list(study ORDER BY study) projects FROM '+studies+' GROUP BY sequence_id HAVING count(*)>1) p JOIN '+sequences+' s USING(sequence_id) GROUP BY projects,shared_databases').fetchall()
        result={'unique_complete_sequences_with_ngs_project':n,'sequence_project_links':sum(k*v for k,v in rows),
          'project_groups':db.execute('SELECT count(DISTINCT study) FROM '+studies).fetchone()[0],
          'unique_complete_sequences_without_ngs_project':total-n,'fraction_with_ngs_project':n/total,
          'project_count_histogram':[{'projects':k,'unique_complete_sequences':v}for k,v in rows],
          'unique_complete_sequences_in_multiple_projects':sum(v for k,v in rows if k>1),
          'multi_project_pairs':[{'projects':p,'shared_databases':shared,'unique_sequences':n}for p,shared,n in pairs],
          'sequences_shared_across_databases_and_projects':sum(n for p,shared,n in pairs if shared)}
    result['project_sequence_counts']=[{'study':study,'unique_complete_sequences':n}for study,n in db.execute('SELECT study,count(*) FROM '+studies+' GROUP BY study ORDER BY count(*) DESC').fetchall()]
    assert sum(r['unique_complete_sequences']for r in result['project_sequence_counts'])==result['sequence_project_links']
    path.write_text(json.dumps(result,indent=2));db.close();log('Original-project linkage checked',result['project_sequence_counts'])

if __name__=='__main__':main()
