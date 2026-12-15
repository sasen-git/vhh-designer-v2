"""Check nested membership and actual member-to-centre similarity on the audit set."""
import json,os
from pathlib import Path
import numpy as np
from Bio.Align import PairwiseAligner,substitution_matrices
import shared_clustering as sc

def linkdb(source,destination):
    destination.parent.mkdir(parents=True,exist_ok=True)
    for p in source.parent.glob(source.name+'*'):
        suffix=p.name[len(source.name):]
        if suffix and not (suffix in ['.index','.dbtype','_h','_h.index','_h.dbtype','.source']or suffix[1:].isdigit()):continue
        if p.is_file() and not Path(str(destination)+suffix).exists():os.link(p,Path(str(destination)+suffix))

def main():
    original=sc.OUT;sample=original/'shared_prefilter_audit';root=original/'shared_hierarchy_audit'
    root.mkdir(exist_ok=True)
    linkdb(sample/'input',root/'shared_linclust_pref/input')
    linkdb(sample/'0.95-True',root/'clusters_095/shared-clusters')
    try:
        sc.OUT=root;sc.broad_from_fine()
    finally:sc.OUT=original
    def mapping(p):
        rows=[line.split('\t')for line in p.read_text().splitlines()]
        assert len(rows)==len({x[1]for x in rows})
        return {member:rep for rep,member in rows}
    fine=mapping(sample/'0.95-True.tsv');broad=mapping(root/'clusters_09/frameworks_cluster.tsv')
    assert set(fine)==set(broad) and len(fine)==5000
    destination={}
    for member,rep in fine.items():
        destination.setdefault(rep,broad[member]);assert destination[rep]==broad[member]
    lines=(sample/'sample.fasta').read_text().splitlines();seq={lines[i][1:]:lines[i+1]for i in range(0,len(lines),2)}
    # Audit the existence of an alignment meeting the identity/coverage criteria.
    # An unconstrained global BLOSUM optimum can choose a different alignment than
    # MMseqs' composition-adjusted local/block aligner. Maximise identities within
    # explicitly allowed terminal clipping instead of mistaking that for failure.
    aligner=PairwiseAligner();aligner.mode='global';aligner.match_score=1;aligner.mismatch_score=0
    aligner.open_gap_score=-.01;aligner.extend_gap_score=-.001;aligner.end_gap_score=-100
    def gapped_identity(a,b):
        qa=int(len(a)*.02+1e-9);qb=int(len(b)*.02+1e-9);best=0.
        for lefta in range(qa+1):
            for righta in range(qa-lefta+1):
                aa=a[lefta:len(a)-righta]
                for leftb in range(qb+1):
                    for rightb in range(qb-leftb+1):
                        bb=b[leftb:len(b)-rightb];ix=aligner.align(aa,bb)[0].indices
                        both=(ix[0]>=0)&(ix[1]>=0)
                        identity=sum(aa[i]==bb[j]for i,j in ix[:,both].T)/max(len(a),len(b))
                        best=max(best,identity)
                        if best>=.9-1e-9:return best
        return best
    gapped=0;worst=1.
    for member,rep in broad.items():
        a,b=seq[rep],seq[member]
        identity=sum(x==y for x,y in zip(a,b))/max(len(a),len(b))if len(a)==len(b)else 0
        if identity<.9:
            gapped+=1;identity=gapped_identity(a,b)
        assert identity>=.9-1e-9,(member,rep,identity)
        worst=min(worst,identity)
    result={'frameworks':len(fine),'fine_groups':len(set(fine.values())),'broad_groups':len(set(broad.values())),
      'all_fine_groups_preserved':True,'all_members_pass_independent_similarity_check':True,
      'minimum_checked_identity':worst,'members_requiring_gapped_check':gapped,
      'check':'Existence of an alignment with ≥90% identities / longer framework and ≥98% coverage of both. This independently checks identity and coverage, not MMseqs alignment scoring or E-values.'}
    (original/'hierarchy_audit.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))

if __name__=='__main__':main()
