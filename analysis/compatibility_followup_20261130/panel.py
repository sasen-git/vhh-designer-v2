"""Prepare explicit, untested substitution candidates; never submit assays."""
import json,itertools,hashlib
from pathlib import Path
import pandas as pd,antpack
ROOT=Path(__file__).resolve().parents[2];H=Path(__file__).resolve().parent;R=H/'results';D=ROOT/'data_library/derived/compatibility-followup-20261130'
def main():
    st=pd.read_parquet(D/'structures.parquet').set_index('instance');ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
    rows=[];annotations=[]
    plans=[('5imm','B','1_contact_cycle',{'57':['R','G'],'110':['D','N']},'Nb119 experimental parent; natural-origin provenance not fully re-audited here'),('9ezu','B','optional_engineered_contact_cycle',{'57':['G','R'],'110':['N','D']},'EvolveX engineered parent; related to Nb119; not independent natural evidence'),('5ivn','A','2_disulfide_cycle',{'55':['C','A'],'110':['C','A']},'Observed C55–C110 bond; mutations are untested'),('2p45','B','3_G52_background',{'52':['G','L']},'14-aa parent; G/L compatibility only'),('7on5','A','3_G52_background',{'52':['G','L']},'20-aa parent; G/L compatibility only'),('7np9','C','3_G52_background',{'52':['L','G']},'14-aa parent; G/L compatibility only'),('7utg','A','3_G52_background',{'52':['L','G']},'11-aa parent; G/L compatibility only')]
    for pdb,chain,purpose,states,note in plans:
        k=f'pdb_0000{pdb}-{chain}';v=st.loc[k];seq,labels,_,_=ann.trim_alignment(v.sequence,ann.analyze_seq(v.sequence));assert seq==v.sequence
        idx={p:i for i,p in enumerate(labels)};assert all(seq[idx[p]]==values[0] for p,values in states.items())
        for i,(aa,p)in enumerate(zip(seq,labels)):
            n=int(''.join(filter(str.isdigit,p)));region='CDR1'if 27<=n<=38 else 'CDR2'if 56<=n<=65 else 'CDR3'if 105<=n<=117 else 'FR1'if n<27 else 'FR2'if n<56 else 'FR3'if n<105 else 'FR4'
            annotations.append(dict(parent=k,sequence_index=i+1,IMGT=p,aa=aa,region=region,tetrad=p in ['42','49','50','52'],tested_position=p in states))
        for choices in itertools.product(*states.values()):
            new=list(seq);mut=[]
            for p,aa in zip(states,choices):
                if new[idx[p]]!=aa:mut.append(new[idx[p]]+p+aa);new[idx[p]]=aa
            new=''.join(new);name=pdb.upper()+'_'+chain+'_'+('_'.join(mut)if mut else 'parent')
            assert new[idx['23']]==seq[idx['23']]=='C' and new[idx['104']]==seq[idx['104']]=='C'
            assert len(new)==len(seq) and sum(a!=b for a,b in zip(new,seq))==len(mut)
            status='experimental parent sequence'if not mut else 'proposed untested substitution'
            caveat='One noncanonical cysteine is intentionally unpaired; mechanistic control, not a recommended design.'if purpose=='2_disulfide_cycle' and len(mut)==1 else ''
            rows.append(dict(candidate=name,parent=k,purpose=purpose,mutations_IMGT=';'.join(mut)or'none',sequence=new,length=len(new),cdr3_length=v.cdr3_length,hallmark_parent=v.hallmark,status=status,provenance=note,caution=caveat,sha256=hashlib.sha256(new.encode()).hexdigest()))
    pd.DataFrame(rows).to_csv(R/'candidate_panel.csv',index=False);pd.DataFrame(annotations).to_csv(R/'candidate_parent_annotations.csv',index=False)
    (R/'candidate_panel.fasta').write_text(''.join('>'+r['candidate']+' | '+r['status']+' | IMGT '+r['mutations_IMGT']+'\n'+r['sequence']+'\n'for r in rows))
    print(f'{len(rows)} candidate sequences; {sum(r["status"].startswith("proposed")for r in rows)} untested mutants. No assays submitted.')
if __name__=='__main__':main()
