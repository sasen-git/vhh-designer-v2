"""Direct-coordinate follow-up of candidate contacts; not new inferential tests."""
from analyze import ROOT,H,R,AA3,BB,enc,dump
import json,gzip,tarfile,re
import numpy as np,pandas as pd,antpack,gemmi
from scipy.spatial.distance import cdist

def region(p):
    n=int(re.match(r'\d+',p)[0])
    return 'CDR1' if 27<=n<=38 else 'CDR2' if 56<=n<=65 else 'CDR3' if 105<=n<=117 else 'framework'
def main():
    raw={r['instance']:r for r in map(json.loads,open(ROOT/'data_library/derived/cdr3-support-v1/experimental_structures.jsonl'))}
    requested={'pdb_00005lz0':['A','B'],'pdb_00006ey0':['E','F','G','H'],'pdb_00008emz':['B'],'pdb_00005imm':['B']}
    summary=pd.read_csv(ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_summary.csv').set_index('INSTANCE')
    ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');out=[];assets=[];recurrence=[]
    source=ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_structures.tar'
    with tarfile.open(source) as tar:
        for member in tar:
            pdb=Path(member.name).name.replace('_sabdab.cif.gz','')
            if pdb not in requested:continue
            block=gemmi.cif.read_string(gzip.decompress(tar.extractfile(member).read())).sole_block()
            tags=['auth_asym_id','auth_seq_id','pdbx_PDB_ins_code','label_comp_id','label_atom_id','type_symbol','occupancy','Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_model_num']
            atoms={};occup={}
            for v in block.find('_atom_site.',tags):
                v=list(v)
                if v[10]!='1' or v[5] in ['H','D'] or float(v[6])<=0 or v[3] not in AA3:continue
                pos=v[1]+('' if v[2] in ['.','?'] else v[2]);key=(v[0],pos,v[4]);occ=float(v[6])
                if key not in occup or occ>occup[key]:atoms[key]=dict(xyz=np.array(list(map(float,v[7:10]))),aa=AA3[v[3]],resname=v[3]);occup[key]=occ
            for chain in requested[pdb]:
                instance=pdb+'-'+chain;row=summary.loc[instance];seq=row.VH;seq2,labels,_,_=ann.trim_alignment(seq,ann.analyze_seq(seq));assert seq==seq2
                idx={p:i for i,p in enumerate(labels)};own={k:v for k,v in atoms.items() if k[0]==chain and k[1] in idx}
                mismatches=[k for k,v in own.items() if v['aa']!=seq[idx[k[1]]]]
                if mismatches:
                    out.append(dict(instance=instance,status='excluded atom/sequence mismatch',details=str(mismatches)));continue
                partnerchains=set(str(row.antigen_chain).split('|'))-{chain,'nan',''}
                antigen={k:v for k,v in atoms.items() if k[0] in partnerchains}
                neighbors={k:v for k,v in atoms.items() if k[0]!=chain}
                pairs=[('57','110'),('66','112C')] if '5lz0' in pdb or '6ey0' in pdb else [('66','112C'),('66','111B')] if '8emz' in pdb else [('57','110'),('58','110'),('66','110')]
                contacts=[]
                for a,b in pairs:
                    av={k:v for k,v in own.items() if k[1]==a};bv={k:v for k,v in own.items() if k[1]==b}
                    if not av or not bv:
                        out.append(dict(instance=instance,contact=a+'–'+b,status='missing residue coordinates'));continue
                    d,ka,kb=min((float(np.linalg.norm(va['xyz']-vb['xyz'])),ka,kb) for ka,va in av.items() for kb,vb in bv.items())
                    ad=min((float(np.linalg.norm(va['xyz']-vb['xyz'])) for va in av.values() for vb in antigen.values()),default=None)
                    bd=min((float(np.linalg.norm(va['xyz']-vb['xyz'])) for va in bv.values() for vb in antigen.values()),default=None)
                    nd=min((float(np.linalg.norm(va['xyz']-vb['xyz'])) for va in list(av.values())+list(bv.values()) for vb in neighbors.values()),default=None)
                    rec=dict(instance=instance,contact=seq[idx[a]]+a+'–'+seq[idx[b]]+b,site=a,partner=b,site_aa=seq[idx[a]],partner_aa=seq[idx[b]],distance=d,site_atom=ka[2],partner_atom=kb[2],site_antigen_distance=ad,partner_antigen_distance=bd,nearest_other_chain_distance=nd,antigen_present=bool(antigen),status='coordinates verified',resolution=float(row.resolution),cdr3_length=sum(region(p)=='CDR3' for p in labels))
                    if instance in raw:
                        prev=next((e for e in raw[instance]['nonlocal_contact_edges'] if e['other_position']==a and e['cdr3_position']==b),None)
                        if prev:assert abs(prev['distance']-d)<1e-8
                    out.append(rec);contacts.append(dict(**rec,start=own[ka]['xyz'].tolist(),end=own[kb]['xyz'].tolist()))
                if chain not in (['B'] if '5lz0' in pdb else ['F'] if '6ey0' in pdb else ['B']):continue
                residues=[dict(imgt=p,aa=aa,index=i+1,region=region(p),xyz=own[(chain,p,'CA')]['xyz'].tolist() if (chain,p,'CA') in own else None) for i,(p,aa) in enumerate(zip(labels,seq))]
                lines=[]
                for n,((ch,p,at),v) in enumerate(own.items(),1):
                    x,y,z=v['xyz'];lines.append(f'ATOM  {n:5d} {at:>4} {v["resname"]:>3} A{idx[p]+1:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {at[0]:>2}')
                pdbtext='\n'.join(lines)+'\nTER\nEND\n';(R/'structures').mkdir(exist_ok=True);fn=instance.replace('pdb_0000','').upper()+'.pdb';(R/'structures'/fn).write_text(pdbtext)
                highlights=set(p for pair in pairs for p in pair)
                local_atoms=[dict(imgt=k[1],atom=k[2],element=k[2][0],xyz=v['xyz'].tolist()) for k,v in own.items() if k[1] in highlights]
                assets.append(dict(instance=instance,title=instance.replace('pdb_0000','').upper(),sequence=seq,residues=residues,contacts=contacts,local_atoms=local_atoms,pdb_file='structures/'+fn,resolution=float(row.resolution),antigen=str(row.antigen_name) if isinstance(row.antigen_name,str) else 'none',cdr3_length=sum(region(p)=='CDR3' for p in labels)))
    pd.DataFrame(out).to_csv(R/'candidate_geometry.csv',index=False);dump(R/'structure_assets.json',assets)
    # Pair recurrence is descriptive, with both domain and resolved-publication denominators.
    e=pd.read_csv(ROOT/'analysis/compatibility_followup_20261130/results/contact_partner_records.csv')
    cohort=pd.read_csv(R/'cohort_57.csv');e=e[e.site.isin([57,66])&e.instance.isin(cohort.instance)]
    e['directed_atom']='site '+np.where(e.other_atom.isin(BB),'BB','SC')+' / loop '+np.where(e.cdr3_atom.isin(BB),'BB','SC')
    for fields,name in [(['site','other_aa','cdr3_aa'],'pair'),(['site','other_aa','cdr3_aa','directed_atom'],'pair_atom'),(['site','zone'],'zone')]:
        q=e.groupby(fields).agg(domains=('instance','nunique'),publications=('citation','nunique'),edges=('instance','size'),median_distance=('distance','median'),min_length=('length','min'),max_length=('length','max')).reset_index();q.sort_values('publications',ascending=False).to_csv(R/(name+'_recurrence.csv'),index=False)
    pairs=pd.DataFrame(out); print(pairs[['instance','contact','distance','site_antigen_distance','partner_antigen_distance','status']].to_string(index=False))
    # Apo and bound examples must have exactly the same full variable-domain sequence.
    aa={a['title']:a for a in assets};assert aa['5LZ0-B']['sequence']==aa['6EY0-F']['sequence']
    dump(R/'candidate_verification.json',dict(apo_bound_full_sequence_identical=True,original_contact_distances_reproduced=True,examples=len(assets),inspected_crystal_chains=len(out),symmetry_mates_audited=False,experimental_mutants_measured=False))
if __name__=='__main__':
    from pathlib import Path
    main()
