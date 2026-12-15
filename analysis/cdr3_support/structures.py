"""Experimental geometry with full-sequence numbering and explicit missingness."""
import collections,gzip,hashlib,io,json,re,tarfile,time
import antpack,gemmi
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from common import ROOT,HERE,OUT,RESULTS,log

BASE=ROOT/'data_library/raw/sabdab2/2026-11-22'
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M'}
def region(p):
    if 27<=p<=38:return 'CDR1'
    if 56<=p<=65:return 'CDR2'
    if 105<=p<=117:return 'CDR3'
    if 39<=p<=55:return 'FR2'
    return 'framework'

def analyze_case(row,block,ann):
    seq=row['VH'];a=ann.analyze_seq(seq);domain,nums,lo,hi=ann.trim_alignment(seq,a)
    if domain!=seq or a[2]!='H' or a[1]<.8:return None,'numbering_quality'
    bases=[int(re.match(r'\d+',s)[0]) for s in nums];reg=[region(p)for p in bases]
    loops=[''.join(aa for aa,r in zip(seq,reg)if r==f'CDR{k}') for k in [1,2,3]]
    if not all(loops):return None,'empty_loop'
    tags=['auth_asym_id','label_entity_id','label_seq_id','auth_seq_id','pdbx_PDB_ins_code','label_comp_id','label_atom_id','type_symbol','label_alt_id','occupancy','Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_model_num']
    atoms=block.find('_atom_site.',tags);rows=[list(r)for r in atoms if r[0]==str(row['Hchain']) and r[13]=='1' and r[7]not in ['H','D'] and float(r[9])>0]
    if not rows:return None,'chain_not_found'
    entity=rows[0][1];poly={r[0]:re.sub(r'\s+','',gemmi.cif.as_string(r[1])) for r in block.find('_entity_poly.',['entity_id','pdbx_seq_one_letter_code_can'])}
    full=poly.get(entity,'');offset=full.find(seq);mapping='entity_sequence'
    bynum={n:i for i,n in enumerate(nums)};coords={};names={};occupancy={};mismatch=0;mapped=0
    for r in rows:
        if offset>=0 and r[2]not in ['.','?']:idx=int(r[2])-1-offset
        else:
            mapping='validated_author_numbering';label=r[3]+(''if r[4]in['.','?']else r[4]);idx=bynum.get(label,-1)
        if not 0<=idx<len(seq):continue
        observed=AA3.get(r[5],'X')
        if observed!=seq[idx]:mismatch+=1;continue
        mapped+=1;atom=r[6];key=(idx,atom);occ=float(r[9])
        if key not in occupancy or occ>occupancy[key]:
            occupancy[key]=occ;coords[key]=np.array([float(r[10]),float(r[11]),float(r[12])])
    if mismatch:return None,'atom_sequence_mismatch'
    if not mapped:return None,'no_mapped_atoms'
    loopindices={k:[i for i,r in enumerate(reg)if r==k]for k in ['CDR1','CDR2','CDR3']}
    complete={k:all((i,'CA')in coords for i in inds)for k,inds in loopindices.items()}
    cys=[i for i,aa in enumerate(seq)if aa=='C'];sg=[i for i in cys if(i,'SG')in coords];sgcomplete=len(sg)==len(cys)
    candidates=[]
    for i,j in __import__('itertools').combinations(sg,2):
        dist=float(np.linalg.norm(coords[(i,'SG')]-coords[(j,'SG')]))
        if dist<=2.8:candidates.append({'a':nums[i],'b':nums[j],'region_a':reg[i],'region_b':reg[j],'distance':dist})
    bonds=[b for b in candidates if 1.8<=b['distance']<=2.3];usage=collections.Counter(p for b in bonds for p in[b['a'],b['b']]);ambiguous=any(n>1 for n in usage.values())
    canonical=any({b['a'],b['b']}=={'23','104'} for b in bonds)
    extra=[b for b in bonds if {b['a'],b['b']}!={'23','104'}]
    topology=[]
    for b in extra:
        rs=[b['region_a'],b['region_b']]
        if rs.count('CDR3')==2:topology.append('intra-CDR3')
        elif 'CDR3'in rs:
            other=rs[1-rs.index('CDR3')];otherpos=b['b'] if b['region_a']=='CDR3'else b['a'];topology.append(other+'–CDR3'+(' (55)'if otherpos=='55'else''))
        else:topology.append('other')
    result={'instance':row['INSTANCE'],'pdb':row['PDB'],'chain':row['Hchain'],'sequence':seq,'sequence_sha256':hashlib.sha256(seq.encode()).hexdigest(),'species':row['heavy_species'],'resolution':float(row['resolution']),'method':row['method'],'mapping':mapping,'cdr1':loops[0],'cdr2':loops[1],'cdr3':loops[2],'cdr1_length':len(loops[0]),'cdr2_length':len(loops[1]),'cdr3_length':len(loops[2]),'cysteines':len(cys),'all_cys_sg_observed':sgcomplete,'loops_complete':all(complete.values()),'canonical_bond':canonical,'ambiguous_bonds':ambiguous,'n_bonds':len(bonds),'n_extra_bonds':len(extra),'topology':';'.join(topology)if topology else'canonical only','bonds':bonds,'sg_pairs_under2p8':candidates,'hallmark':''.join(seq[bynum[str(p)]]if str(p)in bynum else'-'for p in[42,49,50,52])}
    atom_by_res=collections.defaultdict(list)
    for (i,name),v in coords.items():atom_by_res[i].append(v)
    c3inds=loopindices['CDR3'];centralinds=c3inds[2:-2];position_contacts=[]
    centralatoms=np.array([v for i in centralinds for v in atom_by_res[i]])
    c3atoms=np.array([v for i in c3inds for v in atom_by_res[i]])
    if len(c3atoms):
        for i in range(len(seq)):
            if reg[i]=='CDR3'or not atom_by_res[i]:continue
            dm=cdist(np.array(atom_by_res[i]),c3atoms).min()
            dc=float(cdist(np.array(atom_by_res[i]),centralatoms).min())if len(centralatoms)else None
            position_contacts.append({'position':nums[i],'aa':seq[i],'region':reg[i],'distance':float(dm),'central_distance':dc})
        for group in ['CDR1','CDR2','FR2']:
            inds=[i for i,r in enumerate(reg)if r==group];otheratoms=np.array([v for i in inds for v in atom_by_res[i]])
            for cutoff in [4.,4.5,5.]:
                k=str(cutoff).replace('.','p');support=sum(any(c['position']==nums[i] and c['distance']<=cutoff for c in position_contacts)for i in inds)
                c3contact=sum(cdist(np.array(atom_by_res[i]),otheratoms).min()<=cutoff for i in c3inds if atom_by_res[i])if len(otheratoms) else 0
                result[f'{group}_support_residues_{k}']=int(support);result[f'{group}_cdr3_fraction_{k}']=float(c3contact/len(c3inds))
                central_support=sum(any(c['position']==nums[i]and c['central_distance']is not None and c['central_distance']<=cutoff for c in position_contacts)for i in inds)
                centralcontact=sum(cdist(np.array(atom_by_res[i]),otheratoms).min()<=cutoff for i in centralinds if atom_by_res[i])if len(otheratoms)else 0
                result[f'{group}_central_support_residues_{k}']=int(central_support)if centralinds else None
                result[f'{group}_central_cdr3_fraction_{k}']=float(centralcontact/len(centralinds))if centralinds else None
    # Per-residue support resolves the geometric midpoint separately from the loop stem.
    # Antigen contacts use annotated partner chains, not every nearby crystal neighbour.
    partner_chains=str(row.get('antigen_chain','')).split('|');partner_types=str(row.get('antigen_type','')).split('|')
    antigen_chains={chain for chain,kind in zip(partner_chains,partner_types)if kind in ['PROTEIN','PEPTIDE','DNA','RNA']}if len(partner_chains)==len(partner_types)else set()
    antigen_chains-={str(row['Hchain']),''}
    antigen_atoms=np.array([[float(r[10]),float(r[11]),float(r[12])]for r in atoms if r[0]in antigen_chains and r[13]=='1'and r[7]not in ['H','D']and float(r[9])>0 and r[5]not in ['HOH','DOD']])
    groupatoms={group:np.array([v for i,r in enumerate(reg)if r in groups for v in atom_by_res[i]])for group,groups in {'CDR1':['CDR1'],'CDR2':['CDR2'],'framework':['FR2','framework'],'FR2':['FR2'],'nonCDR3':['CDR1','CDR2','FR2','framework']}.items()}
    residue_support=[]
    for j,i in enumerate(c3inds):
        own=np.array(atom_by_res[i]);q={'index':j,'position':nums[i],'aa':seq[i]}
        for group,other in groupatoms.items():q[group]=float(cdist(own,other).min())if len(own)and len(other)else None
        nonlocal_atoms=np.array([v for jj,ii in enumerate(c3inds)if abs(jj-j)>=4 for v in atom_by_res[ii]])
        q['self_nonlocal']=float(cdist(own,nonlocal_atoms).min())if len(own)and len(nonlocal_atoms)else None
        q['antigen']=float(cdist(own,antigen_atoms).min())if len(own)and len(antigen_atoms)else None
        residue_support.append(q)
    result['cdr3_residue_support']=residue_support
    # Bipartite nonlocal contact graph, retaining amino acids and closest atom names.
    atomnames=collections.defaultdict(list)
    for i,name in coords:atomnames[i].append(name)
    ionnames={'K':{'NZ'},'R':{'NE','NH1','NH2'},'D':{'OD1','OD2'},'E':{'OE1','OE2'}}
    backbone={'N','CA','C','O','OXT'};edges=[];bondsets={frozenset([b['a'],b['b']])for b in bonds}
    for ci,i in enumerate(c3inds):
        ai=atomnames[i];own=np.array(atom_by_res[i])
        if not len(own):continue
        for j in range(len(seq)):
            if reg[j]=='CDR3'or abs(i-j)<4 or not atom_by_res[j]:continue
            aj=atomnames[j];dm=cdist(own,np.array(atom_by_res[j]));ii,jj=np.unravel_index(dm.argmin(),dm.shape);distance=float(dm[ii,jj])
            if distance>5:continue
            a,b=seq[i],seq[j];qa=1 if a in 'KR'else -1 if a in 'DE'else 0;qb=1 if b in 'KR'else -1 if b in 'DE'else 0
            chemistry='opposite charge'if qa*qb==-1 else'like charge'if qa*qb==1 else'histidine involved'if 'H'in[a,b]else'one charged'if qa or qb else'neither charged'
            aa=[k for k,n in enumerate(ai)if n in ionnames.get(a,set())];bb=[k for k,n in enumerate(aj)if n in ionnames.get(b,set())];ionic=float(dm[np.ix_(aa,bb)].min())if aa and bb else None
            flags=[ai[ii]in backbone,aj[jj]in backbone];kind='backbone–backbone'if all(flags)else'sidechain–sidechain'if not any(flags)else'backbone–sidechain'
            edges.append({'cdr3_index':ci,'cdr3_position':nums[i],'cdr3_aa':a,'other_position':nums[j],'other_aa':b,'other_region':reg[j],'distance':distance,'cdr3_atom':ai[ii],'other_atom':aj[jj],'chemistry':chemistry,'charged_atom_distance':ionic,'atom_contact_type':kind,'disulfide':frozenset([nums[i],nums[j]])in bondsets})
    result['nonlocal_contact_edges']=edges
    result['antigen_chain']=row.get('antigen_chain','');result['antigen_name']=row.get('antigen_name','');result['antigen_type']=row.get('antigen_type','');result['antigen_atoms_observed']=int(len(antigen_atoms))
    citations=[list(v)for v in block.find('_citation.',['id','pdbx_database_id_PubMed','pdbx_database_id_DOI'])]
    cite=next((v for v in citations if v[0]=='primary'),citations[0]if citations else None)
    result['citation']=('pmid:'+cite[1]if cite and cite[1]not in ['.','?','']else 'doi:'+cite[2]if cite and cite[2]not in ['.','?','']else row['PDB'])
    result['central_cdr3_length']=len(centralinds)
    result['position_contacts']=position_contacts
    result['ca_trace']=[{'position':nums[i],'aa':seq[i],'region':reg[i],'xyz':coords[(i,'CA')].tolist()}for i in range(len(seq))if(i,'CA')in coords]
    result['cys_sg']=[{'position':nums[i],'xyz':coords[(i,'SG')].tolist()}for i in sg]
    return result,None

def main():
    OUT.mkdir(exist_ok=True);RESULTS.mkdir(exist_ok=True);dest=OUT/'experimental_structures.jsonl'
    if dest.exists()and '--refresh'not in __import__('sys').argv:log('Structure extraction already complete');return
    s=pd.read_csv(BASE/'single_domain_heavy_summary.csv').fillna('');species=s.heavy_species.str.lower();s=s[species.str.contains(r'camel|vicugna|lama',regex=True)&~species.str.contains('lamium')]
    s=s[s.method.isin(['XRAY','ELECTRON_MICROSCOPY']) & (pd.to_numeric(s.resolution,errors='coerce')<=3.0)]
    selected={k:v.to_dict('records') for k,v in s.groupby('PDB')};ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');stats=collections.Counter();records=[]
    with tarfile.open(BASE/'single_domain_heavy_structures.tar')as archive,open(dest.with_suffix('.tmp'),'w')as out:
        for m in archive:
            if not m.name.endswith('.cif.gz'):continue
            pdb=Path(m.name).name.replace('_sabdab.cif.gz','')
            if pdb not in selected:continue
            try:block=gemmi.cif.read_string(gzip.decompress(archive.extractfile(m).read())).sole_block()
            except Exception as e:stats['cif_error']+=len(selected[pdb]);continue
            for row in selected[pdb]:
                stats['attempted']+=1
                try:r,err=analyze_case(row,block,ann)
                except Exception as e:
                    stats['error_'+type(e).__name__]+=1
                    if stats['error_'+type(e).__name__]<3:log(f'{pdb}: {type(e).__name__}: {e}')
                    continue
                if err:stats[err]+=1;continue
                records.append(r);out.write(json.dumps(r)+'\n');stats['accepted']+=1
            if stats['attempted']%100<4:log(dict(stats))
    dest.with_suffix('.tmp').replace(dest)
    audit={'metadata_eligible':len(s),'stats':dict(stats),'unique_sequences':len(set(r['sequence']for r in records)),'source_archive':str(BASE/'single_domain_heavy_structures.tar'),'gemmi':gemmi.__version__,'antpack':antpack.__version__}
    (RESULTS/'structure_audit.json').write_text(json.dumps(audit,indent=2));log(audit)

if __name__=='__main__':
    from pathlib import Path
    main()
