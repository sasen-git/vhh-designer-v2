"""Prepare a four-sequence experiment locally; no external submissions."""
import json,gzip,tarfile,hashlib,html,math
from pathlib import Path
import numpy as np,pandas as pd,antpack,gemmi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2];H=Path(__file__).resolve().parent;R=H/'results';R.mkdir(exist_ok=True)
def main():
    old=pd.read_csv(ROOT/'analysis/compatibility_followup_20261130/results/candidate_panel.csv');panel=old[old.purpose.eq('1_contact_cycle')].copy();assert len(panel)==4
    rank={'5IMM_B_parent':0,'5IMM_B_R57G':1,'5IMM_B_D110N':2,'5IMM_B_R57G_D110N':3};panel['rank']=panel.candidate.map(rank);panel=panel.sort_values('rank').drop(columns='rank');panel['R57G']=[0,1,0,1];panel['D110N']=[0,0,1,1]
    ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');original=panel.iloc[0].sequence;aa,labels,_,_=ann.trim_alignment(original,ann.analyze_seq(original));assert aa==original
    index={p:i for i,p in enumerate(labels)};checks=[]
    for r in panel.itertuples():
        observed=[a+p+b for a,p,b in zip(original,labels,r.sequence)if a!=b];assert (';'.join(observed)or'none')==r.mutations_IMGT
        assert len(r.sequence)==125 and r.sequence[index['23']]==r.sequence[index['104']]=='C'and r.sequence.count('C')==2
        assert r.sequence[index['57']]==('G'if r.R57G else'R')and r.sequence[index['110']]==('N'if r.D110N else'D')
        assert hashlib.sha256(r.sequence.encode()).hexdigest()==r.sha256
        checks.append(dict(candidate=r.candidate,sequence_verified=True,IMGT57=r.sequence[index['57']],sequence_index57=index['57']+1,IMGT110=r.sequence[index['110']],sequence_index110=index['110']+1,length=125,cdr3_length=18,canonical_Cys_preserved=True))
    panel.to_csv(R/'four_variant_panel.csv',index=False);pd.DataFrame(checks).to_csv(R/'sequence_validation.csv',index=False)
    (R/'four_variant_panel.fasta').write_text(''.join('>'+r.candidate+' | IMGT '+r.mutations_IMGT+'\n'+r.sequence+'\n'for r in panel.itertuples()))
    pd.DataFrame([dict(sequence_index=i+1,IMGT=p,aa=a,region='CDR1'if 27<=int(''.join(filter(str.isdigit,p)))<=38 else 'CDR2'if 56<=int(''.join(filter(str.isdigit,p)))<=65 else 'CDR3'if 105<=int(''.join(filter(str.isdigit,p)))<=117 else'framework',tested=p in ['57','110'])for i,(p,a)in enumerate(zip(labels,original))]).to_csv(R/'parent_numbering.csv',index=False)
    # Atomic contacts in four crystal forms, all from the same study/parent.
    raw={v['instance']:v for v in map(json.loads,open(ROOT/'data_library/derived/cdr3-support-v1/experimental_structures.jsonl'))}
    members={f'pdb_00005im{x}':('human'if x in'kl'else'mouse')for x in 'klmo'};atom_checks=[];edges=[];counts={};source=ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_structures.tar'
    aa3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
    with tarfile.open(source)as archive:
        for m in archive:
            pdb=Path(m.name).name.replace('_sabdab.cif.gz','')
            if pdb not in members:continue
            rawbytes=archive.extractfile(m).read();block=gemmi.cif.read_string(gzip.decompress(rawbytes)).sole_block();(R/(pdb+'.cif.gz')).write_bytes(rawbytes)
            rec=raw[pdb+'-B'];assert rec['sequence']==original
            names=['auth_asym_id','auth_seq_id','pdbx_PDB_ins_code','label_comp_id','label_atom_id','type_symbol','label_alt_id','occupancy','Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_model_num'];atoms={};occ={}
            for v in block.find('_atom_site.',names):
                v=list(v)
                if v[11]!='1'or v[5]in['H','D']or float(v[7])<=0 or v[3]not in aa3:continue
                pos=v[1]+(''if v[2]in['.','?']else v[2]);key=(v[0],pos,v[4]);o=float(v[7])
                if key not in occ or o>occ[key]:occ[key]=o;atoms[key]=dict(xyz=np.array(list(map(float,v[8:11]))),aa=aa3[v[3]],occupancy=o,alt=v[6])
            # Source archive is IMGT-numbered; confirm each mapped VHH amino acid independently.
            for (chain,p,an),v in atoms.items():
                if chain=='B'and p in index:assert v['aa']==original[index[p]]
            partner={k:v for k,v in atoms.items()if k[0]=='A'};assert partner
            for site in ['57','110']:
                own={k:v for k,v in atoms.items()if k[0]=='B'and k[1]==site};near=min((np.linalg.norm(a['xyz']-b['xyz']),ka,kb)for ka,a in own.items()for kb,b in partner.items());dist,ka,kb=near
                atom_checks.append(dict(pdb=pdb.replace('pdb_0000','').upper(),target=members[pdb],site=site,aa=original[index[site]],nearest_antigen_A=dist,own_atom=ka[2],antigen_author_position=kb[1],antigen_atom=kb[2],antigen_aa=partner[kb]['aa'],within4=dist<=4,within4p5=dist<=4.5))
            for other in ['57','58','66']:
                own={k:v for k,v in atoms.items()if k[0]=='B'and k[1]==other};c3={k:v for k,v in atoms.items()if k[0]=='B'and k[1]=='110'}
                dist,ka,kb=min((np.linalg.norm(a['xyz']-b['xyz']),ka,kb)for ka,a in own.items()for kb,b in c3.items())
                saved=next((e for e in rec['nonlocal_contact_edges']if e['other_position']==other and e['cdr3_position']=='110'),None)
                if saved:assert abs(saved['distance']-dist)<1e-8
                edges.append(dict(pdb=pdb.replace('pdb_0000','').upper(),target=members[pdb],contact=original[index[other]]+other+'–D110',distance=dist,other_atom=ka[2],CDR3_atom=kb[2],source_sha256=hashlib.sha256(rawbytes).hexdigest()))
    assert len(atom_checks)==8 and len(edges)==12
    pd.DataFrame(atom_checks).to_csv(R/'antigen_contact_audit.csv',index=False);ed=pd.DataFrame(edges);ed.to_csv(R/'internal_contact_audit.csv',index=False)
    # No replicate padding: four unique sequences; independent preparations requested in notes.
    notes='Four-variant Nb119 contact-cycle pilot. Antigen-free nanoDSF on monomeric VHH domains (no Fc). Please quote THREE independent expression/purification preparations per sequence as paired blocks, with two technical assay repeats per preparation. Do not treat technical aliquots as independent preparations. Identical vector, tags, host, buffer, concentration and ramp across all variants; please confirm exact produced construct and appended tags. Return expression/QC flags, raw fluorescence-temperature traces, Tm, Tonset, transition width and per-preparation identifiers. Please separately confirm availability/cost of SEC monomer recovery, aggregation/scattering and heating-cooling reversibility. These are requests, not assumed inclusions. No substitutions or replacement sequences without review.'
    order=dict(mode='validate',assayType='adaptyv_thermostability',modality='antibody',name='Nb119 IMGT57–110 four-variant thermal pilot',sequences=[dict(name=r.candidate,heavy=r.sequence)for r in panel.itertuples()],settings={},notes=notes)
    catalog=json.load(open(H/'assay_catalog_snapshot.json'));chosen=next(x for x in catalog['assayTypes']if x['assayType']==order['assayType']);assert chosen['minSequences']<=len(panel)<=chosen['maxSequences'];assert 'antibody'in chosen['modalities'];assert not chosen['settings'];assert len(set(panel.sequence))==4
    (R/'tamarind_validation_request_DRAFT.json').write_text(json.dumps(order,indent=2)+'\n')
    status=dict(stage='prepared_locally_not_ordered',wetLabAccess=catalog['wetLabAccess'],requestAccessUrl=catalog['requestAccessUrl'],tamarind_validation_run=False,quote_requested=False,lab_sequences_disclosed=False,assay_submitted=False,account_checked='2026-11-30',public_starting_price_usd_per_unique_protein=99,illustrative_four_unique_sequence_floor_usd=396,price_is_quote=False,replicate_cost_unknown=True,provider_notes='Tamarind catalog: 1–2 weeks; direct Adaptyv website: 2–3 weeks. Exact lead time and preparation replicates require quote.');(R/'status.json').write_text(json.dumps(status,indent=2)+'\n')
    # Pilot blocks are analysis units, not literal vendor well positions or extra sequence orders.
    rng=np.random.default_rng(571102026);plan=[]
    for block in range(1,4):
        orderidx=rng.permutation(4)
        for run,idx in enumerate(orderidx,1):
            row=panel.iloc[idx]
            for repeat in [1,2]:plan.append(dict(preparation_block=f'P{block}',candidate=row.candidate,preparation_id=f'P{block}_{row.candidate}',randomized_variant_order=run,technical_repeat=repeat,R57G=row.R57G,D110N=row.D110N,Tm_C=None,Tonset_C=None,QC_status='pending',raw_file=None))
    pd.DataFrame(plan).to_csv(R/'pilot_result_template.csv',index=False)
    # A compact visualization of the actual cycle and the observed local network.
    plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','font.size':11})
    fig,axs=plt.subplots(1,2,figsize=(12.8,4.8),gridspec_kw={'width_ratios':[1,1.35]})
    ax=axs[0];ax.set_xlim(-.8,1.8);ax.set_ylim(-.6,1.6);ax.axis('off')
    for x,y,text,col in [(0,1,'R57 / D110\nParent','#1465ca'),(1,1,'G57 / D110\nR57G','#b66616'),(0,0,'R57 / N110\nD110N','#7540ab'),(1,0,'G57 / N110\nDouble mutant','#bd306d')]:
        ax.text(x,y,text,ha='center',va='center',fontsize=12,color=col,bbox=dict(boxstyle='round,pad=.7',facecolor='white',edgecolor=col,lw=2))
    for a,b in [((.25,1),(.75,1)),((.25,0),(.75,0)),((0,.75),(0,.25)),((1,.75),(1,.25))]:ax.annotate('',xy=b,xytext=a,arrowprops=dict(arrowstyle='->',color='#536874',lw=2))
    ax.set_title('One parent. Two positions. Four states.',fontsize=14,fontweight='bold',pad=20)
    ax=axs[1]
    for contact,col in [('R57–D110','#1465ca'),('W58–D110','#b66616'),('Y66–D110','#7540ab')]:
        v=ed[ed.contact.eq(contact)].sort_values('pdb');ax.plot(range(4),v.distance,'o-',label=contact,c=col,lw=2,ms=7)
    ax.axhline(4,ls='--',color='#a0acb4',lw=1);ax.set_xticks(range(4),['5IMK\nhuman','5IML\nhuman','5IMM\nmouse','5IMO\nmouse']);ax.set_ylabel('Closest heavy-atom distance (Å)');ax.set_ylim(2.3,5.4);ax.legend(frameon=False,ncol=3,fontsize=9,loc='upper left');ax.spines[['top','right']].set_visible(False);ax.set_title('The contact persists across four crystal forms',fontsize=14,fontweight='bold',pad=20)
    fig.suptitle('Start with a controlled test of the 57–110 contact',x=.02,ha='left',fontsize=20,fontweight='bold',y=1.05);fig.text(.02,-.05,'Observed structures: the same Nb119 sequence and publication, not four independent biological discoveries.\nD110 also contacts W58: a mutation-cycle effect would reflect the local network, not automatically one isolated salt bridge.',fontsize=10,color='#536874');fig.tight_layout(w_pad=3);fig.savefig(R/'experiment_overview.svg',bbox_inches='tight');fig.savefig(R/'experiment_overview.png',bbox_inches='tight',dpi=180);plt.close(fig)
    summary=dict(panel_sequences=4,untested_mutants=3,identical_length=125,identical_CDR3_length=18,canonical_cysteines=2,sequence_positions={'IMGT57':index['57']+1,'IMGT110':index['110']+1},crystal_forms=4,independent_parent_sequences=1,independent_publications=1,R57_D110_range_A=[float(ed[ed.contact.eq('R57–D110')].distance.min()),float(ed[ed.contact.eq('R57–D110')].distance.max())],local_validation_passed=True,tamarind_validation_passed=None)
    (R/'local_validation.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2));print(pd.DataFrame(atom_checks).to_string(index=False))
if __name__=='__main__':main()
