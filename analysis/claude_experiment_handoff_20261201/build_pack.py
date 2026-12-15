"""Package existing findings and coordinate assets. No fitting, prediction or submission."""
from pathlib import Path
import csv, json, hashlib, shutil, gzip, tarfile, re, sys
import numpy as np
import gemmi, antpack

ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT))
from content import experiments, literature, graph

def dump(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n')

def copy(rel):
    src=ROOT/rel; dst=OUT/'sources'/rel
    assert src.is_file(),src
    dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dst)
    return str(dst.relative_to(OUT))

def region(label):
    n=int(re.sub('[^0-9]','',label))
    return 'FR1' if n<27 else 'CDR1' if n<39 else 'FR2' if n<56 else 'CDR2' if n<66 else 'FR3' if n<105 else 'CDR3' if n<118 else 'FR4'

AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
datasets={
 'batch1':'germline_batch1','neighbours':'cdr3_neighbourhoods','drivers':'cdr3_coupling_drivers',
 'identical':'identical_framework_cdr3','independent':'independent_structure_validation',
 'scaffold':'scaffold_conditioned_cdr3','benchmark':'vhh_model_benchmark_20261128',
 'followup':'compatibility_followup_20261130','pilot':'contact_cycle_57_110_20261130'}

def sources():
    inventory=[];charts={}
    for name,d in datasets.items():
        p=ROOT/'analysis'/d
        files=list(p.glob('*.md'))+list((p/'results').glob('*.md'))
        # Compact aggregate tables only: no sequences from bulk catalogue, credentials, jobs, or code archives.
        files+=list((p/'results').glob('*.csv'))
        files+=[f for f in (p/'results').glob('*.json') if f.name in {'summary.json','verification.json','delivery_verification.json','local_validation.json','status.json','nucleotide_audit.json','cohort_audit.json','findings_summary.json','catalogue_summary.json','reference_quality.json','interaction_verification.json'}]
        files+=list((p/'results'/'figures').glob('*.svg'))
        files+=list((p/'results'/'figures').glob('*.png'))
        if name=='pilot':files+=[p/'results'/'four_variant_panel.fasta',p/'results'/'experiment_overview.svg']
        if name=='followup':files+=[p/'results'/'candidate_panel.fasta']
        for f in sorted(set(files)):
            if f.stat().st_size>3_000_000:continue
            rel=copy(str(f.relative_to(ROOT)))
            inventory.append({'id':name+':'+f.name,'path':rel,'bytes':f.stat().st_size,'original':str(f.relative_to(ROOT))})
            if f.suffix=='.csv' and f.stat().st_size<250_000:
                rows=list(csv.DictReader(f.open()))
                if len(rows)<2500:charts[name+':'+f.stem]={'source':rel,'rows':rows,'types':'CSV values retained as strings; empty means missing, never zero.'}
    for d in ['germline_cdr3_review','cdr3_method_review_20261128']:
        for f in sorted((ROOT/'analysis'/d).glob('*.md')):
            inventory.append({'id':d+':'+f.name,'path':copy(str(f.relative_to(ROOT))),'original':str(f.relative_to(ROOT))})
        for f in sorted((ROOT/'analysis'/d).glob('*.csv')):
            copy(str(f.relative_to(ROOT)))
    dump(OUT/'data/source_index.json',inventory);dump(OUT/'data/chart_tables.json',charts)

def make_pdb(atoms,remarks):
    lines=['REMARK 950 '+t for t in remarks]
    for i,a in enumerate(atoms,1):
        atom=a['name']; label=(' '+atom).ljust(4) if len(atom)<4 else atom[:4]
        x,y,z=a['xyz'];res=a['viewer_resi'];chain=a.get('viewer_chain','H');ins=a.get('insertion','')
        lines.append(f'ATOM  {i:5d} {label} {a["resn"]:>3} {chain:1}{res:4d}{ins:1}   {x:8.3f}{y:8.3f}{z:8.3f}{a.get("occupancy",1):6.2f}{a.get("b_iso",0):6.2f}          {a["element"]:>2}  ')
    return '\n'.join(lines+['TER','END'])+'\n'

def molecular_assets():
    wanted={'5imm':'B','5imk':'B','5iml':'B','5imo':'B','9ezu':'B','5ivn':'A','2p45':'B','7on5':'A','7np9':'C','7utg':'A','4poy':'A','4ppt':'A','6dba':'A','6u14':'B','7tjc':'A','9y3i':'F'}
    raw={r['instance']:r for r in map(json.loads,(ROOT/'data_library/derived/cdr3-support-v1/experimental_structures.jsonl').open())}
    ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');assets=[]
    archive=ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_structures.tar'
    with tarfile.open(archive) as tar:
        for member in tar:
            match=re.fullmatch('pdb_0000([a-z0-9]{4})_sabdab.cif.gz',Path(member.name).name)
            if not match or match[1] not in wanted:continue
            pdb=match[1];chain=wanted[pdb];r=raw[f'pdb_0000{pdb}-{chain}'];seq=r['sequence']
            trimmed,labels,_,_=ann.trim_alignment(seq,ann.analyze_seq(seq));assert trimmed==seq
            index={p:i for i,p in enumerate(labels)};payload=tar.extractfile(member).read()
            block=gemmi.cif.read_string(gzip.decompress(payload)).sole_block();selected={};context={}
            columns=['auth_asym_id','auth_seq_id','pdbx_PDB_ins_code','label_comp_id','label_atom_id','type_symbol','label_alt_id','occupancy','Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_model_num','B_iso_or_equiv']
            for row in block.find('_atom_site.',columns):
                v=list(row)
                if v[11]!='1' or v[5] in ['H','D'] or v[3] not in AA3 or float(v[7])<=0:continue
                ins='' if v[2] in ['.','?'] else v[2];label=v[1]+ins
                atom={'name':v[4],'element':v[5],'resn':v[3],'xyz':list(map(float,v[8:11])),'occupancy':float(v[7]),'b_iso':float(v[12])}
                if v[0]==chain and label in index:
                    i=index[label];assert AA3[v[3]]==seq[i],(pdb,label,seq[i],v[3])
                    atom.update(viewer_resi=i+1,viewer_chain='H',imgt=label)
                    key=(i,v[4]);target=selected
                elif pdb in ['5imm','5imk','5iml','5imo'] and v[0]=='A':
                    atom.update(viewer_resi=int(v[1]),viewer_chain='A',insertion=ins,author_position=label)
                    key=(label,v[4]);target=context
                else:continue
                if key not in target or atom['occupancy']>target[key]['occupancy']:target[key]=atom
            atoms=sorted(selected.values(),key=lambda a:(a['viewer_resi'],a['name']))
            identifier=pdb.upper()+'_'+chain
            residues=[dict(seq_index=i,viewer_resi=i+1,viewer_chain='H',imgt=p,aa=a,region=region(p),tetrad=p in ['42','49','50','52'],observed=any(k[0]==i for k in selected)) for i,(a,p) in enumerate(zip(seq,labels))]
            text=make_pdb(atoms,['EXPERIMENTAL COORDINATES; ORIGINAL FRAME. NO MODELLING.', 'CHAIN H RESIDUES ARE 1-BASED SEQUENCE INDICES, NOT IMGT.'])
            dst=OUT/'structures'/f'{identifier}.pdb';dst.parent.mkdir(exist_ok=True);dst.write_text(text)
            context_text=make_pdb(list(context.values()),['ANTIGEN CHAIN A USES SOURCE AUTHOR NUMBERING, NOT IMGT.']) if context else None
            if context_text:(OUT/'structures'/f'{identifier}.antigen.pdb').write_text(context_text)
            assets.append(dict(id=identifier,kind='experimental',sequence=seq,sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),residues=residues,atoms=atoms,pdb_text=text,antigen_pdb_text=context_text,pdb_path=str(dst.relative_to(OUT)),original_pdb=pdb.upper(),original_chain=chain,source_url=f'https://www.rcsb.org/structure/{pdb.upper()}',source_archive_member=member.name,source_sha256=hashlib.sha256(payload).hexdigest(),resolution=r['resolution'],method=r['method'],species=r['species'],tetrad=r['hallmark'],cdr1=r['cdr1'],cdr2=r['cdr2'],cdr3=r['cdr3'],contacts=r['nonlocal_contact_edges'],disulfides=r['bonds'],citation=r['citation'],provenance_note='EvolveX engineered Nb119-related construct; not natural independent convergence.' if pdb=='9ezu' else 'Experimental coordinates; natural origin is not certified merely by PDB deposition.'))
    assert len(assets)==len(wanted),(len(assets),set(wanted)-{a['original_pdb'].lower() for a in assets})
    # The scored benchmark PDBs are already framework-aligned to their own references.
    h=ROOT/'analysis/vhh_model_benchmark_20261128';cases=json.loads((h/'inputs/run_cases.json').read_text());groups=json.loads((h/'results/groups.json').read_text());context=json.loads((h/'inputs/reference_context.json').read_text())
    benchmark=[]
    for c in cases:
        short=c['instance'].replace('pdb_0000','').replace('-','_').upper()
        for model in ['reference','nbforge','boltz','protenix']:
            p=h/'inputs/references'/f'{c["id"]}.pdb' if model=='reference' else h/'results/normalized'/f'{c["id"]}_{model}.pdb'
            identifier=short+'_'+model;dst=OUT/'structures'/f'{identifier}.pdb';shutil.copy2(p,dst)
            metrics=next((g for g in groups if g['id']==c['id'] and g['model']==model),None)
            residues=[dict(seq_index=i,viewer_resi=i+1,viewer_chain='H',imgt=label,aa=a,region=region(label),tetrad=label in ['42','49','50','52']) for i,(a,label) in enumerate(zip(c['sequence'],c['imgt_labels']))]
            item=dict(id=identifier,kind='experimental' if model=='reference' else 'prediction',model=model,sequence=c['sequence'],residues=residues,pdb_text=p.read_text(),pdb_path=str(dst.relative_to(OUT)),tetrad=c['hallmark'],cdr3=c['cdr3'],case_id=c['id'],context=context[c['instance'].replace('pdb_0000','')],alignment='Already framework-backbone aligned to the corresponding reference; preserve this common frame.',result=metrics)
            assets.append(item);benchmark.append(identifier)
    # Actual supplied-scaffold comparisons, not invented loop morphs.
    h=ROOT/'analysis/scaffold_conditioned_cdr3';cases={c['instance']:c for c in json.loads((h/'inputs/cases.json').read_text())['cases']}
    source_maps=list(csv.DictReader((h/'results/residue_mapping.csv').open()))
    for pdb,chain in [('7tjc','A'),('9y3i','F')]:
        c=cases[f'pdb_0000{pdb}-{chain}']
        for model in ['observed_VHH','IgFold_sequence','IgFold_own','IgFold_cross','NBB2_sequence']:
            p=h/'results/structures'/f'{pdb}-{chain}_{model}.pdb';identifier=pdb.upper()+'_'+chain+'_'+model
            mapping={(r['chain'],int(r['pdb_number']),r['pdb_insertion_code']):int(r['sequence_index_1based']) for r in source_maps if r['file']=='structures/'+p.name}
            assert mapping,p
            normalized=['REMARK 950 RENUMBERED TO ONE-BASED SEQUENCE INDEX USING AUDITED SOURCE MAP.']
            for line in p.read_text().splitlines():
                if line.startswith('ATOM'):
                    i=mapping[(line[21],int(line[22:26]),line[26].strip())]
                    assert AA3[line[17:20]]==c['sequence'][i-1]
                    normalized.append(line[:21]+'H'+f'{i:4d} '+' '+line[28:])
            normalized='\n'.join(normalized+['TER','END'])+'\n'
            dst=OUT/'structures'/f'{identifier}.pdb';dst.write_text(normalized)
            assets.append(dict(id=identifier,kind='experimental' if model=='observed_VHH' else 'prediction',model=model,sequence=c['sequence'],residues=[dict(seq_index=i,viewer_resi=i+1,viewer_chain='H',imgt=l,aa=a,region=region(l),tetrad=l in ['42','49','50','52'])for i,(a,l)in enumerate(zip(c['sequence'],c['imgt_labels']))],pdb_text=normalized,pdb_path=str(dst.relative_to(OUT)),alignment='Already framework-CA aligned to this condition set experimental reference; numbering normalized without moving atoms.',source_path=str(p.relative_to(ROOT)),source_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),provenance_note='IgFold contains backbone and C-beta only; no absent sidechains may be drawn as measured.'))
    # Provide explicit pair transformations and geometry for explanatory overlays.
    overlays=[]
    byid={a['id']:a for a in assets}
    for ref,mov in [('5IMM_B','9EZU_B'),('4POY_A','4PPT_A'),('6DBA_A','6U14_B')]:
        a,b=byid[ref],byid[mov];ca=lambda x:{v['imgt']:np.array(v['xyz']) for v in x['atoms'] if v['name']=='CA'}
        ac,bc=ca(a),ca(b);common=sorted(set(ac)&set(bc));fw=[p for p in common if region(p).startswith('FR')]
        x=np.array([bc[p] for p in fw]);y=np.array([ac[p] for p in fw]);xc=x.mean(0);yc=y.mean(0);u,s,vh=np.linalg.svd((x-xc).T@(y-yc));cor=np.eye(3);cor[2,2]=np.linalg.det(u@vh);rot=u@cor@vh;trans=yc-xc@rot
        rmsds={}
        for reg in ['framework','CDR1','CDR2','CDR3']:
            ps=[p for p in common if (region(p).startswith('FR') if reg=='framework' else region(p)==reg)]
            rmsds[reg]=float(np.sqrt(np.mean([np.sum((bc[p]@rot+trans-ac[p])**2) for p in ps]))) if ps else None
        overlays.append(dict(reference=ref,mobile=mov,rotation_row_vectors=rot.tolist(),translation=trans.tolist(),formula='xyz_aligned = xyz @ rotation_row_vectors + translation',fit_atoms='common observed framework CA; no CDR atoms fitted',rmsd_A=rmsds))
    dump(OUT/'data/molecular_assets.json',{'schema_version':'1.0','units':'angstrom','mapping_rule':'viewer_resi = sequence index + 1; displayed labels MUST come from residues[].imgt; never assume IMGT equals PDB resi.','assets':assets,'overlays':overlays})
    return assets

def main():
    sources();assets=molecular_assets()
    dump(OUT/'data/experiments.json',experiments)
    dump(OUT/'data/literature.json',literature)
    dump(OUT/'data/evidence_graph.json',graph)
    dump(OUT/'data/proposed_variants.json',{'status':'UNTESTED, NOT ORDERED','rows':list(csv.DictReader((ROOT/'analysis/compatibility_followup_20261130/results/candidate_panel.csv').open())),'pilot':list(csv.DictReader((ROOT/'analysis/contact_cycle_57_110_20261130/results/four_variant_panel.csv').open()))})
    lines=['# Experiment and finding cards','', 'Prepared 1 December 2026. New material after the 27 November germline handoff; historical literature is included only to explain decisions. Numerical results refer to the specified analysis snapshots, not new analyses.','']
    for e in experiments:
        lines.extend([f'## {e["id"]} — {e["title"]}','',f'**Origin:** {e["origin"]}. **Status:** {e["status"]}. **Evidence:** {e["evidence_type"]}.','',f'**Question.** {e["question"]}',f'\n**Why.** {e["why"]}',f'\n**What was compared.** {e["comparison"]}',f'\n**Result.** {e["result"]}',f'\n**Boundary.** {e["limit"]}',f'\n**Model scene.** {e["visual"]["model"]}',f'\n**Supporting chart.** {e["visual"]["chart"]}',f'\n**Motion.** {e["visual"]["animation"]}',f'\n**Next decision.** {e["next"]}','', '**Sources:** '+', '.join(f'[{Path(p).name}]({p})' for p in e['sources']),''])
    (OUT/'FINDINGS_AND_STORYBOARDS.md').write_text('\n'.join(lines))
    cat=['# Supplied molecular assets','','Every PDB is supplied locally and embedded in `data/molecular_assets.json`. No live molecular download is required. Viewer numbering is sequential; displayed labels use the separate IMGT residue map.','', '| ID | Coordinate evidence | Purpose or provenance |','|---|---|---|']
    for a in assets:cat.append(f'| {a["id"]} | {a["kind"]} | {a.get("provenance_note",a.get("alignment","Experimental explanatory example"))} |')
    (OUT/'STRUCTURE_CATALOG.md').write_text('\n'.join(cat)+'\n')
    print(json.dumps({'experiments':len(experiments),'graph_nodes':len(graph['nodes']),'graph_edges':len(graph['edges']),'molecular_assets':len(assets)},indent=2))

if __name__=='__main__':main()
