"""Independent coordinate/variant checks plus static report integrity."""
import json,hashlib,platform,importlib.metadata,re,gzip,tarfile
from pathlib import Path
from html.parser import HTMLParser
import numpy as np,pandas as pd,antpack,gemmi
ROOT=Path(__file__).resolve().parents[2];H=Path(__file__).resolve().parent;R=H/'results';D=ROOT/'data_library/derived/compatibility-followup-20261130'
def main():
    checks=[]
    def ck(name,ok,detail=None):assert ok,(name,detail);checks.append(dict(check=name,passed=True,detail=detail))
    raw={r['instance']:r for r in map(json.loads,open(ROOT/'data_library/derived/cdr3-support-v1/experimental_structures.jsonl'))}
    geom=pd.read_csv(R/'experimental_geometry.csv');maxerr=0
    for r in geom.itertuples():
        coords={a['position']:np.array(a['xyz'])for a in raw[r.instance]['ca_trace']};p=np.array([coords[x]for x in r.angle_imgt_positions.split('|')])
        b0=-(p[1]-p[0]);b1=p[2]-p[1];b2=p[3]-p[2];b1=b1/np.linalg.norm(b1);v=b0-(b0@b1)*b1;w=b2-(b2@b1)*b1
        alpha=np.degrees(np.arctan2(np.cross(b1,v)@w,v@w));a=p[0]-p[1];b=p[2]-p[1];tau=np.degrees(np.arccos(np.clip((a@b)/(np.linalg.norm(a)*np.linalg.norm(b)),-1,1)));maxerr=max(maxerr,abs(alpha-r.alpha),abs(tau-r.tau))
    ck('Independent vector formula reproduces 672 base geometries',len(geom)==672 and maxerr<1e-8,dict(n=len(geom),max_error_degrees=maxerr))
    # Read the deposited atom coordinates independently of saved contact summaries.
    targets={'pdb_00005imm':('B','57','NE','110','OD1',2.8102323747334483),'pdb_00009ezu':('B','57','CA','110','O',4.162382777364428),'pdb_00005ivn':('A','55','SG','110','SG',2.054494585050055)};distances=[]
    archive=ROOT/'data_library/raw/sabdab2/2026-11-22/single_domain_heavy_structures.tar'
    with tarfile.open(archive)as tf:
        for member in tf:
            k=Path(member.name).name.replace('_sabdab.cif.gz','')
            if k not in targets:continue
            chain,p1,a1,p2,a2,expected=targets[k];block=gemmi.cif.read_string(gzip.decompress(tf.extractfile(member).read())).sole_block()
            tags=['auth_asym_id','auth_seq_id','pdbx_PDB_ins_code','label_atom_id','Cartn_x','Cartn_y','Cartn_z','occupancy','pdbx_PDB_model_num'];atoms=block.find('_atom_site.',tags)
            coord={};occ={}
            for a in atoms:
                a=list(a)
                if a[0]!=chain or a[2]not in ['.','?']or a[8]!='1':continue
                key=(a[1],a[3]);o=float(a[7])
                if key not in occ or o>occ[key]:occ[key]=o;coord[key]=np.array(list(map(float,a[4:7])))
            distance=float(np.linalg.norm(coord[(p1,a1)]-coord[(p2,a2)]));ck(k+' selected atom distance from original CIF',abs(distance-expected)<1e-8);distances.append(dict(pdb=k,chain=chain,position1=p1,atom1=a1,position2=p2,atom2=a2,distance=distance))
    ck('All three nominated contact distances checked',len(distances)==3);pd.DataFrame(distances).to_csv(R/'contact_coordinate_recheck.csv',index=False)
    ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');panel=pd.read_csv(R/'candidate_panel.csv');st=pd.read_parquet(D/'structures.parquet').set_index('instance')
    for r in panel.itertuples():
        original=st.loc[r.parent,'sequence'];seq,labs,_,_=ann.trim_alignment(original,ann.analyze_seq(original));diff=[a+p+b for a,b,p in zip(seq,r.sequence,labs)if a!=b];assert (';'.join(diff)or'none')==r.mutations_IMGT;assert len(seq)==len(r.sequence);assert hashlib.sha256(r.sequence.encode()).hexdigest()==r.sha256
        assert ''.join(a for a,p in zip(r.sequence,labs)if 105<=int(''.join(filter(str.isdigit,p)))<=117).__len__()==r.cdr3_length
    ck('All 20 panel sequences have exactly the stated IMGT substitutions',len(panel)==20)
    ck('Parent and proposed-mutant status separated',panel.status.eq('experimental parent sequence').sum()==7 and panel.status.eq('proposed untested substitution').sum()==13)
    ce=pd.read_csv(R/'FERG_species_cysteines.csv');ck('Cysteine percentages reconstruct from integer counts',np.allclose(ce.C55_percent,100*ce.C55/ce.n))
    ee=pd.read_csv(R/'engineering_exclusion_results.csv');pp=pd.read_csv(R/'primary_results.csv');joined=ee.merge(pp[pp.lead.eq('surface')],on='label',suffixes=('_exclude','_primary'));ck('Whole-EvolveX exclusion leaves six identifying contact contrasts unchanged',len(joined)==6 and np.allclose(joined.effect_exclude,joined.effect_primary))
    class Parse(HTMLParser):
        def __init__(self):super().__init__();self.ids=[];self.hrefs=[];self.aa=0;self.external=[];self.scripts=[]
        def handle_starttag(self,tag,attrs):
            a=dict(attrs)
            if 'id'in a:self.ids.append(a['id'])
            if tag=='a'and'href'in a:self.hrefs.append(a['href'])
            if tag=='button'and'aa'in a.get('class','').split():self.aa+=1
            if tag in ['script','img','link']and(a.get('src','').startswith('http')or a.get('href','').startswith('http')):self.external.append(a)
    p=Parse();content=(R/'report.html').read_text();p.feed(content)
    ck('Report IDs are unique',len(p.ids)==len(set(p.ids)))
    ck('Every report anchor resolves',all(x[1:]in p.ids for x in p.hrefs if x.startswith('#')))
    missing=[x for x in p.hrefs if not x.startswith(('https:','#'))and x!='provenance_manifest.json'and not(R/x).exists()];ck('All local download links resolve',not missing,missing)
    ck('No externally loaded scripts, images or fonts',not p.external)
    ck('Annotated sequence has one residue control per parent amino acid',p.aa==len(st.loc['pdb_00005imm-B','sequence']))
    ck('Eight inline scientific figures',content.count('<svg role="img"')==8)
    output=dict(passed=True,n_checks=len(checks),checks=checks,scope='Independent coordinate and sequence checks; static HTML integrity. Not a browser-rendering or assay validation.');(R/'delivery_verification.json').write_text(json.dumps(output,indent=2)+'\n')
    # Hash compact outputs and exact local analysis inputs without copying the database.
    inputs=[ROOT/'data_library/derived/germline-batch1-v1/sequences.parquet',ROOT/'data_library/derived/germline-batch1-v1/structures.parquet',ROOT/'data_library/derived/germline-batch1-v1/provider_observations.parquet',ROOT/'data_library/derived/cdr3-support-v1/experimental_structures.jsonl',ROOT/'analysis/association_atlas/references/IGHV.fasta',ROOT/'analysis/association_atlas/references/translated.json']+list(D.glob('*.parquet'))
    def digest(p):
        h=hashlib.sha256()
        with p.open('rb')as f:
            for part in iter(lambda:f.read(8*1024*1024),b''):h.update(part)
        return dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=h.hexdigest())
    files=[p for p in H.rglob('*')if p.is_file()and'__pycache__'not in p.parts and p.suffix not in ['.log','.pyc']and p.name!='provenance_manifest.json']
    manifest=dict(date='2026-11-30',python=platform.python_version(),packages={k:importlib.metadata.version(k)for k in ['numpy','pandas','scipy','statsmodels','matplotlib','antpack','gemmi','biopython','duckdb','pyarrow']},inputs=[digest(p)for p in inputs],outputs=[digest(p)for p in files],original_structure_archive=dict(path=str(archive.relative_to(ROOT)),bytes=archive.stat().st_size,note='Three selected coordinate records re-read directly; full archive not rehashed in this compact manifest'),new_experiments=False,new_predictions=False,designer_changed=False)
    (R/'provenance_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');print(json.dumps(output,indent=2))
if __name__=='__main__':main()
