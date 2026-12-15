"""Select and verify real sequence examples for the educational visual."""
import hashlib,json,re
from pathlib import Path
import antpack,duckdb,numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data_library/derived/cdr3-support-v1/residue_switches';OUT=Path(__file__).resolve().parent/'results'
VP=[2,4,41,47,52,66,67,68,69,71,76,78,82,87,89,91,94]
q=pd.read_parquet(D/'cohort.parquet');q['row']=np.arange(len(q));d=q.merge(pd.read_parquet(D/'provider_gene_calls.parquet'),on='id',validate='one_to_one');raw=np.load(D/'raw.npz')['raw']
d=d[d.consistent_primary_VJ].copy();s=d[d.all_V_species_match&(d.V_call=='IGHV3S65*01')&(d.tetrad=='FERG')].copy()
outside=list(range(104))+list(range(117,128));s['background']=[raw[i,outside].tobytes().hex()for i in s.row]
g=s.groupby(['programme','background','cdr1','cdr2']).agg(n=('id','size'),lengths=('L','nunique'));key=g.sort_values(['lengths','n'],ascending=False).index[0]
loops=s[(s.programme==key[0])&(s.background==key[1])&(s.cdr1==key[2])&(s.cdr2==key[3])].sort_values(['L','id']).groupby('L').head(1)
variants=[]
for tetrad in['FERG','FARG','FGRG','FERA']:
 subset=d[d.all_V_species_match&(d.V_call=='IGHV3S65*01')&(d.tetrad==tetrad)]
 variants.append((subset.sort_values(['id']).iloc[0],len(subset),subset.programme.nunique()))
species=[]
for organism in['alpaca','llama']:
 subset=d[(d.species_call==organism)&(d.V_call_reference_species=='alpaca')&(d.V_call=='IGHV3S65*01')&(d.tetrad=='FERG')]
 species.append(subset.sort_values(['id']).iloc[0])
selected=pd.DataFrame([*loops.to_dict('records'),*[v[0].to_dict()for v in variants],*[r.to_dict()for r in species]]).drop_duplicates('id')
con=duckdb.connect();con.execute("SET memory_limit='2GB';SET threads=4")
rows=con.execute('SELECT lower(hex(sequence_id)),sequence_aa FROM read_parquet(?) WHERE sequence_id IN ('+','.join('?'for _ in selected.id)+')',[str(ROOT/'data_library/derived/crossdb-v1/sequences.parquet'),*[bytes.fromhex(i)for i in selected.id]]).fetchall();seqs=dict(rows);annot=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt')
def make(r):
 seq=seqs[r.id];assert hashlib.sha256(seq.encode()).hexdigest()==r.id
 labels=annot.analyze_seq(seq)[0];m=dict(zip(labels,seq));assert len(m)==len(seq)
 numbered=[{'imgt':l,'aa':a}for l,a in zip(labels,seq)]
 c3indices=[i for i,l in enumerate(labels)if re.match(r'^\d+',l)and 105<=int(re.match(r'^\d+',l)[0])<=117]
 assert ''.join(seq[i]for i in c3indices)==r.cdr3
 assert ''.join(m[str(p)]for p in[42,49,50,52])==r.tetrad
 assert len(r.cdr3)==r.L
 return {'id':r.id,'sequence':seq,'numbered':numbered,'prefix':seq[:min(c3indices)],'suffix':seq[max(c3indices)+1:],'tetrad':r.tetrad,'gene_call':r.V_call,'species':r.species_call,'reference_species':r.V_call_reference_species,'study':r.programme,'cdr1':r.cdr1,'cdr2':r.cdr2,'cdr3':r.cdr3,'L':int(r.L),'vernier':''.join(m.get(str(p),'-')for p in VP)}
loop_records=[make(r)for _,r in loops.iterrows()];assert len(loop_records)>=3;assert len({r['prefix']for r in loop_records})==1;assert len({r['suffix']for r in loop_records})==1;assert len({r['vernier']for r in loop_records})==1
ref_source=json.loads((ROOT/'analysis/association_atlas/references/translated.json').read_text());refs=[]
for r in ref_source['functional_references']:
 if r['name']not in['IGHV3S61*01','IGHV3S65*01','IGHV3S66*01']:continue
 m={str(i+1):a for i,a in enumerate(r['aa'])if a!='-'}
 refs.append({'gene':r['name'],'species':'alpaca','positions':m,'tetrad':''.join(m[str(p)]for p in[42,49,50,52]),'cdr1':''.join(m.get(str(p),'')for p in range(27,39)),'cdr2':''.join(m.get(str(p),'')for p in range(56,66)),'vernier':''.join(m[str(p)]for p in VP)})
result={'references':refs,'vernier_positions':VP,'variants':[{**make(r),'cohort_n':int(n),'cohort_studies':int(ns)}for r,n,ns in variants],'loops':loop_records,'species_examples':[make(r)for r in species],'scope':'Real sequences from the selected residue-switch cohort; inferred provider calls, not verified donor genotypes or folding assays. Reference examples are inherited V-segment translations.','verification':{'full_sequence_hashes':len(selected),'fresh_numbering':True,'all_loop_examples_identical_outside_CDR3':True,'same_study_loop_examples':key[0],'cdr3_lengths':sorted(loops.L.astype(int).tolist())}}
(OUT/'visual_examples.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result['verification'],indent=2));print('Example studies',[(r['species'],r['study'])for r in result['species_examples']])
