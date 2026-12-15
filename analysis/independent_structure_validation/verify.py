"""Scientific invariants and independent algorithm checks, without new inference."""
from common import *
import subprocess,tempfile,collections
from Bio import Align
from Bio.SVDSuperimposer import SVDSuperimposer
from geometry import fit_rms,geometry,model_atoms
checks=[]
def check(condition,name):
 assert condition,name
 checks.append(name)
cases=json.loads((I/'cases.json').read_text())['cases'];case={c['id']:c for c in cases};cal=pd.read_csv(R/'calibration_audited.csv');models=pd.read_csv(R/'model_geometry.csv');ens=pd.read_csv(R/'ensemble_geometry.csv');o=pd.read_csv(R/'training_overlap.csv');co=pd.read_csv(R/'overlap_combined.csv');panel=pd.read_csv(R/'experimental_panel.csv');pairs=pd.read_csv(R/'experimental_pairs.csv')
check(len(cases)==157 and len(case)==157,'157 distinct frozen sequences');check(all('9g13'not in c.get('instance','')for c in cases),'synthetic 9G13 absent from active panel');check(sum(c['source']=='repertoire'for c in cases)==114,'114 repertoire and 43 reference cases')
check(len(ens)==157*8 and ens.groupby(['id','model']).size().eq(4).all(),'all four native members retained for both predictors');check(len(cal)==86 and cal.groupby('id').size().eq(2).all(),'both methods evaluated on the same 43 references');check(cal.groupby('id').shared_atom_count.nunique().eq(1).all(),'exactly matched experimental atom availability');check(cal.groupby('id').observed_class.nunique().eq(1).all(),'reference contact category is identical for both methods');check(np.isfinite(cal.cdr3_rmsd).all()and(cal.cdr3_rmsd>=0).all(),'finite nonnegative geometry errors')
for model,base in [('IgFold',D/'igfold'),('NanoBodyBuilder2',OD/'nbb2')]:
 for c in cases:
  r=json.loads((base/c['id']/'record.json').read_text());sel=models[(models.id==c['id'])&(models.model==model)].iloc[0];check(int(sel.chosen_member)==int(r['ranking'][0]),'native ranking '+model+' '+c['id'][:10])
old=pd.read_csv(OLD/'structure_calibration.csv');same=cal[cal.model=='NanoBodyBuilder2'].merge(old[['id','cdr3_rmsd']],on='id',suffixes=('_new','_old'));check(len(same)==43 and np.max(abs(same.cdr3_rmsd_new-same.cdr3_rmsd_old))<1e-5,'independent NBB2 RMSD implementation reproduces all 43 previous values')
check(len(o)==314 and len(co)==157,'complete per-model and combined overlap audit');clean=co[(co.source=='experimental_calibration')&(co.combined_tier=='no close hit detected')];check(len(clean)==9,'nine references pass both overlap screens');check(co[(co.source=='repertoire')&(co.combined_tier=='no close hit detected')].shape[0]==110,'110 repertoire cases have no close hit detected')
check(len(panel)==20 and panel.sequence.nunique()==20 and panel.tier.eq('core12').sum()==12,'20 distinct draft sequences including core12');check(pairs.framework_id.nunique()==9,'nine separate exact framework backgrounds in repertoire panel')
for p in pairs.itertuples():
 a,b=case[p.id_a],case[p.id_b];check(a['framework_key']==b['framework_key']and len(a['cdr3'])==len(b['cdr3'])and(a['cdr1']==b['cdr1']or a['cdr2']==b['cdr2']),'matched design '+p.pair)
controls=panel[panel.role=='published assay control'].set_index('name');a=controls.loc['CTRL_R303','sequence'];b=controls.loc['CTRL_R303_C38A_C110A','sequence'];ac=case[controls.loc['CTRL_R303','id']];diff=[(p,x,y)for p,x,y in zip(ac['imgt_labels'],a,b)if x!=y];check(diff==[('38','C','A'),('110','C','A')],'published control differs only at IMGT C38A/C110A')
# Check C++ band-pruned nearest searches against exhaustive Bio.Align scores.
rng=np.random.default_rng(947);alphabet=np.array(list('ACDEFGHIKLMNPQRSTVWY'));seqs=[''.join(rng.choice(alphabet,int(rng.integers(5,165))))for _ in range(120)];mut=[]
for seq in seqs:
 for k in range(3):
  x=list(seq)
  for _ in range(int(rng.integers(1,30))):
   j=int(rng.integers(len(x)));op=int(rng.integers(3))
   if op==0 and len(x)>1:x.pop(j)
   elif op==1:x.insert(j,str(rng.choice(alphabet)))
   else:x[j]=str(rng.choice(alphabet))
  mut.append(''.join(x))
queries=seqs[:60]+mut[:30];pool=mut+seqs[90:];al=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
with tempfile.TemporaryDirectory()as temp:
 t=Path(temp);(t/'q').write_text(''.join(f'{i}\t{x}\t{x}\n'for i,x in enumerate(queries)));(t/'p').write_text(''.join(f'{i}\t{x}\t{x}\n'for i,x in enumerate(pool)));subprocess.run([str(D/'nearest'),str(t/'q'),str(t/'p'),str(t/'out')],check=True);out=pd.read_csv(t/'out',sep='\t')
 for i,q in enumerate(queries):
  expect=max(1+al.score(q,x)/max(len(q),len(x))for x in pool);actual=out[out.id==i].similarity.to_numpy();check(np.allclose(actual,expect,atol=1e-10),'exhaustive nearest-search cross-check '+str(i))
# Rigid-transform invariance and a second SVD implementation on a real pair.
c=cases[0];a=model_atoms(OD/'nbb2'/c['id']/'model_0.pdb',c);u,_,v=np.linalg.svd(rng.normal(size=(3,3)));rot=u@np.diag([1,1,np.linalg.det(u@v)])@v;b={k:x@rot+np.array([12.,-8.,7.])for k,x in a.items()};check(fit_rms(a,b,c)['cdr3_rmsd']<1e-10,'framework fit removes a rigid transform');check(geometry(a,c)['class_4p5']==geometry(b,c)['class_4p5'],'contact class invariant to rigid transform')
oldpairs=pd.read_csv(OLD/'experimental_exact_framework_pairs.csv');check(len(oldpairs)==44 and not oldpairs.astype(str).apply(lambda x:x.str.contains('9g13')).any().any(),'legacy active experimental pairs also exclude 9G13')
report=json.loads((R/'report_data.json').read_text(),parse_constant=lambda x:(_ for _ in()).throw(ValueError(x)));check(len(report['cases'])==157,'embedded report JSON valid, finite and complete');check(all(len(c['traces']['IgFold'])==len(c['sequence'])for c in report['cases']),'report traces match full input sequence')
result={'status':'passed','checks':len(checks),'categories':['frozen scope','sequence and IMGT mapping','native ranking','matched atoms','independent RMSD agreement','exhaustive nearest-search cross-check','control substitutions','paired-panel matching','legacy exclusion','finite embedded report data'],'browser_status':'Static HTML/JavaScript and data checks; generated figure images visually inspected. Browser rendering not performed.','wet_lab_status':'Not executed; account access and approval pending'};(R/'verification.json').write_text(json.dumps(result,indent=2));log(result)
