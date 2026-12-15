"""Bounded physical refinement; no access to experimental CDR3 coordinates."""
import os,sys,json,time,hashlib,random,io,re,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent;R=HERE/'results';D=ROOT/'data_library/derived/scaffold-conditioned-cdr3-v1';OLD=ROOT/'data_library/derived/identical-framework-cdr3-v1'
os.environ.update(OPENMM_CPU_THREADS='2',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='2')
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1,seq3
import openmm as mm,openmm.app as app,openmm.unit as unit,pdbfixer
BB={'N','CA','C','O'};parser=PDBParser(QUIET=True)
def load_atoms(p):
 z=np.load(p);return {(int(i),str(n)):x for i,n,x in zip(z['indices'],z['names'],z['xyz'])}
def read_model(p,c):
 res=list(parser.get_structure('p',p)[0]['H']);assert ''.join(seq1(r.resname)for r in res)==c['sequence'];return {(i,a.name):a.coord.astype(float)for i,r in enumerate(res)for a in r if a.name in BB|{'CB'}}
def pdb_text(a,c):
 lines=[];serial=0
 for i,aa in enumerate(c['sequence']):
  for name in ['N','CA','C','O','CB']:
   if(i,name)not in a:continue
   serial+=1;x,y,z=a[i,name];lines.append(f'ATOM  {serial:5d} {name:>4s} {seq3(aa).upper():3s} H{i+1:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}          {name[0]:>2s}  ')
 return '\n'.join(lines+['TER','END'])+'\n'
def graft(c,condition,method):
 base=D/'igfold'/c['id']/condition if method=='IgFold'else OLD/'nbb2'/c['id'];r=json.loads((base/'record.json').read_text());member=int(r['ranking'][0]);model=read_model(base/f'model_{member}.pdb',c);template=load_atoms(D/'sanitized_templates'/f"{c['id']}_{condition}.npz");fw=[i for i,p in enumerate(c['imgt_labels'])if not(27<=int(re.match(r'\d+',p)[0])<=38 or 56<=int(re.match(r'\d+',p)[0])<=65 or 105<=int(re.match(r'\d+',p)[0])<=117)and(i,'CA')in template];x=np.array([model[i,'CA']for i in fw]);y=np.array([template[i,'CA']for i in fw]);mx=x.mean(0);my=y.mean(0);u,s,v=np.linalg.svd((x-mx).T@(y-my));rot=u@np.diag([1,1,np.linalg.det(u@v)])@v;model={k:(x-mx)@rot+my for k,x in model.items()};model.update(template)
 for i,aa in enumerate(c['sequence']):
  if aa=='G':model.pop((i,'CB'),None);continue
  if (i,'N')in template or (i,'CB')not in model:
   a,b,cc=[model[i,n]for n in ['C','N','CA']];bc=(b-cc)/np.linalg.norm(b-cc);nn=np.cross(b-a,bc);nn/=np.linalg.norm(nn);model[i,'CB']=cc+1.522*(np.cos(1.927)*bc+np.sin(1.927)*np.cos(-2.143)*np.cross(nn,bc)-np.sin(1.927)*np.sin(-2.143)*nn)
 return model,template,member
def topology_with_bonds(top,c,extra):
 new=app.Topology();amap={};res=[]
 for chain in top.chains():
  cc=new.addChain(chain.id)
  for r in chain.residues():
   rr=new.addResidue(r.name,cc,r.id);res.append(rr)
   for a in r.atoms():amap[a]=new.addAtom(a.name,a.element,rr,a.id)
 for a,b in top.bonds():
  if a.name==b.name=='SG':continue
  new.addBond(amap[a],amap[b])
 index={p:i for i,p in enumerate(c['imgt_labels'])};assert c['sequence'][index['23']]==c['sequence'][index['104']]=='C'
 pairs=[(index['23'],index['104'])];others=[i for i,a in enumerate(c['sequence'])if a=='C'and i not in pairs[0]]
 if extra:assert len(others)==2;pairs.append(tuple(others))
 atoms={(r.index,a.name):a for r in new.residues()for a in r.atoms()}
 for i,j in pairs:new.addBond(atoms[i,'SG'],atoms[j,'SG'])
 return new,[(c['imgt_labels'][i],c['imgt_labels'][j])for i,j in pairs]
def run(task):
 c,condition,method,mode,extra=task;tag=f"{condition}_{method}_{mode}_{'extra'if extra else'canonical'}";folder=D/'refined'/c['id']/tag;folder.mkdir(parents=True,exist_ok=True);recordfile=folder/'record.json'
 if recordfile.exists()and json.loads(recordfile.read_text()).get('status')=='ok'and json.loads(recordfile.read_text()).get('setup_version')==3 and 'severe_heavy_clashes'in json.loads(recordfile.read_text()):return json.loads(recordfile.read_text())
 start=time.time();record={'id':c['id'],'instance':c['instance'],'framework_id':c['framework_id'],'condition':condition,'method':method,'mode':mode,'extra_bond':extra,'folder':str(folder.relative_to(ROOT)),'setup_version':3};seed=int(hashlib.sha256((c['id']+tag).encode()).hexdigest()[:8],16)%(2**31-1);random.seed(seed);np.random.seed(seed)
 try:
  initial,template,member=graft(c,condition,method);record['native_member']=member;(folder/'graft.pdb').write_text(pdb_text(initial,c));fixer=pdbfixer.PDBFixer(filename=str(folder/'graft.pdb'));fixer.findMissingResidues();assert not fixer.missingResidues;fixer.findMissingAtoms();fixer.addMissingAtoms(seed=seed);top,bonds=topology_with_bonds(fixer.topology,c,extra);ff=app.ForceField('amber14/protein.ff14SB.xml','implicit/obc2.xml');modeller=app.Modeller(top,fixer.positions);modeller.addHydrogens(ff,pH=7.0);system=ff.createSystem(modeller.topology,nonbondedMethod=app.NoCutoff,constraints=None,rigidWater=False);positions=np.array(modeller.positions.value_in_unit(unit.nanometer));topatoms=list(modeller.topology.atoms());bykey={(a.residue.index,a.name):a.index for a in topatoms};outside={i for i,p in enumerate(c['imgt_labels'])if not 105<=int(re.match(r'\d+',p)[0])<=117};loop=set(range(len(c['sequence'])))-outside;loopxyz=np.array([initial[i,n]for i in loop for n in BB if(i,n)in initial]);near={i for i in outside if any(np.linalg.norm(loopxyz-initial[i,n],axis=1).min()<=6 for n in BB if(i,n)in initial)}|{min(loop)-1,max(loop)+1}
  restraint=mm.CustomExternalForce('0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)');restraint.addGlobalParameter('k',10*4.184*100);[restraint.addPerParticleParameter(x)for x in ['x0','y0','z0']];fixed=[];flexible=[]
  # Restore every input backbone coordinate after missing-sidechain/H placement.
  for k,xyz in initial.items():positions[bykey[k]]=xyz*.1
  for a in topatoms:
   i=a.residue.index
   if a.name not in BB or i not in outside:continue
   if mode=='local'and i in near:restraint.addParticle(a.index,positions[a.index]);flexible.append(a.index)
   else:system.setParticleMass(a.index,0);fixed.append(a.index)
  system.addForce(restraint)
  # Natural protein residues have L C-alpha stereochemistry. Keep this invariant
  # during aggressive local minimization; do not derive the restraint from the target loop.
  volume='(x1-x2)*((y3-y2)*(z4-z2)-(z3-z2)*(y4-y2))-(y1-y2)*((x3-x2)*(z4-z2)-(z3-z2)*(x4-x2))+(z1-z2)*((x3-x2)*(y4-y2)-(y3-y2)*(x4-x2))'
  stereo=mm.CustomCompoundBondForce(4,'0.5*kchir*min(0,v-vmin)^2;v='+volume);stereo.addGlobalParameter('kchir',1e8);stereo.addGlobalParameter('vmin',.001)
  for i,aa in enumerate(c['sequence']):
   if aa!='G':stereo.addBond([bykey[i,n]for n in ['N','CA','C','CB']],[])
  system.addForce(stereo);integrator=mm.VerletIntegrator(.001*unit.picoseconds);platform=mm.Platform.getPlatformByName('CPU');context=mm.Context(system,integrator,platform,{'Threads':'2'});context.setPositions(positions);before=float(context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole));mm.LocalEnergyMinimizer.minimize(context,10.,1500);state=context.getState(getPositions=True,getEnergy=True,getForces=True);final=np.array(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer));energy=float(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole));assert np.isfinite(final).all()and np.isfinite(energy);drift=float(np.max(np.linalg.norm((final-positions)[fixed],axis=1))*10)if fixed else 0;assert drift<1e-6
  forces=np.array(state.getForces(asNumpy=True).value_in_unit(unit.kilojoules_per_mole/unit.nanometer));movable=[a.index for a in topatoms if a.index not in set(fixed)];rms_force=float(np.sqrt(np.mean(forces[movable]**2)));cn=[float(np.linalg.norm(final[bykey[i,'C']]-final[bykey[i+1,'N']])*10)for i in range(len(c['sequence'])-1)];loop_cn=[cn[i]for i in range(min(loop)-1,max(loop)+1)];provided=[bykey[k]for k in template if k in bykey];outdisp=np.linalg.norm((final-positions)[provided],axis=1)*10
  ss=[float(np.linalg.norm(final[bykey[c['imgt_labels'].index(a),'SG']]-final[bykey[c['imgt_labels'].index(b),'SG']])*10)for a,b in bonds]
  # Evaluate chirality against the corresponding initial, protein-template side chain configuration.
  flips=[];inverted=[];initial_inverted=[]
  for i,aa in enumerate(c['sequence']):
   if aa=='G':continue
   keys=[bykey[i,n]for n in ['N','CA','C','CB']];a0=positions[keys];a1=final[keys];v0=np.linalg.det(np.array([a0[0]-a0[1],a0[2]-a0[1],a0[3]-a0[1]]));v1=np.linalg.det(np.array([a1[0]-a1[1],a1[2]-a1[1],a1[3]-a1[1]]))
   if v0*v1<0:flips.append(i)
   if v0<=0:initial_inverted.append(i)
   if v1<=0:inverted.append(i)
  from scipy.spatial import cKDTree
  adjacency={a.index:set()for a in topatoms}
  for a,b in modeller.topology.bonds():adjacency[a.index].add(b.index);adjacency[b.index].add(a.index)
  heavy=[a.index for a in topatoms if a.element.symbol!='H'];near_pairs=cKDTree(final[heavy]).query_pairs(.15);clashes=[]
  for x,y in near_pairs:
   a,b=heavy[x],heavy[y];seen={a};front={a}
   for step in range(3):front=set().union(*(adjacency[k]for k in front))-seen if front else set();seen|=front
   if b not in seen:clashes.append([a,b,float(np.linalg.norm(final[a]-final[b])*10)])
  record['severe_heavy_clashes']=len(clashes);record['severe_clash_pairs']=clashes
  with open(folder/'refined.pdb','w')as f:app.PDBFile.writeFile(modeller.topology,state.getPositions(),f,keepIds=True)
  np.savez_compressed(folder/'coordinates.npz',indices=np.array([a.residue.index for a in topatoms]),names=np.array([a.name for a in topatoms]),xyz=final*10)
  record.update(status='ok',seconds=time.time()-start,seed=seed,disulfide_hypothesis=bonds,disulfide_distances=ss,initial_energy_kJmol=before,final_energy_kJmol=energy,movable_rms_force_kJmol_nm=rms_force,fixed_atoms=len(fixed),local_backbone_atoms=len(flexible),max_fixed_atom_drift_A=drift,provided_backbone_rms_movement_A=float(np.sqrt(np.mean(outdisp**2))),provided_backbone_max_movement_A=float(outdisp.max()),provided_backbone_atoms=len(provided),all_peptide_bond_min_A=min(cn),all_peptide_bond_max_A=max(cn),loop_peptide_bond_min_A=min(loop_cn),loop_peptide_bond_max_A=max(loop_cn),chirality_flips=flips,inverted_chiral_centers=inverted,initial_inverted_centers=initial_inverted,closure_ok=all(1.15<=x<=1.55 for x in loop_cn),topology_bonds_ok=all(1.85<=x<=2.25 for x in ss),versions={'openmm':mm.__version__})
  del context,integrator
 except Exception as e:record.update(status='error',error=repr(e),traceback=traceback.format_exc(),seconds=time.time()-start)
 recordfile.write_text(json.dumps(record,indent=2));return record
def main():
 from concurrent.futures import ProcessPoolExecutor,as_completed
 cases=[c for c in json.loads((HERE/'inputs/cases.json').read_text())['cases']if c['primary']];tasks=[(c,condition,method,mode,extra)for c in cases for condition in ['own','cross']for method in ['IgFold','NBB2']for mode in ['fixed','local']for extra in ([False,True]if c['sequence'].count('C')==4 else[False])]
 if '--smoke'in sys.argv:tasks=tasks[:2]
 results=[]
 with ProcessPoolExecutor(max_workers=4)as pool:
  for future in as_completed([pool.submit(run,t)for t in tasks]):
   r=future.result();results.append(r);print(time.strftime('%H:%M:%S'),len(results),'/',len(tasks),r['instance'],r['condition'],r['method'],r['mode'],'extra'if r['extra_bond']else'canonical',r['status'],r.get('error',''),round(r['seconds'],1),flush=True);(R/'refinement_progress.json').write_text(json.dumps({'done':len(results),'total':len(tasks),'cases':results},indent=2))
 (R/('refinement_smoke.json'if '--smoke'in sys.argv else'refinement_run.json')).write_text(json.dumps({'cases':results,'tasks':len(tasks),'protocol':'Amber ff14SB + OBC2; target sequence sidechains; canonical23-104; separate extra-bond hypothesis; fixed outside backbone versus local 6A neighbourhood with 10kcal/mol/A2 restraints; 1500-step cap'},indent=2))
if __name__=='__main__':main()
