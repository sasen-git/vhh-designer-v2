"""Experimental-coordinate triangulation; does not predict folding success."""
import json
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser
from scipy.spatial.distance import cdist
from matrices import FW
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent;BENCH=ROOT/'benchmarks/structure_comparison'

def main():
 cases=json.loads((BENCH/'cases.json').read_text())['cases'];seen=set();pair=[];cdr=[];ids=[]
 parser=MMCIFParser(QUIET=True,auth_chains=True,auth_residues=False)
 for case in cases:
  if case['domain_sequence'] in seen:continue
  seen.add(case['domain_sequence']);ids.append(case['pdb_id']);offset=case['sequence'].index(case['domain_sequence']);chain=parser.get_structure(case['pdb_id'],str(BENCH/'references'/f"{case['pdb_id']}.cif"))[0][case['auth_chain']]
  coords={};cdratoms=[]
  for r in chain:
   i=r.id[1]-1-offset
   if r.id[0]!=' ' or not 0<=i<len(case['domain_sequence']):continue
   label=case['imgt_labels'][i];base=int(''.join(c for c in label if c.isdigit()))
   atoms=np.asarray([a.coord for a in r if a.element not in ['H','D']])
   if 105<=base<=117:cdratoms.extend(atoms)
   if label.isdigit() and base in FW:coords[base]=atoms
  matrix=np.full((len(FW),len(FW)),np.nan);distance=np.full(len(FW),np.nan)
  for i,p in enumerate(FW):
   if p not in coords:continue
   if cdratoms:distance[i]=cdist(coords[p],cdratoms).min()
   for j,q in enumerate(FW):
    if q in coords:matrix[i,j]=cdist(coords[p],coords[q]).min()
  pair.append(matrix);cdr.append(distance)
 pair=np.stack(pair);cdr=np.stack(cdr);valid=np.isfinite(pair).sum(0);contact=np.divide(np.nansum(pair<=4.5,axis=0),valid,out=np.full(valid.shape,np.nan),where=valid>0)
 np.savez(HERE/'experimental_contacts.npz',positions=FW,structures=ids,min_heavyatom_distance=pair,contact_fraction_4p5A=contact,coverage=valid,cdr3_min_heavyatom_distance=cdr)
 np.savetxt(HERE/'framework_contact_fraction.csv',contact,delimiter=',',header=','.join(map(str,FW)),comments='')
 report={'unique_experimental_sequences':len(ids),'pdb_ids':ids,'metric':'minimum observed heavy-atom distance <=4.5 A; ignore immediate sequence neighbors when interpreting nonlocal contacts','cdr3_framework_contacts':[{'position':p,'observed':int(np.isfinite(cdr[:,i]).sum()),'fraction_within_4p5A':float(np.mean(cdr[np.isfinite(cdr[:,i]),i]<=4.5)) if np.isfinite(cdr[:,i]).any() else None} for i,p in enumerate(FW)],'limitations':'Selected small bound-structure set. Contact supports physical plausibility but does not prove epistasis or favorable mutation effects.'}
 (HERE/'contact_summary.json').write_text(json.dumps(report,indent=2)+'\n');print('Experimental contact map',len(ids),'unique sequences')
if __name__=='__main__':main()
