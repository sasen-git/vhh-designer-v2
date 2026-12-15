"""Direct experimental base geometry and secondary topology overlap checks."""
import json,sys
from pathlib import Path
import numpy as np,pandas as pd,antpack
from Bio.PDB.vectors import Vector,calc_angle,calc_dihedral
from stats import fit,codes,adjust_p
ROOT=Path(__file__).resolve().parents[2];H=Path(__file__).resolve().parent;R=H/'results';D=ROOT/'data_library/derived/compatibility-followup-20261130'
def dump(p,o):Path(p).write_text(json.dumps(o,indent=2,default=lambda v:v.item()if isinstance(v,np.generic) else v.tolist(),allow_nan=False)+'\n')
def main():
    d=pd.read_parquet(D/'structures.parquet');raw={r['instance']:r for r in map(json.loads,open(ROOT/'data_library/derived/cdr3-support-v1/experimental_structures.jsonl'))}
    imgt=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');aho=antpack.SingleChainAnnotator(chains=['H'],scheme='aho');rows=[]
    for r in d.itertuples():
        s,ip,_,_=imgt.trim_alignment(r.sequence,imgt.analyze_seq(r.sequence));ss,ap,_,_=aho.trim_alignment(r.sequence,aho.analyze_seq(r.sequence));assert s==ss
        cross=dict(zip(ap,ip));positions=[cross.get(str(p))for p in [136,137,138,139]]
        trace={p['position']:p['xyz']for p in raw[r.instance]['ca_trace']}
        if any(p not in trace for p in positions):continue
        v=[Vector(trace[p])for p in positions];alpha=float(np.degrees(calc_dihedral(*v)));tau=float(np.degrees(calc_angle(*v[:3])))
        label='kinked base'if 0<alpha<120 and 85<tau<130 else'extended base'if alpha< -100 and 100<tau<145 else'other base'
        extra=[b for b in raw[r.instance]['bonds']if set([b['a'],b['b']])!={'23','104'}]
        c55=any('55'in[b['a'],b['b']]and 'CDR3'in[b['region_a'],b['region_b']]for b in extra)
        c1=any(set([b['region_a'],b['region_b']])=={'CDR1','CDR3'}for b in extra)
        topo='both anchors'if c55 and c1 else'C55–CDR3'if c55 else'CDR1–CDR3'if c1 else'other extra'if extra else'no extra detected'
        rows.append(dict(instance=r.instance,alpha=alpha,tau=tau,base_geometry=label,angle_imgt_positions='|'.join(positions),observed_topology=topo))
    q=d.merge(pd.DataFrame(rows),on='instance',validate='one_to_one');q['cluster']=q.citation;q['length2']=q.cdr3_length**2
    q.to_parquet(D/'geometry.parquet',index=False)
    columns=['instance','hallmark','cdr3_length','species','citation','alpha','tau','base_geometry','angle_imgt_positions','observed_topology','framework_mid_fraction','reach','near_clean']
    q[columns].to_csv(R/'experimental_geometry.csv',index=False)
    pd.crosstab(q[q.near_clean].base_geometry,q[q.near_clean].framework_class).to_csv(R/'base_vs_midpoint_geometry.csv')
    results=[]
    obs=pd.read_parquet(D/'contact_observations.parquet');obs=obs.merge(q[['instance','base_geometry']],on='instance',validate='many_to_one')
    for site in [57,66]:
        z=obs[(obs.site==site)&obs.cutoff.eq(4.5)&obs.near_clean].copy()
        nuisance=np.column_stack([z[['mismatch_surface','J_mismatches']].to_numpy(float),pd.get_dummies(z[['species','V_surface','J_surface','aa','base_geometry']],dtype=float).to_numpy()])
        for y in ['any_contact','partner_count','partner_fraction']:
            rr=fit(z.length4,z[y],codes(z,['citation']),z.citation,nuisance);results.append(dict(kind='base_adjusted_surface',label=f'{site}:{y}',**rr))
    for comparison in ['C55 vs none','CDR1 vs none','C55 vs CDR1']:
        a,b=('C55–CDR3','no extra detected')if comparison=='C55 vs none' else('CDR1–CDR3','no extra detected')if comparison=='CDR1 vs none' else('C55–CDR3','CDR1–CDR3')
        z=q[q.near_clean&q.observed_topology.isin([a,b])].copy();z['target']=z.observed_topology.eq(a).astype(int)
        for y in ['framework_mid_fraction','reach']:
            rr=fit(z.target,z[y],codes(z,['citation','species','V_surface','J_surface']),z.citation,z[['cdr3_length','length2','mismatch_surface','J_mismatches']].to_numpy())
            results.append(dict(kind='topology_architecture',label=comparison+':'+y,**rr))
    for r,p in zip(results,adjust_p([r['p']for r in results])):r['q_secondary12']=float(p)
    dump(R/'geometry_results.json',results);pd.DataFrame([{k:v for k,v in r.items()if not isinstance(v,(dict,list))}for r in results]).to_csv(R/'geometry_results.csv',index=False)
    print('Measured',len(q),'experimental base geometries; mapping',q.angle_imgt_positions.value_counts().to_dict(),flush=True)
    print(pd.DataFrame([{k:r.get(k)for k in ['label','effect','n','clusters','p','q_secondary12']}for r in results]).to_string(index=False))
if __name__=='__main__':main()
