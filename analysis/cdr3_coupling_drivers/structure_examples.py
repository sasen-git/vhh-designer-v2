"""Real coordinate examples and the available matched structural pair census."""
from common import *
import json
from Bio import Align
d=pd.read_parquet(S/'domains.parquet');d=d[d.known_publication].reset_index(drop=True);wanted=set(d.instance);raw={}
for line in (S.parent/'experimental_structures.jsonl').open():
    r=json.loads(line)
    if r['instance']in wanted:raw[r['instance']]=r
fw=set(map(str,list(range(1,27))+list(range(39,56))+list(range(66,105))+list(range(118,129))))
align=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
rows=[]
for L,g in d.groupby('cdr3_length'):
    ix=g.index.to_numpy()
    for ii,a in enumerate(ix):
        for b in ix[:ii]:
            x=d.iloc[a];y=d.iloc[b];h=sum(s!=t for s,t in zip(x.cdr3,y.cdr3))
            if h>2:continue
            rx=raw[x.instance];ry=raw[y.instance];cx={v['position']:np.array(v['xyz'])for v in rx['ca_trace']};cy={v['position']:np.array(v['xyz'])for v in ry['ca_trace']};common=sorted(set(cx)&set(cy)&fw)
            if len(common)<70:continue
            X=np.array([cx[k]for k in common]);Y=np.array([cy[k]for k in common]);mu=X.mean(0);nu=Y.mean(0);u,s,vt=np.linalg.svd((X-mu).T@(Y-nu));rot=u@np.diag([1,1,np.linalg.det(u@vt)])@vt
            row={'instance_a':x.instance,'instance_b':y.instance,'length':int(L),'cdr3_hamming':h,'same_publication':x.citation==y.citation,'citation_a':x.citation,'citation_b':y.citation,'same_VJ':x.V_proxy==y.V_proxy and x.J_proxy==y.J_proxy,'framework_CA_rmsd':float(np.sqrt(np.mean(np.sum(((X-mu)@rot+nu-Y)**2,1))))}
            for loop,lo,hi in [('cdr1',27,38),('cdr2',56,65)]:
                labels=[k for k in set(cx)&set(cy)if lo<=int(''.join(v for v in k if v.isdigit()))<=hi];aa=x[loop];bb=y[loop];row[loop+'_edit_difference']=-100*align.score(aa,bb)/max(len(aa),len(bb));row[loop+'_length_delta']=len(bb)-len(aa);row[loop+'_shared_CA']=len(labels)
                if labels:row[loop+'_CA_rmsd']=float(np.sqrt(np.mean([np.sum(((cx[k]-mu)@rot+nu-cy[k])**2)for k in labels])))
            rows.append(row)
pd.DataFrame(rows).to_csv(R/'matched_experimental_structure_pairs.csv',index=False)
examples=[]
for criterion,label in [(d.instance.eq('pdb_00005ivn-A'),'FERG with an extra C55–CDR3 disulfide'),((d.cdr3_length==18)&d.n_extra_bonds.eq(0),'18-aa CDR3 without an extra disulfide'),((d.cdr3_length>=20)&d.framework_class.eq('detached'),'Long CDR3 with a framework-detached midpoint')]:
    choices=d[criterion].sort_values(['resolution','instance'])
    if not len(choices):continue
    r=raw[choices.iloc[0].instance];examples.append({'label':label,'instance':r['instance'],'pdb':r['pdb'],'chain':r['chain'],'citation':choices.iloc[0].citation,'cdr1':r['cdr1'],'cdr2':r['cdr2'],'cdr3':r['cdr3'],'hallmark':r['hallmark'],'resolution':r['resolution'],'trace':r['ca_trace'],'contacts':[e for e in r['nonlocal_contact_edges']if e['distance']<=4.5 and e['other_region']in ['CDR1','CDR2']],'bonds':r['bonds']})
(R/'structure_examples.json').write_text(json.dumps(examples,separators=(',',':')))
# A literature-documented metal-switch example. The coordinate contrast is
# confounded by ligand/state as well as Q/E sequence difference; never label it
# a causal CDR3 mutation experiment.
ref=raw['pdb_00004poy-A'];mobile=raw['pdb_00004ppt-A'];cx={v['position']:np.array(v['xyz'])for v in mobile['ca_trace']};cy={v['position']:np.array(v['xyz'])for v in ref['ca_trace']};shared=sorted(set(cx)&set(cy)&fw);X=np.array([cx[k]for k in shared]);Y=np.array([cy[k]for k in shared]);mu=X.mean(0);nu=Y.mean(0);u,s,vt=np.linalg.svd((X-mu).T@(Y-nu));rot=u@np.diag([1,1,np.linalg.det(u@vt)])@vt
case={'reference':{'pdb':'4POY','trace':ref['ca_trace'],'cdr1':ref['cdr1'],'cdr2':ref['cdr2'],'cdr3':ref['cdr3']},'comparison':{'pdb':'4PPT','trace':[{**v,'xyz':((np.array(v['xyz'])-mu)@rot+nu).tolist()}for v in mobile['ca_trace']],'cdr1':mobile['cdr1'],'cdr2':mobile['cdr2'],'cdr3':mobile['cdr3']},'metrics':next(r for r in rows if r['instance_a']=='pdb_00004ppt-A'and r['instance_b']=='pdb_00004poy-A'),'publication':'https://pubmed.ncbi.nlm.nih.gov/25143596/','interpretation':'Same CDR1/2 sequences, different conformations. Metal-bound vs other state and Q6E differ together; not an isolated mutation effect.'}
(R/'metal_switch_case.json').write_text(json.dumps(case,separators=(',',':')));log(f'{len(rows)} exact-length structural neighbour pairs, {len(examples)} coordinate examples and one documented metal-switch contrast')
