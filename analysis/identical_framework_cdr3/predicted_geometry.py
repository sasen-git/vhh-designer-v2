"""Coarse shape/contact bins from NBB2; calibration against actual structures."""
from common import *
import gemmi,re,itertools,collections
from scipy.spatial.distance import cdist,squareform
from scipy.cluster.hierarchy import linkage,fcluster
from Bio import Align
inputs=json.loads((R/'prediction_inputs.json').read_text())['cases'];runs={r['id']:r for r in json.loads((R/'prediction_run.json').read_text())['cases']};raw={}
for line in (S.parent/'experimental_structures.jsonl').open():
    r=json.loads(line);raw[r['instance']]=r
experimental=pd.read_parquet(D/'experimental_domains.parquet').set_index('instance');al=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
def structural_pair(trace_a,trace_b):
    ca={r['position']:np.array(r['xyz'])for r in trace_a};cb={r['position']:np.array(r['xyz'])for r in trace_b};labels=sorted(k for k in set(ca)&set(cb)if region(int(re.match(r'\d+',k)[0]))=='framework');X=np.array([ca[k]for k in labels]);Y=np.array([cb[k]for k in labels]);mu=X.mean(0);nu=Y.mean(0);u,s,vt=np.linalg.svd((X-mu).T@(Y-nu));rot=u@np.diag([1,1,np.linalg.det(u@vt)])@vt;A=np.array([r['xyz']for r in trace_a if r['region']=='CDR3']);B=np.array([r['xyz']for r in trace_b if r['region']=='CDR3']);return float(np.sqrt(np.mean(np.sum(((A-mu)@rot+nu-B)**2,1))))if len(A)==len(B)else np.nan,rot,mu,nu
def extract(case,member):
    path=D/'nbb2'/case['id']/f'model_{member}.pdb';st=gemmi.read_structure(str(path));res=list(st[0]['H']);seq=''.join(gemmi.find_tabulated_residue(r.name).one_letter_code for r in res);assert seq==case['sequence'];labels=case['imgt_labels'];bases=np.array([int(re.match(r'\d+',x)[0])for x in labels]);regions=[region(p)for p in bases];xyz=[];names=[];trace=[];sg={}
    for r,label,aa,reg in zip(res,labels,seq,regions):
        atoms=[a for a in r if a.element.name not in ['H','D']];xyz.append(np.array([[a.pos.x,a.pos.y,a.pos.z]for a in atoms]));names.append([a.name for a in atoms]);ca=next(a for a in atoms if a.name=='CA');trace.append({'position':label,'aa':aa,'region':reg,'xyz':[ca.pos.x,ca.pos.y,ca.pos.z]})
        if aa=='C':
            at=next((a for a in atoms if a.name=='SG'),None)
            if at:sg[label]=np.array([at.pos.x,at.pos.y,at.pos.z])
    ix=np.where(np.array(regions)=='CDR3')[0];L=len(ix);mid=abs(np.arange(L)-(L-1)/2)<=2;support={g:[]for g in ['framework','CDR1','CDR2']};edges=[];back={'N','CA','C','O','OXT'}
    for j,i in enumerate(ix):
        mins={g:1000. for g in support}
        for k,reg in enumerate(regions):
            if reg=='CDR3':continue
            dm=cdist(xyz[i],xyz[k]);u,v=np.unravel_index(dm.argmin(),dm.shape);dist=float(dm[u,v]);mins[reg]=min(mins[reg],dist)
            if dist<=4.5 and abs(i-k)>=4:
                aa,bb=seq[i],seq[k];qa=1 if aa in'KR'else-1 if aa in'DE'else 0;qb=1 if bb in'KR'else-1 if bb in'DE'else 0;kind='backbone–backbone'if names[i][u]in back and names[k][v]in back else'sidechain–sidechain'if names[i][u]not in back and names[k][v]not in back else'backbone–sidechain';edges.append({'cdr3_index':j,'cdr3_position':labels[i],'cdr3_aa':aa,'other_position':labels[k],'other_aa':bb,'other_region':reg,'distance':dist,'atom_contact_type':kind,'opposite_charge':qa*qb==-1})
        for reg in support:support[reg].append(mins[reg])
    summary={'id':case['id'],'member':member,'source':case['source'],'framework_id':case['framework_id'],'length':L}
    for reg in support:
        arr=np.array(support[reg]);summary[reg+'_mid_fraction']=float(np.mean(arr[mid]<=4.5));summary[reg+'_fraction']=float(np.mean(arr<=4.5))
    f=summary['framework_mid_fraction'];summary['framework_class']='contacting'if f>=.5 else'detached'if f==0 else'mixed'
    ca={r['position']:np.array(r['xyz'])for r in trace};c3=np.array([ca[labels[i]]for i in ix]);base=(ca['104']+ca['118'])/2;summary['reach']=float(np.linalg.norm(c3-base,axis=1).max());summary['radius_gyration']=float(np.sqrt(np.mean(np.sum((c3-c3.mean(0))**2,axis=1))));summary['contacts']=len(edges)
    bonds=[]
    for a,b in itertools.combinations(sg,2):
        d=float(np.linalg.norm(sg[a]-sg[b]))
        if 1.8<=d<=2.3:bonds.append({'a':a,'b':b,'distance':d})
    summary['extra_bonds']=sum({b['a'],b['b']}!={'23','104'}for b in bonds)
    return summary,{'trace':trace,'contacts':edges,'bonds':bonds}
rows=[];selected={};calibration=[]
for i,c in enumerate(inputs):
    run=runs[c['id']]
    if run['status']!='ok':continue
    members=[]
    for k in range(4):
        summary,coords=extract(c,k);summary['selected']=k==run['ranking'][0];rows.append(summary);members.append(summary)
        if summary['selected']:selected[c['id']]={**c,**summary,**coords}
    record=selected[c['id']];votes=collections.Counter(r['framework_class']for r in members);record['architecture_votes']=dict(votes);record['unanimous_architecture']=len(votes)==1;record['ensemble_reach_range']=max(r['reach']for r in members)-min(r['reach']for r in members);err=np.load(D/'nbb2'/c['id']/'error_estimates.npy');mask=np.array([region(int(re.match(r'\d+',x)[0]))=='CDR3'for x in c['imgt_labels']]);record['mean_cdr3_dispersion']=float(err[mask].mean())
    if c['source']=='experimental_calibration':
        exp=experimental.loc[c['instance']];rms,rot,mu,nu=structural_pair(record['trace'],raw[c['instance']]['ca_trace']);obs={e['other_position']for e in raw[c['instance']]['nonlocal_contact_edges']if e['distance']<=4.5};pred={e['other_position']for e in record['contacts']};calibration.append({'id':c['id'],'instance':c['instance'],'framework_id':c['framework_id'],'citation':exp.citation,'known_publication':bool(exp.known_publication),'cdr3_rmsd':rms,'observed_class':exp.framework_class,'predicted_class':record['framework_class'],'correct_class':exp.framework_class==record['framework_class'],'unanimous':record['unanimous_architecture'],'mean_dispersion':record['mean_cdr3_dispersion'],'observed_reach':exp.reach,'predicted_reach':record['reach'],'contact_site_jaccard':len(obs&pred)/len(obs|pred)})
    if(i+1)%40==0:log(f'Geometry extracted: {i+1}/{len(inputs)}')
pd.DataFrame(rows).to_csv(R/'predicted_ensemble_geometry.csv',index=False);pd.DataFrame(calibration).to_csv(R/'structure_calibration.csv',index=False)
(D/'predicted_coordinates.json').write_text(json.dumps(list(selected.values()),separators=(',',':')))
meta=pd.DataFrame([{k:v for k,v in r.items()if k not in ['trace','contacts','bonds','imgt_labels']}for r in selected.values()]);meta.to_parquet(D/'predicted_domains.parquet',index=False,compression='zstd');meta.drop(columns=['architecture_votes']).to_csv(R/'predicted_domain_summary.csv',index=False)
pairrows=[];buckets=[]
for (source,fw,L),g in meta.groupby(['source','framework_id','length']):
    ids=list(g.id);dist=np.zeros((len(ids),len(ids)))
    for ia,ib in itertools.combinations(range(len(ids)),2):
        a=selected[ids[ia]];b=selected[ids[ib]];rms,_,_,_=structural_pair(a['trace'],b['trace']);dist[ia,ib]=dist[ib,ia]=rms
        def fp(r):return{(e['other_position'],'N'+str(e['cdr3_index']+1)if e['cdr3_index']<3 else'C'+str(L-e['cdr3_index'])if e['cdr3_index']>=L-3 else'interior')for e in r['contacts']}
        x,y=fp(a),fp(b);pairrows.append({'id_a':a['id'],'id_b':b['id'],'framework_id':fw,'source':source,'length':L,'d1':int(-al.score(a['cdr1'],b['cdr1'])),'d2':int(-al.score(a['cdr2'],b['cdr2'])),'cdr3_difference':-100*al.score(a['cdr3'],b['cdr3'])/L,'shape_rmsd':rms,'contact_jaccard':len(x&y)/len(x|y),'same_architecture':a['framework_class']==b['framework_class'],'both_unanimous':a['unanimous_architecture']and b['unanimous_architecture'],'same_programme':a['programme']==b['programme']})
    if len(ids)<2:continue
    Z=linkage(squareform(dist),method='complete')
    for cutoff in [1.5,2.,3.]:
        labels=fcluster(Z,t=cutoff,criterion='distance')
        for seq,k in zip(ids,labels):buckets.append({'id':seq,'source':source,'framework_id':fw,'length':L,'threshold_angstrom':cutoff,'shape_bucket':fw[:12]+'_'+str(L)+'_'+str(k)})
pd.DataFrame(pairrows).to_csv(R/'predicted_exact_framework_pairs.csv',index=False);pd.DataFrame(buckets).to_csv(R/'predicted_shape_buckets.csv',index=False)
cal=pd.DataFrame(calibration);summary={'predicted_domains':len(meta),'repertoire_domains':int(meta.source.eq('repertoire').sum()),'repertoire_frameworks':meta[meta.source=='repertoire'].framework_id.nunique(),'unanimous_architecture_domains':int(meta.unanimous_architecture.sum()),'experimental_calibration':len(cal),'experimental_frameworks':cal.framework_id.nunique(),'class_accuracy':cal.correct_class.mean(),'class_accuracy_unanimous':cal[cal.unanimous].correct_class.mean(),'calibration_cdr3_rmsd_median':cal.cdr3_rmsd.median(),'calibration_contact_site_jaccard_mean':cal.contact_site_jaccard.mean(),'experimental_training_overlap_audited':False,'interpretation':'Calibration set is selected and may overlap model training. Predictions are exploratory; four-model agreement is not probability of correctness.'}
(R/'prediction_geometry_audit.json').write_text(json.dumps(summary,indent=2));log(summary)
