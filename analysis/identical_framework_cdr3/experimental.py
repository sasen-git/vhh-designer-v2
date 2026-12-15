"""Structure-first grouping inside exact full framework segments."""
from common import *
import antpack,re,itertools
from Bio import Align
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
s=pd.read_parquet(S/'domains.parquet')
# Synthetic-library H3-2 / VHH-swapped assembly: excluded from active analysis.
s=s[~s.instance.str.startswith('pdb_00009g13-')].copy();wanted=set(s.instance);raw={}
for line in (S.parent/'experimental_structures.jsonl').open():
    r=json.loads(line)
    if r['instance']in wanted:raw[r['instance']]=r
ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');rows=[]
for r in s.to_dict('records'):
    result=ann.analyze_seq(r['sequence']);seq,labels,_,_=ann.trim_alignment(r['sequence'],result);assert seq==r['sequence'];base=[int(re.match(r'\d+',x)[0])for x in labels];parts=[''.join(a for a,p in zip(seq,base)if lo<=p<=hi)for lo,hi in [(1,26),(39,55),(66,104),(118,128)]];key='|'.join(parts);r['framework_key']=key;r['framework_id']=fw_id(key);r['sequence_id']=hashlib.sha256(seq.encode()).hexdigest();r['numbered_labels']=labels;rows.append(r)
s=pd.DataFrame(rows);s.to_parquet(D/'experimental_domains.parquet',index=False,compression='zstd');al=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
def compare(a,b):
    x=raw[a.instance];y=raw[b.instance];ca={r['position']:np.array(r['xyz'])for r in x['ca_trace']};cb={r['position']:np.array(r['xyz'])for r in y['ca_trace']};labels=sorted(k for k in set(ca)&set(cb)if region(int(re.match(r'\d+',k)[0]))=='framework');X=np.array([ca[k]for k in labels]);Y=np.array([cb[k]for k in labels]);mu=X.mean(0);nu=Y.mean(0);u,sv,vt=np.linalg.svd((X-mu).T@(Y-nu));rot=u@np.diag([1,1,np.linalg.det(u@vt)])@vt
    def rms(X,Y):return float(np.sqrt(np.mean(np.sum(((X-mu)@rot+nu-Y)**2,axis=1))))
    out={'instance_a':a.instance,'instance_b':b.instance,'framework_id':a.framework_id,'n_shared_framework_ca':len(labels),'framework_rmsd':rms(X,Y),'same_publication':a.citation==b.citation,'both_known_publication':bool(a.known_publication and b.known_publication),'length_a':a.cdr3_length,'length_b':b.cdr3_length,'same_length':a.cdr3_length==b.cdr3_length,'d1':int(-al.score(a.cdr1,b.cdr1)),'d2':int(-al.score(a.cdr2,b.cdr2)),'cdr3_difference':float(-100*al.score(a.cdr3,b.cdr3)/max(len(a.cdr3),len(b.cdr3))),'framework_class_a':a.framework_class,'framework_class_b':b.framework_class,'same_midpoint_class':a.framework_class==b.framework_class,'topology_a':a.topology,'topology_b':b.topology,'reach_difference':abs(a.reach-b.reach)}
    for name in ['CDR1','CDR2','CDR3']:
        lab=[k for k in set(ca)&set(cb)if region(int(re.match(r'\d+',k)[0]))==name];out[name.lower()+'_shared_numbered_rmsd']=rms(np.array([ca[k]for k in lab]),np.array([cb[k]for k in lab]))if lab else np.nan
    if a.cdr3_length==b.cdr3_length:
        xx=np.array([r['xyz']for r in x['ca_trace']if r['region']=='CDR3']);yy=np.array([r['xyz']for r in y['ca_trace']if r['region']=='CDR3']);out['cdr3_shape_rmsd']=rms(xx,yy)
    else:out['cdr3_shape_rmsd']=np.nan
    # Contact fingerprints ignore partner AA identity and CDR3 sequence. They
    # retain outside IMGT sites, with CDR3 positions grouped into end/interior zones.
    def edges(r):
        L=len(r['cdr3']);return {(e['other_position'],'N'+str(e['cdr3_index']+1)if e['cdr3_index']<3 else'C'+str(L-e['cdr3_index'])if e['cdr3_index']>=L-3 else'interior')for e in r['nonlocal_contact_edges']if e['distance']<=4.5}
    ex,ey=edges(x),edges(y);out['contact_jaccard']=len(ex&ey)/len(ex|ey)if ex|ey else 1.;return out,rot,mu,nu
pairs=[];examplepairs=[]
for fw,g in s.groupby('framework_id'):
    for a,b in itertools.combinations(g.itertuples(),2):
        r,rot,mu,nu=compare(a,b);pairs.append(r)
        examplepairs.append({**r,'cdr1_a':a.cdr1,'cdr1_b':b.cdr1,'cdr2_a':a.cdr2,'cdr2_b':b.cdr2,'cdr3_a':a.cdr3,'cdr3_b':b.cdr3,'citation_a':a.citation,'citation_b':b.citation,'trace_a':[{**v,'xyz':((np.array(v['xyz'])-mu)@rot+nu).tolist()}for v in raw[a.instance]['ca_trace']],'trace_b':raw[b.instance]['ca_trace'],'contacts_a':[e for e in raw[a.instance]['nonlocal_contact_edges']if e['distance']<=4.5],'contacts_b':[e for e in raw[b.instance]['nonlocal_contact_edges']if e['distance']<=4.5],'bonds_a':raw[a.instance]['bonds'],'bonds_b':raw[b.instance]['bonds']})
pairs=pd.DataFrame(pairs);pairs.to_csv(R/'experimental_exact_framework_pairs.csv',index=False)
shape=[]
for (fw,L),g in s.groupby(['framework_id','cdr3_length']):
    if len(g)<2:continue
    instances=list(g.instance);matrix=np.zeros((len(g),len(g)));ix={x:i for i,x in enumerate(instances)}
    for r in pairs[pairs.framework_id.eq(fw)&pairs.same_length&(pairs.length_a==L)].itertuples():matrix[ix[r.instance_a],ix[r.instance_b]]=matrix[ix[r.instance_b],ix[r.instance_a]]=r.cdr3_shape_rmsd
    Z=linkage(squareform(matrix),method='complete')
    for cutoff in [1.5,2.,3.]:
        labels=fcluster(Z,t=cutoff,criterion='distance')
        for inst,k in zip(instances,labels):shape.append({'instance':inst,'framework_id':fw,'length':int(L),'threshold_angstrom':cutoff,'shape_bucket':fw[:12]+'_'+str(L)+'_'+str(k)})
pd.DataFrame(shape).to_csv(R/'experimental_shape_buckets.csv',index=False)
# Choose concrete matched examples by observed framework/loop relationships,
# retaining all pairs in the underlying JSON, including weak/discordant ones.
(R/'experimental_pair_examples.json').write_text(json.dumps(examplepairs,separators=(',',':'),default=lambda x:None if isinstance(x,float)and not np.isfinite(x)else x).replace('NaN','null'))
counts=s.groupby('framework_id').size();known=s[s.known_publication].groupby('framework_id').size();audit={'experimental_domains':len(s),'frameworks':s.framework_id.nunique(),'repeated_frameworks':int((counts>1).sum()),'domains_in_repeated_frameworks':int(counts[counts>1].sum()),'pairs':len(pairs),'pairs_both_known_publications':int(pairs.both_known_publication.sum()),'pairs_with_identical_cdr1':int(pairs.d1.eq(0).sum()),'pairs_with_identical_cdr2':int(pairs.d2.eq(0).sum()),'pairs_with_both_identical':int((pairs.d1.eq(0)&pairs.d2.eq(0)).sum()),'known_publication_repeated_frameworks':int((known>1).sum())}
(R/'experimental_audit.json').write_text(json.dumps(audit,indent=2));log(audit);log(pairs.sort_values('cdr3_shape_rmsd',ascending=False).head(12).to_string(index=False))
