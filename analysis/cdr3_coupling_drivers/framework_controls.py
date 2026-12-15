"""Match observed framework mismatch burden while holding study/ancestry/length."""
from common import *
import json
from Bio import Align
p=pd.read_parquet(N/'domains.parquet');raw=np.load(N/'raw.npz')['raw'];old=pd.read_parquet(N/'pair_features.parquet')
eligible=old.relation.eq(0)&old.same_study&old.same_VJ&old.distance.le(2)&old['null'].ge(0)
same_species=p.species.to_numpy()[old.a.to_numpy()]==p.species.to_numpy()[old.b.to_numpy()]
species_exclusions=int((eligible&~same_species).sum());eligible&=same_species
q=old[eligible].copy().reset_index(drop=True)
q['original_pair_row']=old.index[eligible].to_numpy()
group=codes(p,['study','V','J','species','cdr3_length']);order=p[p.single_programme].sort_values('id').drop_duplicates(['study','V','J','species','cdr3_length','node']).index.to_numpy();order=order[np.argsort(group[order],kind='stable')];count=np.bincount(group[order],minlength=group.max()+1);start=np.r_[0,count.cumsum()[:-1]]
maxlen=int(p.cdr3_length.max());c3=np.array(p.cdr3.to_numpy(),dtype=f'S{maxlen}').view('u1').reshape(len(p),-1)
a=q.a.to_numpy();b=q.b.to_numpy();ar=raw[a][:,FW];br=raw[b][:,FW];known=(ar>0)&(br>0)
ndiff=np.sum((ar!=br)&known,axis=1);ngap=np.sum((ar==0)!=(br==0),axis=1);nknown=known.sum(1);q['framework_mismatches']=ndiff
exact=p.framework_aa.to_numpy()[a]==p.framework_aa.to_numpy()[b];rng=np.random.default_rng(281132)
chosen=np.full(len(q),-1,np.int32);todo=np.arange(len(q));framework=p.framework_aa.to_numpy()
for attempt in range(256):
    if not len(todo):break
    g=group[b[todo]];candidate=order[start[g]+rng.integers(0,count[g])];cr=raw[candidate][:,FW];x=ar[todo];valid=(x>0)&(cr>0)
    ok=(np.sum((x!=cr)&valid,axis=1)==ndiff[todo])&(np.sum((x==0)!=(cr==0),axis=1)==ngap[todo])&(valid.sum(1)==nknown[todo])
    ok&=np.count_nonzero(c3[a[todo]]!=c3[candidate],axis=1)>=5
    ok&=(~exact[todo])|(framework[a[todo]]==framework[candidate])
    chosen[todo[ok]]=candidate[ok];todo=todo[~ok]
    if attempt in [0,15,63,255]:log(f'Framework-matched controls: {np.sum(chosen>=0):,}/{len(q):,} after {attempt+1} draws')
q['fw_null']=chosen;q['exact_framework_pair']=exact
al=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
valid=chosen>=0;c=np.maximum(chosen,0)
for loop in ['cdr1','cdr2']:
    s=p[loop].to_numpy()[a];t=p[loop].to_numpy()[c];v=np.array([100*(1+al.score(x,y)/max(len(x),len(y)))for x,y in zip(s,t)]);v[~valid]=np.nan;q['fw_null_'+loop+'_identity']=v
    v=100*(p[loop+'_length'].to_numpy()[a]==p[loop+'_length'].to_numpy()[c]).astype(float);v[~valid]=np.nan;q['fw_null_'+loop+'_length_match']=v
q.to_parquet(D/'framework_matched_pairs.parquet',index=False,compression='zstd')
rows=[]
for d,g in q[q.fw_null>=0].groupby('distance'):
    for variant,part,control in [('old_control_same_pairs',g,'null'),('framework_burden_matched',g,'fw_null'),('identical_framework_only',g[g.exact_framework_pair],'fw_null')]:
        for metric in ['cdr1_identity','cdr2_identity','cdr1_length_match','cdr2_length_match']:
            r,_=summarise(part,metric,control,'within');rows.append({'variant':variant,'distance':int(d),'metric':metric,**r})
for variant in sorted(set(x['variant']for x in rows)):
    rr=[x for x in rows if x['variant']==variant]
    for x,v in zip(rr,bh([x['p']for x in rr])):x['q_family']=float(v)
pd.DataFrame(rows).to_csv(R/'framework_matched_context.csv',index=False)
q['fw_bin']=pd.cut(q.framework_mismatches,[-1,0,2,5,10,100],labels=['0','1–2','3–5','6–10','11+']);q.groupby(['distance','fw_bin'],observed=True).agg(attempted=('a','size'),matched=('fw_null',lambda x:int((x>=0).sum())),exact_framework_pairs=('exact_framework_pair','sum')).to_csv(R/'framework_control_support.csv')
(R/'framework_control_audit.json').write_text(json.dumps({'attempted':len(q),'matched':int(valid.sum()),'excluded_differing_species_labels':species_exclusions,'draws':256,'matching':'exact framework mismatch count, numbered gap mismatch count, shared observed framework positions; identical framework string required when observed pair has it','controls':'same original study/V/J tie set/species/exact CDR3 length as both observed pair members, CDR3 Hamming distance >=5; one candidate per exact CDR3 context'},indent=2))
log(pd.DataFrame(rows).query('distance==1').to_string(index=False))
