"""Recompute reported quantities and enforce data/geometry invariants."""
from common import *
import json
from Bio.SVDSuperimposer import SVDSuperimposer
from scipy.stats import false_discovery_control
checks=[]
def check(name,condition,details=None):
    assert bool(condition),name
    checks.append({'check':name,'passed':True,'details':details})
p=pd.read_parquet(N/'domains.parquet');raw=np.load(N/'raw.npz')['raw'];q=pd.read_parquet(D/'framework_matched_pairs.parquet');f=q[q.fw_null>=0];a=f.a.to_numpy();b=f.b.to_numpy();c=f.fw_null.to_numpy()
check('Full-domain panel uniqueness',len(p)==673111 and p.sequence_aa.nunique()==len(p))
audit=json.loads((R/'framework_control_audit.json').read_text());check('Framework-control counts',len(q)==audit['attempted'] and len(f)==audit['matched'])
for col in ['study','species','V','J','cdr3_length']:
    v=p[col].to_numpy();check('All stricter controls match '+col,np.all(v[a]==v[c]) and np.all(v[a]==v[b]))
ar=raw[a][:,FW];br=raw[b][:,FW];cr=raw[c][:,FW]
def burden(x,y):
    both=(x>0)&(y>0)
    return np.column_stack([((x!=y)&both).sum(1),((x==0)!=(y==0)).sum(1),both.sum(1)])
check('All stricter controls have identical three-part framework burden',np.array_equal(burden(ar,br),burden(ar,cr)))
seq=p.cdr3.to_numpy();dist=np.array([sum(x!=y for x,y in zip(seq[i],seq[j]))for i,j in zip(a,c)])
check('Every distant control differs at >=5 CDR3 residues',np.all(dist>=5))
observed=np.array([sum(x!=y for x,y in zip(seq[i],seq[j]))for i,j in zip(a,b)])
check('Observed Hamming distance agrees with stored bucket',np.array_equal(observed,f.distance.to_numpy()))
v=p.framework_aa.to_numpy();exact=f.exact_framework_pair.to_numpy();check('Identical-framework condition enforced',np.all(v[a[exact]]==v[c[exact]]))
stored=pd.read_csv(R/'framework_matched_context.csv')
for _,r in stored.iterrows():
    h=f[f.distance==r.distance]
    if r.variant=='identical_framework_only':h=h[h.exact_framework_pair]
    ctrl='null'if r.variant=='old_control_same_pairs'else'fw_null';delta=h['near_'+r.metric]-h[ctrl+'_'+r.metric];g=h[['anchor_programme','partner_programme','component']].copy();g['delta']=delta;bl=g.groupby(['anchor_programme','partner_programme','component']).delta.mean();pg=bl.groupby('anchor_programme').mean();n=bl.groupby('anchor_programme').size();pg=pg[n>=20]
    check('Recomputed framework contrast '+str(r.distance)+' '+r.variant+' '+r.metric,np.isclose(pg.mean(),r.effect))
sub=pd.read_parquet(D/'substitutions.parquet');pred=pd.read_parquet(D/'held_out_predictions.parquet');metrics=pd.read_csv(R/'prediction_by_programme.csv')
for (pg,model),g in pred.groupby(['programme','model']):
    r=metrics[(metrics.programme==pg)&(metrics.model==model)].iloc[0];test=sub[sub.programme==pg];train=sub[(sub.programme!=pg)&(~sub.component.isin(test.component))]
    check('Held-out support / purging '+pg+' '+model,len(g)==len(test)==r.test_pairs and len(train)==r.train_pairs and not set(train.component)&set(test.component))
    check('Held-out rows / component weights '+pg+' '+model,set(g.pair_row)==set(test.index) and np.allclose(g.groupby('component').weight.sum(),1))
    w=g.weight.to_numpy();err=g.actual-g.prediction;mae=np.average(abs(err),weights=w);rmse=np.sqrt(np.average(err**2,weights=w));r2=1-np.sum(w*err**2)/np.sum(w*(g.actual-np.average(g.actual,weights=w))**2)
    check('Recomputed prediction metrics '+pg+' '+model,np.allclose([mae,rmse,r2],[r.mae,r.rmse,r.r2]))
ls=pd.read_csv(R/'paired_length_summary.csv')
for (distance,kind),g in ls.groupby(['distance','pair_type']):
    v=g.set_index('metric').effect
    check('Length partition '+str(distance)+' '+kind,np.isclose(v[['both_same','one_changed','opposing','same_direction']].sum(),100))
heat=pd.read_csv(R/'paired_length_change_heatmap.csv');check('Length heatmap normalization',np.allclose(heat.groupby('distance').frequency.sum(),1))
sites=pd.read_csv(R/'fixed_length_site_conservation.csv');strong=sites[(sites.programmes>=5)&(sites.presence>=.5)];check('No 95%-fixed well-supported site',len(strong)==366 and strong.mode_frequency.max()<.95)
check('Site frequencies and occupancies bounded',sites.mode_frequency.between(0,1).all()and sites.presence.between(0,1).all())
assoc=pd.read_csv(R/'driver_associations.csv')
for variant,g in assoc.groupby('variant'):check('Independent BH correction '+variant,np.allclose(false_discovery_control(g.p),g.q_driver_family))
g=assoc[(assoc.variant=='framework_adjusted')&(~assoc.predictor.str.startswith('framework'))];check('No primary CDR3 mutation predictor passes FDR',g.q_driver_family.min()>=.05)
# Independent weighted fixed-effect regression against explicit dummy columns.
rng=np.random.default_rng(7);x=rng.normal(size=(200,4));strata=np.repeat(np.arange(10),20);w=rng.uniform(.1,2,200);y=x@np.array([1.,-.4,.2,.9])+rng.normal(size=10)[strata]+rng.normal(size=200)*.2
beta,_=fit(x,y,strata,w);design=np.column_stack([x,np.eye(10)[strata]]);explicit=np.linalg.lstsq(design*np.sqrt(w[:,None]),y*np.sqrt(w),rcond=None)[0][:4];check('Weighted fixed-effect algebra matches explicit regression',np.allclose(beta,explicit))
s=pd.read_parquet(S/'domains.parquet');s=s[s.known_publication];e=pd.read_parquet(S/'partner_edges.parquet');e=e[e.instance.isin(s.instance)];check('Resolved-publication structure census',len(s)==563 and s.citation.nunique()==361)
check('CDR1 position 38 contacts CDR3 in every included structure',e[e.other_position.eq('38')].instance.nunique()==563)
check('CDR3 N2 contacts CDR1 in every included structure',e[e.cdr3_index.eq(1)&e.other_region.eq('CDR1')].instance.nunique()==563)
case=json.loads((R/'metal_switch_case.json').read_text());a=case['reference'];b=case['comparison'];check('Metal-switch sequence contrast',a['cdr1']==b['cdr1'] and a['cdr2']==b['cdr2'] and len(a['cdr3'])==len(b['cdr3'])==14 and [(i,x,y)for i,(x,y)in enumerate(zip(a['cdr3'],b['cdr3']))if x!=y]==[(5,'Q','E')])
ca={v['position']:np.array(v['xyz'])for v in a['trace']};cb={v['position']:np.array(v['xyz'])for v in b['trace']};fw=set(map(str,FW+1));common=sorted(set(ca)&set(cb)&fw);X=np.array([ca[k]for k in common]);Y=np.array([cb[k]for k in common]);sup=SVDSuperimposer();sup.set(X,Y);sup.run();check('Independent framework superposition',np.isclose(sup.get_rms(),case['metrics']['framework_CA_rmsd']))
for name,lo,hi in [('cdr1',27,38),('cdr2',56,65)]:
    labels=[k for k in set(ca)&set(cb)if lo<=int(''.join(x for x in k if x.isdigit()))<=hi];rms=np.sqrt(np.mean([np.sum((ca[k]-cb[k])**2)for k in labels]));check('Independent '+name+' coordinate RMSD',np.isclose(rms,case['metrics'][name+'_CA_rmsd']))
examples=json.loads((R/'structure_examples.json').read_text())
for ex in examples:
    labels={v['position']:v for v in ex['trace']}
    for loop in ['cdr1','cdr2','cdr3']:check('Observed sequence / coordinates '+ex['instance']+' '+loop,''.join(v['aa']for v in ex['trace']if v['region']==loop.upper())==ex[loop])
    check('Contact partners present '+ex['instance'],all(c['cdr3_position']in labels and c['other_position']in labels and c['distance']<=4.5 for c in ex['contacts']))
    check('Disulfide partners are cysteine '+ex['instance'],all(labels[v['a']]['aa']=='C'and labels[v['b']]['aa']=='C'for v in ex['bonds']))
(R/'verification.json').write_text(json.dumps({'passed':True,'checks':len(checks),'details':checks},indent=2));log(f'{len(checks)} independent recomputations / invariant checks passed')
