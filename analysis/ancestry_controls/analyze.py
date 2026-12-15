"""Retrospective masked-reference controls; never changes designer bundles."""
import collections, csv, gzip, json, math, sys
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[1]
CACHE=ROOT/'.cache/ancestry_controls'; ATLAS=ROOT/'analysis/association_atlas'
MANIFEST=json.loads((ROOT/'analysis/pattern_discovery/data_manifest.json').read_text())
FEATURES=MANIFEST['features']; STUDIES=MANIFEST['known_studies']
AA='ACDEFGHIKLMNPQRSTVWY'; ENC={a:i+1 for i,a in enumerate(AA)}
HALL={42,49,50,52}

def refs():
    rows=json.loads((ATLAS/'references/translated.json').read_text())['functional_references']
    v=np.array([[ENC.get(a,0) for a in r['aa'][:104]] for r in rows],np.uint8)
    positions=np.array([p for p in range(1,105) if (p<=26 or 39<=p<=55 or p>=66) and np.all(v[:,p-1]>0)])
    path=next((ROOT/'.venv/lib').glob('python*/site-packages/antpack/vj_tools/consensus_data/alpaca_imgt_IGHJ_2025-03-14.fa.gz'))
    text=gzip.open(path,'rt').read(); jrows=[r.splitlines() for r in text.split('>')[1:]]
    # Library FASTA has a one-column offset for IGHJ5. Anchor the conserved FR4 W
    # explicitly: J length differences belong before W118, not inside FR4.
    tails=[]
    for r in jrows:
        seq=''.join(r[1:]).replace('-','');tail=seq[seq.index('W'):]
        assert tail.startswith('WG') and len(tail)<=11
        tails.append(tail.ljust(11,'-'))
    j=np.array([[ENC.get(a,0) for a in tail] for tail in tails],np.uint8)
    return v,positions,j,[r['name'] for r in rows],[r[0] for r in jrows]

def distances(x,ref,positions):
    d=np.zeros((len(x),len(ref)),np.uint8)
    for p in positions:
        observed=x[:,p-1,None];d+=((observed!=ref[None,:,p-1])&(observed>0)).astype(np.uint8)
    return d

def masked_v(x,ref,positions,base,mask):
    dist=base.copy(); used=np.setdiff1d(positions,list(mask))
    for p in set(mask)&set(positions):
        observed=x[:,p-1,None];dist-=((observed!=ref[None,:,p-1])&(observed>0)).astype(np.uint8)
    best=dist.min(axis=1);ties=dist==best[:,None]
    packed=np.ascontiguousarray(np.packbits(ties,axis=1));width=packed.shape[1]
    _,group=np.unique(packed.view('V'+str(width)).ravel(),return_inverse=True)
    observed=np.sum(x[:,used-1]>0,axis=1)
    return group,best,observed>=math.ceil(.9*len(used)),{'positions_used':used.tolist(),'unique_reference_fraction':float(np.mean(ties.sum(1)==1)),'median_mismatches':float(np.median(best))}

def j_groups(x,j):
    obs=x[:,117:128];dist=np.zeros((len(x),len(j)),np.uint8)
    for k in range(11):
        # Missing reference columns are not interpreted as observed mismatches.
        dist+=((obs[:,k,None]!=j[None,:,k])&(obs[:,k,None]>0)&(j[None,:,k]>0)).astype(np.uint8)
    # Use only positions occupied in every reference to avoid favouring short references.
    dist[:]=0
    common=np.flatnonzero(np.all(j>0,axis=0))
    for k in common:dist+=((obs[:,k,None]!=j[None,:,k])&(obs[:,k,None]>0)).astype(np.uint8)
    bits=np.packbits(dist==dist.min(1)[:,None],axis=1).ravel()
    _,groups=np.unique(bits,return_inverse=True)
    return groups,{'reference_fr4':[''.join(AA[a-1] if a else '-' for a in r) for r in j],'columns_used':(common+118).tolist()}

def keys(*arrays):
    # Factor each column; mixed-radix encoding avoids giant string arrays.
    result=np.zeros(len(arrays[0]),np.int64)
    for a in arrays:
        _,inv=np.unique(a,return_inverse=True);result=result*(int(inv.max())+1)+inv
    return result

def summarize(a,b,groups,keep):
    n=int(keep.sum());out={'available_n':n,'covered_n':0,'coverage':0.,'eligible_strata':0,'total_strata':0,'odds_ratio':None}
    if not n:return out
    _,inv=np.unique(groups[keep],return_inverse=True)
    ct=np.bincount(inv*4+a[keep].astype(int)*2+b[keep].astype(int),minlength=(int(inv.max())+1)*4).reshape(-1,4)
    out['total_strata']=len(ct);ct=ct[np.min(ct,axis=1)>=10];out['covered_n']=int(ct.sum());out['coverage']=out['covered_n']/n;out['eligible_strata']=len(ct)
    if not len(ct):return out
    log=np.log(ct[:,3])+np.log(ct[:,0])-np.log(ct[:,2])-np.log(ct[:,1]);var=(1/ct).sum(1);w=1/var
    mean=float(np.average(log,weights=w));se=float(1/np.sqrt(w.sum()));q=float(np.sum(w*(log-mean)**2))
    out.update(odds_ratio=math.exp(mean),log_or=mean,se_proxy=se,interval_proxy=[math.exp(mean-1.96*se),math.exp(mean+1.96*se)],heterogeneity_I2=max(0.,(q-len(ct)+1)/q) if q else 0.,positive_strata=int((log>0).sum()),cells_sum=ct.sum(0).tolist())
    return out

def near_representatives(cdr3,group,hashes):
    n=len(cdr3);parent=np.arange(n);sizes=np.ones(n,np.int64)
    def find(i):
        while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
        return i
    def union(a,b):
        a,b=find(a),find(b)
        if a!=b:
            if sizes[a]<sizes[b]:a,b=b,a
            parent[b]=a;sizes[a]+=sizes[b]
    order=np.argsort(group,kind='stable');bound=np.r_[0,np.flatnonzero(np.diff(group[order]))+1,n]
    for start,end in zip(bound[:-1],bound[1:]):
        seen={}
        for i in order[start:end]:
            seq=bytes(cdr3[i])
            for k in range(len(seq)):
                pat=seq[:k]+b'*'+seq[k+1:]
                if pat in seen:union(i,seen[pat])
                else:seen[pat]=i
    roots=np.array([find(i) for i in range(n)]);order=np.argsort(hashes,kind='stable');_,first=np.unique(roots[order],return_index=True);mask=np.zeros(n,bool);mask[order[first]]=True
    return mask,{'input_n':n,'components':int(mask.sum()),'largest_component':int(np.bincount(roots).max()),'fraction_retained':float(mask.mean())}

def specifications():
    entries=json.loads((ATLAS/'evidence_registry.json').read_text())['entries']; specs=[];inventory=[]
    for e in entries:
        if e['kind']!='rule':continue
        if any(p>=118 for p in e['positions']):
            inventory.append({'id':e['id'],'label':e['label'],'classification':'exact J-reference motif' if e['evidence_group']=='reference' else 'junction-linked; inheritance plausible','evidence_group':e['evidence_group'],'lift':e['lift'],'note':'Not separately identifiable from J inheritance with current amino-acid data; no adjusted-survival claim.'});continue
        p=e['positions'][0];specs.append({'id':e['id'],'label':e['plain_label'],'kind':'framework rule','family':e['family'],'condition':e['condition'],'p':p,'aa':e['target'].split()[-1],'mask':sorted(HALL|{p}),'direction':1,'evidence_group':e['evidence_group']})
    choices=json.loads((ROOT/'analysis/pattern_discovery/validation_results.json').read_text())['choices']
    for i,c in enumerate(choices):
        if not c['screen_pass']:continue
        e=next(e for e in entries if e['id']==f'initial_{i}');s={'id':e['id'],'label':e['plain_label'],'kind':c['kind'],'choice':c,'mask':sorted({c['p']}|({c['q']} if 'q' in c else set())),'direction':1 if c['discovery']['odds_ratio']>1 else -1,'evidence_group':e['evidence_group']};specs.append(s)
    return specs,inventory

def family(x,f):
    cys=f[:,[i for i,n in enumerate(FEATURES) if n.endswith('_cys')]].sum(1);out=np.full(len(x),'Other_VHH',dtype='U10')
    for aa in ['F','Y']:
        for k in [2,4]:out[(x[:,41]==ENC[aa])&((cys>=4)==(k==4))]=f'{aa}_C{k}'
    out[x[:,51]==ENC['W']]='VHH_W52';out[x[:,49]==ENC['L']]='VH_like';return out

def state_arrays(s,d,fam):
    x=d['X'];f=d['features'];valid=np.ones(len(x),bool)
    if s['kind']=='framework rule':
        p=s['p'];b=x[:,p-1]==ENC[s['aa']];valid=(fam==s['family'])&(x[:,p-1]>0);cond,value=s['condition'].split('=',1)
        if cond=='hallmarks':a=d['hallmark']==value.encode()
        elif cond=='cdr3[-1]':a=np.char.endswith(d['cdr3_end'],value.encode())
        elif cond=='cdr3_len':a=np.digitize(f[:,FEATURES.index('cdr3_len')],[8,14],right=True)==['short','medium','long'].index(value)
        elif cond=='cdr3_charge':
            q=np.rint(f[:,FEATURES.index('cdr3_charge')]+f[:,FEATURES.index('cdr3_his_frac')]*f[:,FEATURES.index('cdr3_len')]);a=np.where(q<=-2,0,np.where(q>=2,2,1))==['negative','neutral','positive'].index(value)
        elif cond=='cdr3_cys':a=np.minimum(f[:,FEATURES.index('cdr3_cys')],2)==['no_cys','one_cys','multi_cys'].index(value)
        else:raise ValueError(s)
    else:
        c=s['choice'];a=x[:,c['p']-1]==c['a'];valid=x[:,c['p']-1]>0
        if 'q' in c:b=x[:,c['q']-1]==c['b'];valid&=x[:,c['q']-1]>0
        else:
            name=c['feature'];region,feature=name.split('_',1);cuts={'charge':[-2,1],'cys':[0,1],'aromatic_frac':[.1,.25],'hydrophobic_frac':[.2,.4],'gly_frac':[.05,.15],'pro_frac':[0,.1]}.get(feature)
            if feature=='len':cuts={'cdr1':[6,8],'cdr2':[7,9],'cdr3':[8,14]}[region]
            b=(np.digitize(f[:,FEATURES.index(name)],cuts,right=True)+1)==c['b'];valid&=f[:,FEATURES.index(region+'_len')]>0
    return a,b,valid

def process_study(study,specs):
    path=CACHE/f'{study}_results.json'
    if path.exists():return json.loads(path.read_text())
    with np.load(ROOT/'.cache/rule_regeneration/studies'/f'{study}.npz') as z:d={k:z[k] for k in z.files}
    with np.load(CACHE/f'{study}_provenance.npz') as z:
        assert np.array_equal(z['seq_hash'],d['seq_hash']);cdr3=z['cdr3'];run=z['run']
    known=(run!='unrecovered')&(run!='ambiguous');x=d['X'];v,pos,j,vnames,jnames=refs();jgroup,jinfo=j_groups(x,j);fam=family(x,d['features'])
    clonefile=CACHE/f'{study}_near.npz'
    if clonefile.exists():
        with np.load(clonefile) as z:clone=z['mask'];cloneinfo=json.loads(str(z['stats']))
    else:
        mask,cloneinfo=near_representatives(cdr3[known],keys(run[known],jgroup[known]),d['seq_hash'][known]);clone=known.copy();clone[known]=mask;np.savez_compressed(clonefile,mask=clone,stats=json.dumps(cloneinfo))
    print(study,'near-CDR3 retained',cloneinfo,flush=True)
    base=distances(x,v,pos);out={'study':study,'n':len(x),'recovered_n':int(known.sum()),'clone':cloneinfo,'j_reference':jinfo,'tests':{}}
    for masktuple in sorted(set(tuple(s['mask']) for s in specs)):
        group,mismatch,vgood,info=masked_v(x,v,pos,base,masktuple);basic=keys(run,group,jgroup);strict=basic*4+np.digitize(mismatch,[3,6,10]);mask_specs=[s for s in specs if tuple(s['mask'])==masktuple]
        for s in mask_specs:
            a,b,valid=state_arrays(s,d,fam);ok=valid&known&vgood;bg=basic;sg=strict
            if s['kind']!='framework rule' and s['choice'].get('conditioning','study_and_hallmark')!='study_only':bg=keys(bg,d['hallmark']);sg=keys(sg,d['hallmark'])
            raw=summarize(a,b,np.zeros(len(x),int),valid&known)
            result={'raw':raw,'run_v_j':summarize(a,b,bg,ok),'strict':summarize(a,b,sg,ok),'near_clone':summarize(a,b,sg,ok&clone),'v_assignment':info,'valid_n':int(valid.sum()),'reference_coverage_n':int(ok.sum())}
            # The matched raw estimate distinguishes reweighting from loss of contrast.
            for mode,g,keep in [('strict',sg,ok),('near_clone',sg,ok&clone)]:
                if not keep.any():continue
                labels,inv=np.unique(g[keep],return_inverse=True);ct=np.bincount(inv*4+a[keep].astype(int)*2+b[keep].astype(int),minlength=len(labels)*4).reshape(-1,4);eligible=ct.min(1)>=10
                matched=np.zeros(len(x),bool);matched[keep]=eligible[inv];result[mode]['matched_raw']=summarize(a,b,np.zeros(len(x),int),matched)
            out['tests'][s['id']]=result
        print(study,'mask',masktuple,'done',len(out['tests']),flush=True)
    path.write_text(json.dumps(out,indent=2,allow_nan=False));return out

def rank_record(s,studies):
    row=dict(s);row['by_study']={st:r['tests'][s['id']] for st,r in studies.items()};summaries={}
    for mode in ['raw','run_v_j','strict','near_clone']:
        eligible=[(st,r[mode]) for st,r in row['by_study'].items() if r[mode]['odds_ratio'] is not None and r[mode]['covered_n']>=1000 and r[mode]['coverage']>=.05]
        vals=[s['direction']*math.log(r['odds_ratio']) for st,r in eligible];positive=sum(v>0 for v in vals);med=float(np.median(vals)) if vals else None
        summaries[mode]={'eligible_studies':len(vals),'same_direction':positive,'studies':[st for st,r in eligible],'median_directional_or':math.exp(med) if med is not None else None,'covered_n':sum(r['covered_n'] for st,r in eligible),'passes':bool(len(vals)>=3 and positive/len(vals)>=.8 and med>=math.log(1.5))}
    row['summary']=summaries;strict=summaries['strict'];near=summaries['near_clone'];passes=strict['passes'] and near['passes']
    if passes:status='survives proxy controls'
    elif min(strict['eligible_studies'],near['eligible_studies'])<3:status='insufficient comparable data'
    elif strict['same_direction']/strict['eligible_studies']<.8 or near['same_direction']/near['eligible_studies']<.8:status='direction varies after controls'
    else:status='weaker after controls'
    row['status']=status;row['rank_effect']=min(strict['median_directional_or'] or 0,near['median_directional_or'] or 0);row['potentially_new']=passes and s['evidence_group']!='both';return row

def main():
    specs,inventory=specifications();print('tests',len(specs),'junction inventory',len(inventory),flush=True)
    studies={s:process_study(s,specs) for s in STUDIES};rows=[rank_record(s,studies) for s in specs];rows.sort(key=lambda r:(r['status']!='survives proxy controls',-r['rank_effect']))
    counts=dict(collections.Counter(r['status'] for r in rows));out={'date':'2026-11-22','method':'Per-study run × target-masked framework-only V-reference × FR4-only J-reference groups, plus mismatch bins and near-CDR3 collapse. Retrospective amino-acid proxy controls; not true allele/donor/clone adjustment.','counts':counts,'tested':len(rows),'junction_inventory':inventory,'results':rows,'study_audits':{s:{k:v for k,v in r.items() if k!='tests'} for s,r in studies.items()},'ranking':'Original direction; >=3 studies; >=80% same direction; median directional OR >=1.5; each study >=1000 covered representatives and >=5% coverage; must pass both strict and near-CDR3 controls. Rank by lower of the two median directional ORs. No fresh significance claim.'}
    (HERE/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False));fields=['id','label','status','potentially_new','evidence_group','rank_effect','strict_studies','strict_direction','strict_OR','near_studies','near_direction','near_OR']
    with (HERE/'results.csv').open('w') as f:
        w=csv.DictWriter(f,fields);w.writeheader()
        for r in rows:
            row={k:r[k] for k in fields[:6]}
            for name,mode in [('strict','strict'),('near','near_clone')]:z=r['summary'][mode];row.update({name+'_studies':z['eligible_studies'],name+'_direction':z['same_direction'],name+'_OR':z['median_directional_or']})
            w.writerow(row)
    print('COMPLETE',counts,flush=True)

if __name__=='__main__':main()
