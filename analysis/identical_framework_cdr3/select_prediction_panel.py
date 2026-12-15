"""Freeze a bounded modelling panel without selecting by CDR3 identity/shape."""
from common import *
from Bio import Align
import antpack,re
p=pd.read_parquet(D/'panel.parquet');p=p[p.single_programme].copy();al=Align.PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
eligible=p.groupby('framework_id').agg(domains=('id','size'),programmes=('programme','nunique'),cdr1=('cdr1','nunique'),cdr2=('cdr2','nunique'));eligible=eligible.query('domains>=12 and cdr1>=3 and cdr2>=3').sort_values(['programmes','domains'],ascending=[False,False]).head(20);chosen={};selection=[]
for fw in eligible.index:
    g=p[p.framework_id==fw];L=g.groupby('cdr3_length').size().sort_values(ascending=False).index[0];gl=g[g.cdr3_length==L]
    for fixed,other in [('cdr2','cdr1'),('cdr1','cdr2')]:
        stats=gl.groupby(fixed).agg(contexts=(other,'nunique'),domains=('id','size'));stats=stats[stats.contexts>=2].sort_values(['contexts','domains'],ascending=False)
        if not len(stats):continue
        state=stats.index[0];part=gl[gl[fixed]==state];anchor=part.sort_values('id').iloc[0][other];contexts=sorted(part[other].unique(),key=lambda s:(-al.score(anchor,s)/max(len(anchor),len(s)),-al.score(anchor,s),s))[:4]
        for context in contexts:
            for _,r in part[part[other]==context].sort_values('id').head(2).iterrows():
                chosen[r.id]={'id':r.id,'sequence':r.sequence_aa,'framework_id':fw,'framework_key':r.framework_key,'cdr1':r.cdr1,'cdr2':r.cdr2,'cdr3':r.cdr3,'study':r.study,'programme':r.programme,'source':'repertoire'};selection.append({'id':r.id,'framework_id':fw,'fixed_loop':fixed,'fixed_sequence':state,'variable_sequence':context,'chosen_cdr3_length':int(L)})
s=pd.read_parquet(D/'experimental_domains.parquet');s=s[~s.instance.str.startswith('pdb_00009g13-')].copy();counts=s.groupby('framework_id').size();repeated=s[s.framework_id.isin(counts[counts>1].index)]
for _,r in repeated.iterrows():
    chosen[r.sequence_id]={'id':r.sequence_id,'sequence':r.sequence,'framework_id':r.framework_id,'framework_key':r.framework_key,'cdr1':r.cdr1,'cdr2':r.cdr2,'cdr3':r.cdr3,'study':r.citation,'programme':r.citation,'source':'experimental_calibration','instance':r.instance}
ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');excluded=[]
for key,r in list(chosen.items()):
    a=ann.analyze_seq(r['sequence']);seq,labels,_,_=ann.trim_alignment(r['sequence'],a);loops=[''.join(aa for aa,label in zip(seq,labels)if lo<=int(re.match(r'\d+',label)[0])<=hi)for lo,hi in [(27,38),(56,65),(105,117)]]
    if seq!=r['sequence']or loops!=[r['cdr1'],r['cdr2'],r['cdr3']]:excluded.append(key);del chosen[key];continue
    r['imgt_labels']=labels
payload={'selection':'20 exact frameworks with >=12 panel domains and >=3 distinct sequences of each other loop, ranked by programme coverage then domain count; modal exact CDR3 length; largest varying fixed-loop bin in each hierarchy; four nearest variable-loop contexts to min-hash anchor; <=2 min-hash domains/context. No CDR3 identity or predicted outcome used. Plus all members of repeated experimental framework groups for calibration.','cases':list(chosen.values()),'exclusions':excluded,'frameworks_attempted':list(eligible.index),'model':'NanoBodyBuilder2 four pretrained members, native dispersion-based selection, CPU, no external refinement; preserve all four models for architecture uncertainty'}
(R/'prediction_inputs.json').write_text(json.dumps(payload,indent=2));pd.DataFrame(selection).to_csv(R/'prediction_selection.csv',index=False);log({k:sum(r['source']==k for r in chosen.values())for k in ['repertoire','experimental_calibration']});log(f'{len(chosen)} total, {len(excluded)} annotation exclusions')
