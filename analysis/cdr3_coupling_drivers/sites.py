"""Fixed-length site conservation separated from neighbour-specific matching."""
from common import *
import json
p=pd.read_parquet(N/'domains.parquet');raw=np.load(N/'raw.npz')['raw'];p['component']=np.load(N/'panel_components_r1.npy')[p.node.to_numpy()];p=p[p.single_programme&p.cdr3_length.ge(8)]
records=[];pgrecords=[]
for L,part in p.groupby('cdr3_length'):
    pgrows={}
    for pg,g in part.groupby('programme'):
        if g.component.nunique()<20:continue
        w=1/g.groupby('component').component.transform('size').to_numpy()
        for pos in POS:
            v=raw[g.index,pos-1];known=v>0;support=g.loc[known,'component'].nunique()
            if support<20:continue
            counts=np.bincount(v[known],weights=w[known],minlength=21)[1:];freq=counts/counts.sum();modal=int(np.argmax(freq));entropy=-np.sum(freq[freq>0]*np.log2(freq[freq>0]));presence=np.sum(w[known])/w.sum()
            row={'length':int(L),'position':int(pos),'programme':pg,'components':support,'presence':presence,'mode':AA[modal],'mode_frequency':float(freq[modal]),'entropy':float(entropy),'observed_residue_types':int(np.count_nonzero(counts))}
            pgrecords.append(row);pgrows.setdefault(int(pos),[]).append((freq,row))
    for pos,v in pgrows.items():
        ff=np.array([x[0]for x in v]);freq=ff.mean(0);order=np.argsort(-freq);mode=order[0];allmode=[x[1]['mode']for x in v]
        records.append({'length':int(L),'position':pos,'region':'CDR1'if pos<39 else'CDR2','programmes':len(v),'components':sum(x[1]['components']for x in v),'presence':np.mean([x[1]['presence']for x in v]),'mode':AA[mode],'mode_frequency':freq[mode],'minimum_programme_frequency':float(ff[:,mode].min()),'maximum_programme_frequency':float(ff[:,mode].max()),'same_modal_programmes':sum(x==AA[mode]for x in allmode),'top3':'; '.join(f'{AA[i]} {freq[i]:.1%}'for i in order[:3]),'entropy':float(-np.sum(freq[freq>0]*np.log2(freq[freq>0]))),'all_observed_fixed':bool(np.count_nonzero(freq)==1)})
pd.DataFrame(records).to_csv(R/'fixed_length_site_conservation.csv',index=False);pd.DataFrame(pgrecords).to_csv(R/'site_conservation_by_programme.csv',index=False)
log(f'Baseline site conservation: {len(records)} length × site cells')

# At every exact CDR3 length, quantify added site identity in near pairs versus
# both the original control and the stricter framework-burden control.
q=pd.read_parquet(D/'framework_matched_pairs.parquet');q=q[q.fw_null>=0].copy();records=[]
for d in [0,1,2]:
    f=q[q.distance==d];a=f.a.to_numpy();b=f.b.to_numpy();c=f.fw_null.to_numpy();old=f['null'].to_numpy()
    for pos in POS:
        known=(raw[a,pos-1]>0)&(raw[b,pos-1]>0)&(raw[c,pos-1]>0)&(raw[old,pos-1]>0)
        z=f.loc[known,['cdr3_length','anchor_programme','component']].copy();z['near']=100*(raw[a[known],pos-1]==raw[b[known],pos-1]);z['old_control']=100*(raw[a[known],pos-1]==raw[old[known],pos-1]);z['fw_control']=100*(raw[a[known],pos-1]==raw[c[known],pos-1]);z['delta']=z.near-z.fw_control
        block=z.groupby(['cdr3_length','anchor_programme','component'])[['near','old_control','fw_control','delta']].mean();pg=block.groupby(['cdr3_length','anchor_programme']).mean();n=block.groupby(['cdr3_length','anchor_programme']).size();pg=pg[n>=10].reset_index()
        for L,g in pg.groupby('cdr3_length'):
            r=programme_test(g.delta);records.append({'length':int(L),'distance':d,'position':int(pos),'near_match':g.near.mean(),'old_control_match':g.old_control.mean(),'framework_control_match':g.fw_control.mean(),**r})
for r,z in zip(records,bh([x['p']for x in records])):r['q_site_length_family']=float(z)
pd.DataFrame(records).to_csv(R/'fixed_length_site_excess.csv',index=False)
log(f'Framework-adjusted site matches: {len(records)} tests')
