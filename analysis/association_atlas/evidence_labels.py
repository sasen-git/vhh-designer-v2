"""Shared display semantics: publication overlap is separate from local support."""
EVIDENCE_STYLES={
 'both':{'label':'Our data + literature','color':'#075BD8','shape':'circle','short':'Both','description':'The same relationship is reported in a paper and has a consistent direction in our data. Definitions and populations can differ; this is not independent functional confirmation.'},
 'data_led':{'label':'Data-led discovery','color':'#9925A8','shape':'diamond','short':'Our data','description':'The exact association was identified through our analysis; a matching published claim has not been established in this review. This does not prove scientific novelty.'},
 'literature_mixed':{'label':'Literature match; mixed in our data','color':'#BD3E14','shape':'triangle','short':'Mixed locally','description':'A published relationship was tested here, but its direction does not recur in every source.'},
 'reference':{'label':'Known germline motif','color':'#287A3E','shape':'square','short':'Reference match','description':'The exact sequence motif exists in an IMGT reference. That is a sequence match, not a paper confirming the conditional association.'},
 'related':{'label':'Related literature only','color':'#8B6500','shape':'triangle','short':'Related only','description':'Published work discusses the broader biology; it does not establish this exact association.'},
 'unchecked':{'label':'Exact literature match not assessed','color':'#68717D','shape':'circle','short':'Not assessed','description':'No exact literature classification is available. Unchecked does not mean novel.'},
 'exception':{'label':'Published exception','color':'#68717D','shape':'square','short':'Exception','description':'The source paper does not predict a universal negative relationship for this region.'}}

def classify(e):
 if e['id']=='initial_63':return 'both'
 if e['id']=='initial_41':return 'literature_mixed'
 if e['kind']=='literature check':
  if e['id']=='literature_fr4':return 'exception'
  return 'both' if all(v['raw_r']<0 for v in e['by_study'].values()) else 'literature_mixed'
 return {'candidate novelty':'data_led','reference encoded':'reference','related literature':'related'}.get(e['literature'],'unchecked')

def plain_label(e):
 special={'initial_63':'F42 is more common with long CDR3 loops','initial_8':'A24 is more common when position 25 is A','initial_44':'S68 ↔ glycine-poor CDR2 (≤5% G)','initial_41':'C55 ↔ cysteine-free CDR3 (inverse association)'}
 if e['id'] in special:return special[e['id']]
 if e['kind']=='literature check':
  reg=e['id'].replace('literature_','').upper();return f'Longer CDR3 ↔ lower {reg} charge' if reg!='FR4' else 'FR4 charge: a published exception'
 if e.get('neighborhood_followup'):
  name=next(iter(e['neighborhood_followup'].values()),None)
  import re
  positions=re.findall(r'IMGT(\d+)=([A-Z])',e['label']) or re.findall(r'(\d+)([A-Z])',e['label'])
  return ' / '.join(a+p for p,a in sorted(positions,key=lambda z:int(z[0])))+' association changes with CDR1 charge'
 if e['kind']=='rule':
  c=e['condition'];target=e['target'];family=e['family']
  if 'cdr3_end=' in c:return f"CDR3 ending {c.split('cdr3_end=')[-1]} → FR4 starts {target.split()[-1]} · {family}"
  return e['label'].replace('IMGT','position ')
 return e['label'].replace('IMGT','').replace('cdr1_aromatic_frac bin 3','aromatic-rich CDR1').replace(' × ',' ↔ ')
