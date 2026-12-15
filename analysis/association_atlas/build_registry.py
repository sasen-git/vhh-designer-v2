"""Merge audited outputs without treating recurrence as functional confirmation."""
import collections,csv,hashlib,json,math,re,statistics
from pathlib import Path
import numpy as np
from evidence_labels import classify,plain_label,EVIDENCE_STYLES
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def read(p):return json.loads((ROOT/p).read_text())
def median(v):
 a=[float(x) for x in v if x is not None and math.isfinite(float(x))];return statistics.median(a) if a else None
SOURCES={
 'humanization2024':{'title':'Fernández-Quintero et al. 2024 · C55–CDR3 cysteine relationship','url':'https://onlinelibrary.wiley.com/doi/full/10.1002/pro.5176','scope':'Published noncanonical C55/CDR3 cysteine association and structural examples. Sequence co-occurrence alone does not verify a disulfide bond in each observed sequence.'},
 'length2025':{'title':'Zhang et al. 2025 · CDR3 length-dependent VHH patterns','url':'https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1647230/full','scope':'Sequence charge/length and germline-associated residue patterns. Comparisons here are directional transfer checks; population and repertoire overlap are unresolved.'},
 'types2024':{'title':'Wang et al. 2024 · Distinct types of VHHs in Alpaca','url':'https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2024.1447212/full','scope':'Published scaffold types and differing loop properties. Broad biological context does not validate every exact rule.'},
 'germline2023':{'title':'Germline usage and CDR-H3 conformation · 2023','url':'https://www.nature.com/articles/s42003-023-05241-y','scope':'Structural germline context; not an exact P15/I39/charge interaction claim.'},
 'imgt':{'title':'IMGT · alpaca V/J reference directory','url':'https://www.imgt.org/vquest/refseqh.html','scope':'Public germline sequences; direct motif encoding is inherited context, not proof of a beneficial mutation.'},
 'indi':{'title':'INDI · integrated nanobody database','url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC8728276/','scope':'Source heterogeneity and data origins.'}}

def entry(id,label,kind,status,lit='not assessed',sources=None,note=''):
 return {'id':id,'label':label,'kind':kind,'status':status,'literature':lit,'sources':sources or [],'note':note,'confidence':None,'lift':None,'effect':None,'metric':'','replicated':0,'eligible':0,'min_support':None,'by_study':{},'positions':[int(x) for x in re.findall(r'IMGT(\d+)',label)],'novel_method':False}

def main():
 rows=[];rules=read('analysis/rule_regeneration/study_validation_expanded.json');follow=read('analysis/rule_regeneration/new_rule_followup_expanded.json')['results'];germ=read('analysis/association_atlas/germline_results.json');first=read('analysis/pattern_discovery/evidence_summary.json')['patterns'];higher=read('analysis/rule_regeneration/higher_order_expanded.json')['results']
 for i,r in enumerate(rules['rules']):
  if not r['corrected_candidate'] or r['summary']['tier']!='cross-study supported':continue
  label=f"{r['family']} · {r['condition'].replace('family='+r['family']+' AND ','')} → {r['position']} {r['suggested_aa']}";e=entry('rule_'+str(i),label,'rule','rule-screen supported');e['family']=r['family'];e['condition']=r['condition'];e['target']=r['position']+' '+r['suggested_aa'];e['source_file']='../rule_regeneration/study_validation_expanded.json';e['by_study']=r['by_study'];s=r['summary'];e.update(confidence=s['median_frequency'],lift=s['median_lift'],effect=s['median_lift'],metric='lift',replicated=s['positive_studies'],eligible=s['eligible_studies']);vals=[v for v in r['by_study'].values() if v['eligible']];e['min_support']=min(v['n'] for v in vals);e['absolute_gain_pp']=median((v['frequency']-v['baseline_frequency'])*100 for v in vals);e['note']='Conditional rule frequency is descriptive confidence, not a probability the hypothesis is true. Lift uses the same-family baseline. No germline/lineage adjustment for this full rule set.'
  if r['rule_type']=='triplet':
   e['positions']=[118,119,120];e['literature']='related literature';e['sources']=['imgt'];e['note']+=' CDR3–FR4 junction association: J-gene inheritance is a plausible explanation.'
   end=r['condition'].split('cdr3_end=')[-1];pair=(end,r['suggested_aa']);encoded={('MDY','WGK'):'IGHJ7*01',('YDY','WGQ'):'IGHJ4*01',('FGS','WGQ'):'IGHJ6*01',('LDA','WGQ'):'IGHJ3*01',('LEV','WGQ'):'IGHJ2*01',('FEY','WGQ'):'IGHJ5*01'}
   if pair in encoded:e['literature']='reference encoded';e['note']+=' Exact six-residue motif occurs in '+encoded[pair]+'. This does not assign that J gene to every observed row.'
  elif r['condition'].startswith('hallmarks='):e.update(literature='related literature',sources=['types2024'],note=e['note']+' Scaffold-linked context is published; this exact conditional frequency has not been literature-matched.')
  for f in follow:
   if (r['family'],r['condition'],r['position'])==(f['family'],f['condition'],f['position']):
    e['followup']=f;e['note']+=f" Within-hallmark follow-up: {f['positive_adjusted_studies']}/{f['eligible_studies']} eligible studies retain positive direction."
    if f['positive_adjusted_studies']<f['eligible_studies']:e['status']='rule pass; control-sensitive'
  rows.append(e)
 for p in first:
  status='initial screen supported' if p['screen_pass'] and p['all_seven_studies_same_direction'] else 'source-dependent' if p['screen_pass'] else 'initial screen not passed';e=entry('initial_'+str(p['hypothesis']),p['label'],'pair',status);e['source_file']='../pattern_discovery/evidence_summary.json';e['by_study']={s:{'odds_ratio':v} for s,v in p['odds_ratios'].items()};e['details']=p;ovs=[v for v in p['odds_ratios'].values() if v is not None];e['eligible']=len(ovs);direction=np.sign(ovs[0]-1) if ovs else 0;e['replicated']=sum((v-1)*direction>0 for v in ovs);e['metric']='adjusted odds ratio';e['effect']=median(p['odds_ratios'].values());e['note']='Capped first-pass dataset. Adjusted odds ratios and displayed descriptive proportions have different estimands; inspect context. Exact pairs can share an inherited scaffold.'
  counts=[c for c in p['counts'] if c['context']==('FERG' if p['conditioning']=='study_and_hallmark' else 'all')];e['display_context']='FERG' if p['conditioning']=='study_and_hallmark' else 'all';e['confidence']=median(c['p_true'] for c in counts);e['min_support']=min(c['condition_true_denominator'] for c in counts);lifts=[]
  for c in counts:
   base=(c['condition_true_support']+c['condition_false_support'])/(c['condition_true_denominator']+c['condition_false_denominator']);lifts.append(c['p_true']/base if base and c['p_true'] is not None else None)
  e['lift']=median(lifts)
  if p['hypothesis']==63:e.update(literature='published relationship',sources=['length2025','types2024'],note=e['note']+' F42 and longer CDR3 association is reported; the exact bin and frequencies here are our operationalization.')
  elif p['hypothesis']==41:e.update(literature='published relationship',sources=['humanization2024'],note=e['note']+' C55–CDR3 cysteine pairing is published. The original comparison agrees in 6/7 studies; the new controlled comparison agrees in all five sufficiently supported studies. The original tested outcome is zero CDR3 cysteines, so OR below one corresponds to cysteine co-occurrence.')
  elif p['hypothesis']==44:e.update(literature='candidate novelty',note=e['note']+' Targeted searches did not establish an exact S68/glycine-poor CDR2 counterpart. This is candidate novelty, not proof of a novel mechanism.')
  elif p['hypothesis']==8:e.update(literature='candidate novelty',note=e['note']+' No exact 24A–25A association located in the targeted search; germline/clone explanations remain unresolved.')
  elif p['hypothesis']>=61:e.update(literature='related literature',sources=['types2024'])
  rows.append(e)
 for i,r in enumerate(higher):
  e=entry('higher_'+str(i),' × '.join(r['variables']),'higher-order','higher-order lead' if r['ebh_screen_proxy_units'] else 'higher-order not passed');e['source_file']='../rule_regeneration/higher_order_expanded.json';e['by_study']=r['by_study'];e['details']={k:v for k,v in r.items() if k!='by_study'};e['metric']='absolute highest-order log contrast';e['effect']=median(abs(v['theta']) for v in r['by_study'].values());e['information_bits']=median(v['connected_information_bits'] for v in r['by_study'].values());e['eligible']=7;e['replicated']=r['same_direction_studies'];e['min_support']=min(v['min_cell'] for v in r['by_study'].values());e['note']='None of the 160 higher-order candidates passed all effect-size, support and recurrence requirements. e-value diagnostics assume independent proxy units; no biological FDR guarantee. A three-way odds modulation is not ordinary rule lift.'
  if set(r['variables'])=={'IMGT15=P','IMGT39=I','cdr1_charge bin 2'}:e.update(literature='candidate novelty',sources=['germline2023','length2025'],note=e['note']+' Exact three-way statement not located in the targeted literature search. New follow-up attenuates one large source; other sources retain a signal. Background heterogeneity remains.',followup=germ['studies'])
  for name,by in germ['related'].items():
   expected=set(re.findall(r'(\d+)([A-Z])',name));actual=set(re.findall(r'IMGT(\d+)=([A-Z])',e['label']))
   if expected==actual and 'cdr1_charge bin 2' in e['label'] and r['order']==3:e['neighborhood_followup']=by;e['literature']='candidate novelty';e['note']+=' Exact local charge interaction was not located in the limited targeted search; scientific novelty is unproven.'
  rows.append(e)
 # Neighborhood combinations absent from the original 160 are new exploratory entries.
 for name,by in germ['related'].items():
  if any(e.get('neighborhood_followup')==by for e in rows):continue
  e=entry('neighbor_'+str(len(rows)),name,'higher-order','new exploratory follow-up','candidate novelty',note='New local combination examined in the six-pair neighborhood follow-up; no fresh confirmation set. Established log-linear method, not a new mathematical invention.');e['positions']=[int(x) for x in re.findall(r'(\d+)[A-Z]',name)];e['neighborhood_followup']=by;rows.append(e)
 for i,r in enumerate(read('analysis/pattern_discovery/regional_summary.json')['associations']):
  e=entry('regional_'+str(i),f"{r['region_a'].upper()} ↔ {r['region_b'].upper()} · {r['feature']}",'regional','consistent weak association' if r['same_sign_all_studies'] else 'source-dependent');e['by_study']={s:{'adjusted_r':v} for s,v in r['adjusted_by_study'].items()};e['effect']=median(r['adjusted_by_study'].values());e['metric']='adjusted correlation';e['eligible']=7;e['replicated']=max(sum(v>0 for v in r['adjusted_by_study'].values()),sum(v<0 for v in r['adjusted_by_study'].values()));e['note']='Length- and hallmark-adjusted regional association. Consistent sign alone does not imply a strong or useful effect. No directional mutation recommendation.';rows.append(e)
 for i,r in enumerate(read('analysis/pattern_discovery/validation_results.json')['higher_order']):
  aa='ACDEFGHIKLMNPQRSTVWY';e=entry('initial_higher_'+str(i),f"IMGT{r['p']}{aa[r['a']-1]} × IMGT{r['q']}{aa[r['b']-1]} × CDR3 length",'initial higher-order','initial higher-order not passed');e['by_study']=r['validation'];e['details']=r;e['metric']='held-study prediction gain bits';e['effect']=median(v['heldout_gain_bits_per_record'] for v in r['validation'].values());e['eligible']=2;e['replicated']=sum(v['heldout_gain_bits_per_record']>.005 and v['n']>=1000 and v['min_cell']>=10 for v in r['validation'].values());e['min_support']=min(v['min_cell'] for v in r['validation'].values());e['note']='Earlier pair-first screen of 15 triples. None met support and >0.005 bits transfer gain in both held studies. This is an unsuccessful local implementation check, not a refutation of maximum-entropy methods.';rows.append(e)
 for target in read('analysis/pattern_discovery/conditional_model_results.json')['targets']:
  m=target['models'];e=entry('model_'+str(target['position'])+target['aa'],f"CDR features → IMGT{target['position']}{target['aa']}",'predictive','predictive check');e['by_study']={s:{'cdr_gain_bits':m['framework']['validation'][s]['cross_entropy_bits']-m['framework_cdr']['validation'][s]['cross_entropy_bits'],'interaction_gain_bits':m['framework_cdr']['validation'][s]['cross_entropy_bits']-m['framework_cdr_interactions']['validation'][s]['cross_entropy_bits']} for s in m['framework']['validation']};e['metric']='prediction gain bits';e['effect']=median(v['cdr_gain_bits'] for v in e['by_study'].values());e['replicated']=sum(v['cdr_gain_bits']>0 for v in e['by_study'].values());e['eligible']=2;e['note']='Predicting residue identity, not folding. Five of six targets did not improve in both reserved studies. Detailed fits retained in the prior analysis.';rows.append(e)
 lit=read('analysis/association_atlas/literature_checks.json')
 for reg in ['fr1','cdr1','fr2','cdr2','fr3','cdr3','fr4']:
  by={r['study']:r for r in lit['results'] if r['region']==reg};e=entry('literature_'+reg,f'CDR3 length ↔ {reg.upper()} charge','literature check','literature transfer check','published relationship',['length2025']);e['by_study']=by;e['metric']='Pearson correlation';e['effect']=median(v['raw_r'] for v in by.values());e['eligible']=7;e['replicated']=sum(v['raw_r']<0 for v in by.values());e['note']=lit['status']+' Charge uses H=+0.1. FR4 is a published exception, and FR1 is an exception in Bactrian; neither is a universal negative prediction.';rows.append(e)
 # A transparent triage measure only for rules, where effect metrics are comparable.
 ancestry=read('analysis/ancestry_controls/results.json') if (ROOT/'analysis/ancestry_controls/results.json').exists() else None
 controlled={r['id']:r for r in ancestry['results']} if ancestry else {}
 for e in rows:
  if e['id'] in controlled:
   e['ancestry_status']=controlled[e['id']]['status'];e['note']=e['note'].replace('No germline/lineage adjustment for this full rule set.','Original unadjusted rule screen.');e['note']+=' Expanded retrospective ancestry-proxy follow-up: '+e['ancestry_status']+'. See After controls for estimates, retained populations and limitations.'
  elif e['kind']=='rule':e['note']=e['note'].replace('No germline/lineage adjustment for this full rule set.','Separated into the inherited-background inventory; no residual-association claim.')
  e['priority_score']=None
  if e['kind']=='rule':
   recurrence=e['replicated']/max(1,e['eligible']);effect=min(1,abs(math.log2(e['lift'])));support=min(1,math.log10(1+e['min_support'])/3);e['priority_components']={'recurrence':recurrence,'effect_capped_log2_lift':effect,'support_log10_scaled':support};e['priority_score']=round(100*recurrence*effect*support,1)
  e['evidence_group']=classify(e);e['plain_label']=plain_label(e)
  e['confidence_meaning']='Median per-study conditional frequency, where applicable; not statistical certainty.'
 case=next(c for c in read('benchmarks/structure_comparison/cases.json')['cases'] if c['pdb_id']=='7ON5');data={'evidence_styles':EVIDENCE_STYLES,'date':'2026-11-21','entries':rows,'sources':SOURCES,'germline':germ,'literature_checks':lit,'case':case,'run_metadata':read('analysis/association_atlas/references/run_metadata.json'),'reference':read('analysis/association_atlas/references/translated.json'),'counts':dict(collections.Counter(e['kind'] for e in rows)),'limitations':['Sequence associations, not experimentally confirmed folding benefits.','Study labels are reused; no fresh held-out replication in this follow-up.','AA similarity groups do not establish true germline alleles or biological clones.','No pattern is certified as completely novel; targeted searches support only candidate novelty.','No new mathematical invention is claimed. Our local workflow combines established methods.']}
 (HERE/'evidence_registry.json').write_text(json.dumps(data,indent=2,allow_nan=False,default=lambda x:x.item()));fields=['id','label','plain_label','evidence_group','kind','status','literature','confidence','lift','effect','metric','replicated','eligible','min_support','priority_score','note']
 with (HERE/'evidence_registry.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
 print('registry',len(rows),data['counts'])
if __name__=='__main__':main()
