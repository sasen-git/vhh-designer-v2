"""Build a portable visual report with embedded saved counts and provenance."""
import json
from pathlib import Path
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def read(name):return json.loads((HERE/name).read_text())
def main():
 v=read('study_validation_expanded.json');higher=read('higher_order_expanded.json')['results'];comparison=read('comparison.json');manifest=read('regeneration_manifest.json');follow=read('new_rule_followup_expanded.json')['results']
 new=[r for r in v['rules'] if r['corrected_candidate'] and not r['historical_strict_candidate'] and r['summary']['tier']=='cross-study supported']
 for r in new:r['followup']=next(x for x in follow if (x['family'],x['condition'],x['position'])==(r['family'],r['condition'],r['position']))
 lead=next(r for r in higher if r['variables']==['IMGT15=P','IMGT39=I','cdr1_charge bin 2'])
 case=next(c for c in json.loads((ROOT/'benchmarks/structure_comparison/cases.json').read_text())['cases'] if c['pdb_id']=='7ON5')
 data={'manifest':{k:manifest[k] for k in ['stats','bundles']} ,'length_transitions':manifest['transitions']['length'],'comparison':{k:{s:t for s,t in val.items() if s!='rules'} for k,val in comparison['comparisons'].items()},'tiers':v['corrected_candidate_tiers'],'sample':read('expanded_study_manifest.json'),'new':new,'higher':lead,'higher_followup':read('higher_signal_followup.json'),'case':case,'math_counts':{'selected':len(higher),'e_pass':sum(r['ebh_screen_proxy_units'] for r in higher),'robust':sum(r['robust_screen_pass'] for r in higher)}}
 text=(HERE/'report.template.html').read_text().replace('__DATA__',json.dumps(data,ensure_ascii=False).replace('</','<\\/'))
 (HERE/'report.html').write_text(text)
if __name__=='__main__':main()
