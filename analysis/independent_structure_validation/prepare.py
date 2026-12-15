from common import *
original=json.loads((OLD/'prediction_inputs.json').read_text());cases=[];excluded=[]
for c in original['cases']:
 if c.get('instance')=='pdb_00009g13-A':excluded.append({**c,'reason':'Synthetic-library H3-2, excluded at user request; additionally a VHH-swapped dimer.'})
 else:cases.append(c)
assert len(cases)==157 and len(excluded)==1
payload={'scope':'Frozen prior 158-case panel minus synthetic H3-2/9G13. No additional sequences modelled.','old_inputs_sha256':sha(OLD/'prediction_inputs.json'),'cases':cases,'excluded':excluded,'synthetic_provenance_sources':['https://pmc.ncbi.nlm.nih.gov/articles/PMC11713117/','https://pmc.ncbi.nlm.nih.gov/articles/PMC11965310/'],'gate':'No expansion of prediction or designer scores before independent-predictor/training audit and decisive experimental validation.'}
(I/'cases.json').write_text(json.dumps(payload,indent=2));pd.DataFrame([{'id':c['id'],'source':c['source'],'instance':c.get('instance',''),'sequence':c['sequence'],'framework_id':c['framework_id']}for c in cases]).to_csv(R/'frozen_cases.csv',index=False)
(R/'exclusions.json').write_text(json.dumps(excluded,indent=2));log({'included':len(cases),'excluded':len(excluded)})
