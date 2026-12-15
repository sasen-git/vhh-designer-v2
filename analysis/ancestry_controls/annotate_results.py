"""Add provenance interpretation without changing any numerical estimates."""
import json,csv
from pathlib import Path
import numpy as np
from analyze import refs,FEATURES,ENC,AA,HERE,state_arrays,family

def reference_joint_states(spec, data, families):
    a,b,valid=state_arrays(spec,data,families)
    if spec['kind']=='framework rule':
        # V references lack the recombined CDR3. Do not turn its missing
        # cysteines into zero and thereby assign an F_C2/F_C4 scaffold family.
        # This inventory checks the V-encoded hallmark/outcome states only.
        valid=data['X'][:,spec['p']-1]>0
    return valid&a&(b if spec['direction']>0 else ~b)

def main():
    p=HERE/'results.json';d=json.loads(p.read_text());v,pos,j,names,jn=refs()
    x=np.zeros((len(v),128),np.uint8);x[:,:104]=v;features=np.zeros((len(v),len(FEATURES)),np.float32)
    for reg,lo,hi in [('fr1',1,26),('cdr1',27,38),('fr2',39,55),('cdr2',56,65),('fr3',66,104)]:
        seq=x[:,lo-1:hi];length=(seq>0).sum(1);features[:,FEATURES.index(reg+'_len')]=length
        for field,chars in [('cys','C'),('gly_frac','G'),('aromatic_frac','FWY')]:
            n=np.isin(seq,[ENC[a] for a in chars]).sum(1);features[:,FEATURES.index(reg+'_'+field)]=n/np.maximum(length,1) if field.endswith('frac') else n
    fake={'X':x,'features':features,'hallmark':np.array([''.join(AA[a-1] if a else '-' for a in row) for row in x[:,[41,48,49,51]]],dtype='S4'),'cdr3_end':np.full(len(v),b'',dtype='S3')};fam=family(x,features)
    labels={'initial_64':'Q49 + short CDR2 (≤7 residues)','initial_65':'V42 + aromatic-rich CDR1 (>25% F/W/Y)','initial_61':'L52 + short CDR2 (≤7 residues)','initial_44':'S68 + glycine-poor CDR2 (≤5% G)','initial_62':'Y42 + short CDR2 (≤7 residues)','initial_8':'A24 + A25','initial_41':'C55 + cysteine-containing CDR3','initial_63':'F42 + long CDR3 (≥15 residues)'}
    for r in d['results']:
        r['display_label']=labels.get(r['id'],r['label']);r['reference_compatible']=None;r['reference_matches']=[]
        c=r.get('choice',{});can_check=r['kind']=='framework rule' and r['condition'].startswith('hallmarks=') or r['kind']!='framework rule' and not c.get('feature','').startswith('cdr3')
        r['reference_scope']='Tested residue/loop states encoded in V; complete CDR3 is not available.'
        if r['kind']=='framework rule':r['reference_scope']='Hallmark plus outcome residue only. This does not test the complete scaffold-family condition: V references lack CDR3 cysteines.'
        if can_check:
            mask=reference_joint_states(r,fake,fam);r['reference_matches']=[name for name,m in zip(names,mask) if m];r['reference_compatible']=bool(mask.any())
        r['novelty_note']='Exact published counterpart not established; germline compatibility and residual confounding remain possible. Candidate novelty only.'
        r['literature_links']=[]
        if r['id']=='initial_41':
            r['evidence_group']='both';r['potentially_new']=False;r['novelty_note']='Published C55–CDR3 cysteine relationship, with matching direction in five sufficiently supported adjusted studies. Sequence co-occurrence does not verify a disulfide bond in each row.';r['literature_links']=['https://onlinelibrary.wiley.com/doi/full/10.1002/pro.5176']
        elif r['id']=='initial_63':
            r['potentially_new']=False;r['novelty_note']='Published F42/long-CDR3 relationship; not a novel biological association.';r['literature_links']=['https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1647230/full']
        elif r['id'] in ['initial_8','initial_44']:
            r['evidence_group']='data_led'
        if r['id']=='initial_41':
            r['display_effect_direction']=-1;r['display_effect_note']='Original test was C55 versus zero CDR3 cysteines. The displayed association complements that outcome: C55 versus at least one CDR3 cysteine. ORs and intervals are reciprocated.'
        else:r['display_effect_direction']=1;r['display_effect_note']='Odds ratios use the original tested binary states.'
    d['potentially_new_count']=sum(r['potentially_new'] for r in d['results']);p.write_text(json.dumps(d,indent=2,allow_nan=False))
    with (HERE/'results.csv').open() as f:reader=csv.DictReader(f);fields=[k for k in reader.fieldnames if k not in ['display_label','reference_compatible','reference_match_count']];csvrows=list(reader)
    lookup={r['id']:r for r in d['results']}
    for row in csvrows:
        e=lookup[row['id']]
        for k in ['potentially_new','evidence_group']:row[k]=e[k]
        row.update(display_label=e['display_label'],reference_compatible=e['reference_compatible'],reference_match_count=len(e['reference_matches']))
    with (HERE/'results.csv').open('w') as f:
        w=csv.DictWriter(f,fields+['display_label','reference_compatible','reference_match_count']);w.writeheader();w.writerows(csvrows)
    print('Potentially new surviving candidates',d['potentially_new_count']);print('Survivors with co-encoded V states',[(r['id'],len(r['reference_matches'])) for r in d['results'] if r['status']=='survives proxy controls'])

if __name__=='__main__':main()
