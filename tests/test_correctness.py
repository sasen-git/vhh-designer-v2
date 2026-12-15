import copy
import csv
import json
import math
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from analysis import annotate_shards as annotation
from analysis import unified_analyzer as analysis
from vhh_designer import designer as d

ROOT = Path(__file__).resolve().parents[1]
CASES = json.loads((ROOT / 'benchmarks/nanobodybuilder2/cases.json').read_text())
RULES = str(ROOT / 'analysis/analysis_rules_v7.json')
ARCHETYPES = str(ROOT / 'analysis/analysis_vernier_archetypes_v7.json')


def candidate(index=0):
    seq = CASES[index]['domain_sequence']
    c = d.extract_cdrs_fixed(seq)
    return d.VHHCandidate(id=f'reference_{index}', rank=0, sequence=seq,
        framework_source='original', family='F_C2',
        **{field: getattr(c, field) for field in ('cdr1','cdr2','cdr3','fr1','fr2','fr3','fr4')},
        imgt_positions=c.imgt_numbered.positions, design_track='track4', track='Track 4')


@pytest.mark.parametrize('index', [0, 1])
def test_full_sequence_numbering_and_graft(index):
    c = d.extract_cdrs_fixed(CASES[index]['sequence'])
    assert c.imgt_numbered.sequence == CASES[index]['domain_sequence']
    assert ''.join(c.imgt_numbered.positions.values()) == c.imgt_numbered.sequence
    generator = d.CandidateGenerator(RULES, ARCHETYPES)
    for scaffold in ('universal', 'original'):
        args = ['fixture', c, 'F_C2', [], 'fixture', 0, 'fixture', 'F_C2']
        built = (generator._build_universal_candidate(*args) if scaffold == 'universal'
                 else generator._build_original_candidate(*args, c.imgt_numbered.positions))
        assert ''.join(built.imgt_positions.values()) == built.sequence
        assert built.cdr3 == c.cdr3
        assert built.imgt_positions[118] == built.fr4[0]
        assert d.extract_cdrs_fixed(built.sequence).cdr3 == c.cdr3


def test_annotation_insertions_and_pipeline_schema(tmp_path, monkeypatch):
    c = candidate(1)
    mapping = c.imgt_positions
    numbered = [(d.parse_imgt_position(str(p)), aa) for p, aa in mapping.items()]
    fake = SimpleNamespace(anarci=lambda inputs, **kwargs: ([[(numbered, 0, len(c.sequence)-1)] for _ in inputs], [], []))
    monkeypatch.setitem(sys.modules, 'anarci', fake)
    monkeypatch.setattr(annotation, 'HAVE_ANARCI', True)
    monkeypatch.setattr(annotation, 'anarci', fake.anarci)
    result = annotation.anarci_imgt_numbering([c.sequence], ncpu=1)[0]
    assert annotation.slice_region(result, 105, 117) == c.cdr3
    assert len(annotation.slice_region(result, 105, 117)) == 17
    shard = tmp_path / 'input.npz'
    np.savez(shard, aa_v_full=np.array([c.sequence, c.sequence]), family=np.array(['STALE','STALE']))
    annotation.process_npz_shard(str(shard), str(tmp_path), True, 16, 1, 16, True, True, progress='off')
    with (tmp_path/'input.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert rows[0]['family'] != 'STALE'
    assert rows[0]['cdr3'] == c.cdr3
    assert all(f'imgt_{i}' in rows[0] for i in range(1,27))
    assert analysis.passes_truncation_filter({p: rows[0].get(f'imgt_{p}', '-') for p in range(1,129)})
    run_analyzer([tmp_path/'input.csv'], tmp_path/'out')
    assert summary(tmp_path/'out')['used'] == 2


@pytest.mark.parametrize('cdr', ['AR', 'ACR', 'ACCR'])
def test_feature_schema(cdr):
    emitted = analysis.categorize_cdr3(cdr)
    assert all(emitted[k] == v for k, v in d.get_cdr3_features(cdr).items())


def test_family_rules_do_not_cross_families():
    engine = d.CDRConditionalRules(RULES)
    features = d.get_cdr3_features('AAAAAAAAAI')
    f = engine.get_matching_rules(features, family='F_C2')
    w = engine.get_matching_rules(features, family='VHH_W52')
    assert f[87]['aa'] == 'V'
    assert w[87]['aa'] == 'L'
    with pytest.raises(ValueError):
        engine.get_matching_rules(features)


def test_triplet_rules_are_scored():
    engine = d.MultiFamilyProbabilisticScorer(RULES, ARCHETYPES)
    engine.rules_by_family = {'F_C2': [{'family':'F_C2','rule_type':'triplet',
        'condition':'family=F_C2 AND cdr3_end=ABC','suggested_aa':'WGQ','confidence':.9}]}
    good = engine.compute_rule_compliance({118:'W',119:'G',120:'Q'}, 'F_C2', {'cdr3_end':'ABC'})
    bad = engine.compute_rule_compliance({118:'W',119:'G',120:'R'}, 'F_C2', {'cdr3_end':'ABC'})
    assert good[:4] == (1.,1,1,1)
    assert bad[:4] == (0.,0,1,1)
    assert not engine._condition_applies('unrecognized=anything','FERG',{})


def scorer():
    s = d.CombinedScorer(RULES, ARCHETYPES, use_esm2=False, use_esmfold=False)
    s.use_esm2 = True
    s.esm2_weight, s.rule_weight = .5, .5
    return s


def test_batch_invariance_and_parent_scores():
    s = scorer()
    lead = candidate(); lead.is_lead = True
    second = candidate(1)
    s.esm2_scorer = SimpleNamespace(score_batch=lambda seqs, **kwargs: [(2.,math.exp(2)),(3.,math.exp(3))])
    s.score_candidates([lead, second], d.get_cdr3_features(lead.cdr3))
    original = lead.scoring.combined_score
    assert lead.scoring.esm2_loss == 2.
    assert original != 999.
    s.esm2_scorer = SimpleNamespace(score_batch=lambda seqs, **kwargs: [(2.,math.exp(2))])
    s.score_candidates([lead], d.get_cdr3_features(lead.cdr3))
    assert lead.scoring.combined_score == original


def test_missing_scores_cannot_be_ranked(monkeypatch):
    s = scorer()
    s.esm2_scorer = SimpleNamespace(score_batch=lambda *args, **kwargs: [(float('nan'),float('nan'))])
    with pytest.raises(RuntimeError, match='ranking stopped'):
        s.score_candidates([candidate()], {})
    patch = d.exposed_hydrophobic_patch_from_pdb('not a pdb','AAA',[1])
    assert patch['status'] == 'failed' and math.isnan(patch['patch_score'])
    assert d.json_safe({'score':float('nan')}) == {'score':None}
    monkeypatch.setattr(d, 'TORCH_AVAILABLE', False)
    with pytest.raises(RuntimeError, match='unavailable'):
        d.CombinedScorer(RULES, ARCHETYPES, use_esm2=True, use_esmfold=False)


def test_failed_fold_or_missing_patch_stops_ranking():
    for response in ({'status':'failed','plddt_scores':[]},
                     {'status':'ok','plddt_scores':[80.]*len(candidate().sequence)}):
        s=d.CombinedScorer(RULES, ARCHETYPES, use_esm2=False, use_esmfold=False)
        s.use_esmfold=True; s.use_patch=True
        s.esmfold_predictor=SimpleNamespace(predict_plddt=lambda seq:response)
        with pytest.raises(RuntimeError):
            s.score_candidates([candidate()],{})


def test_plddt_parser_keeps_insertion_and_chain_identifiers():
    def atom(serial,chain,resnum,ins,score):
        return f'ATOM  {serial:5d}  CA  ALA {chain}{resnum:4d}{ins}   {0.:8.3f}{0.:8.3f}{0.:8.3f}{1.:6.2f}{score:6.2f}           C'
    pdb='\n'.join([atom(1,'A',111,' ',70),atom(2,'A',111,'A',80),atom(3,'B',111,' ',90)])
    assert d.parse_residue_plddt_from_pdb(pdb)==[70.,80.,90.]


@pytest.mark.parametrize('hallmarks', [['FERG']*40, ['FERG']*39+['YERL'], ['FERG']*20+['YERL']*20])
def test_selection_fills_focused_and_imbalanced_panels(hallmarks):
    pool=[]
    for i,hm in enumerate(hallmarks):
        c=candidate(); c.id=str(i); c.hallmarks=hm
        c.imgt_positions.update(dict(zip((42,49,50,52), hm)))
        c.scoring.combined_score=i/100
        pool.append(c)
    selected=d.select_with_track_quotas(pool,20)
    assert len(selected)==20
    assert len({id(c) for c in selected})==20


def make_csv(path, reverse=False, count=2):
    c=candidate()
    row={'aa_v_full':c.sequence,'cdr3':c.cdr3, **{f'imgt_{p}':aa for p,aa in c.imgt_positions.items() if isinstance(p,int)}}
    fields=list(row)
    if reverse: fields.reverse()
    with path.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=fields); writer.writeheader()
        writer.writerows([row]*count)


def run_analyzer(inputs, output, *extra, check=True):
    cmd=[sys.executable,str(ROOT/'analysis/unified_analyzer.py'),'--csv',*[str(p) for p in inputs],
         '--output',str(output),'--no-date-folder','--no-legacy-pickles',*extra]
    result=subprocess.run(cmd,cwd=ROOT,capture_output=True,text=True)
    if check: assert result.returncode==0, result.stdout+result.stderr
    return result


def summary(output):
    data=json.loads((output/'analysis_summary_v7.json').read_text())
    return data['metadata']


def test_resume_and_reordered_headers(tmp_path):
    first=tmp_path/'a.csv'; second=tmp_path/'b.csv'
    make_csv(first); make_csv(second,reverse=True)
    out=tmp_path/'out'
    run_analyzer([first,second],out)
    before=(out/'analysis_rules_v7.json').read_bytes()
    data=summary(out)
    assert data['used']==4
    run_analyzer([first,second],out,'--resume')
    assert summary(out)['used']==4
    assert before==(out/'analysis_rules_v7.json').read_bytes()
    second.write_text(second.read_text().replace('WGME','WGMA'))
    rejected=run_analyzer([first,second],out,'--resume',check=False)
    assert rejected.returncode!=0 and 'Checkpoint inputs' in rejected.stderr


def test_mi_reservoir_gaps_and_family_confounding():
    a=analysis.MIAnalyzer([42,49],10,seed=42)
    b=analysis.MIAnalyzer([42,49],10,seed=42)
    for i in range(100):
        for obj in (a,b): obj.add({42:'A' if i<20 else 'C',49:'C'}, 'F_C2')
    assert a._data==b._data and a.n_seen==100 and a.n_added==10
    assert any(row[0]==a._aa_to_idx['C'] for row in a._data)
    c=analysis.MIAnalyzer([42,49],100)
    for _ in range(20):
        c.add({42:'A',49:'A'},'family_a'); c.add({42:'C',49:'C'},'family_b')
        c.add({42:'-',49:'-'},'family_a')
    assert c.compute_mi()==[]


def test_triplet_minimum_is_winning_support():
    t=analysis.TripletAnalyzer()
    for _ in range(35): t.update('F_C2','AAAA','WGQGTL')
    for _ in range(15): t.update('F_C2','AAAA','WGRGTL')
    assert t.extract_rules(250,.7,0)==[]
    for _ in range(215): t.update('F_C2','AAAA','WGQGTL')
    assert t.extract_rules(250,.7,0)[0]['support']==250


def test_remote_capability_and_cache_provenance(monkeypatch, tmp_path):
    import run_designer_heimdall_esmfold as remote
    monkeypatch.setenv('HEIMDALL_BASE_URL','https://test.invalid')
    monkeypatch.setenv('HEIMDALL_ESMFOLD_VERSION','version1')
    one=remote.cache_key('TEST')
    monkeypatch.setenv('HEIMDALL_ESMFOLD_VERSION','version2')
    assert remote.cache_key('TEST')!=one
    facade=SimpleNamespace(ESMFoldPredictor=d.ESMFoldPredictor,
        CombinedScorer=type('Scorer',(),{'score_candidates':lambda *a: []}))
    remote.install(facade)
    assert facade.ESMFoldPredictor.available()


def test_cysteine_labels_and_policy():
    pos={23:'C',104:'C',42:'F',50:'R',52:'G',55:'C',105:'C'}
    assert d.classify_family_from_positions(pos)=='F_C4'
    assert d.validate_c4_cysteines(pos,'F_C4')[0]
    assert d.validate_cysteine_count('CCC')[0]
    assert not d.validate_canonical_disulfide({22:'C',103:'C'},'CC')[0]


def test_binding_metadata_cannot_override_results():
    from screen_binding import result_row
    row=result_row('example', {'dG':-99,'cdr_frac':.99}, {},
        {'ba_val':-5,'kd_M':1e-6,'cdr_frac':.2,'fr2face_frac':.3,'n_contacts':30})
    assert row['dG']==-5 and row['cdr_frac']==.2
    assert json.loads(row['input_metadata_json'])['dG']==-99
    assert row['iptm'] is None


def test_interrupted_resume_matches_uninterrupted(tmp_path):
    source=tmp_path/'input.csv'; make_csv(source,count=4)
    out=tmp_path/'resumed'
    code='''import sys
from analysis import unified_analyzer as a
original=a.CompensationAnalyzer.update
counter=0
def interrupt(self,*args,**kwargs):
    global counter
    counter+=1
    if counter==3: raise RuntimeError('planned interruption')
    return original(self,*args,**kwargs)
a.CompensationAnalyzer.update=interrupt
a.main()
'''
    args=['--csv',str(source),'--output',str(out),'--no-date-folder','--no-legacy-pickles','--checkpoint-interval','2']
    stopped=subprocess.run([sys.executable,'-c',code,*args],cwd=ROOT,capture_output=True,text=True)
    assert stopped.returncode!=0 and 'planned interruption' in stopped.stderr
    assert (out/'checkpoint.pkl').exists()
    run_analyzer([source],out,'--resume','--checkpoint-interval','2')
    run_analyzer([source],tmp_path/'fresh')
    assert summary(out)['used']==summary(tmp_path/'fresh')['used']==4
    for name in ('analysis_rules_v7.json','analysis_vernier_archetypes_v7.json'):
        assert (out/name).read_bytes()==(tmp_path/'fresh'/name).read_bytes()


def test_reordered_deduplication_preserves_rows(tmp_path):
    inputs=tmp_path/'inputs'; inputs.mkdir()
    make_csv(inputs/'a.csv'); make_csv(inputs/'b.csv',reverse=True)
    output=tmp_path/'out/dedup.csv'
    result=subprocess.run([sys.executable,str(ROOT/'tools/dedup_annotated_imgt.py'),
        '--input-dir',str(inputs),'--output',str(output),'--buckets','2'],capture_output=True,text=True)
    assert result.returncode==0,result.stderr
    with output.open() as f: rows=list(csv.DictReader(f))
    assert len(rows)==1 and rows[0]['cdr3']==candidate().cdr3


def test_incompatible_headers_and_invalid_cdr_are_not_counted(tmp_path):
    first=tmp_path/'a.csv'; second=tmp_path/'b.csv'
    make_csv(first); make_csv(second)
    second.write_text(second.read_text().replace('cdr3,','unknown,'))
    result=run_analyzer([first,second],tmp_path/'bad',check=False)
    assert result.returncode!=0 and 'Incompatible' in result.stderr
    with first.open() as f: rows=list(csv.DictReader(f))
    rows[1]['cdr3']=''
    with first.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    run_analyzer([first],tmp_path/'valid')
    assert summary(tmp_path/'valid')['used']==1


def test_designer_cli_seed_and_all_exports(tmp_path):
    def run(seed,folder):
        args=[sys.executable,str(ROOT/'vhh_designer/designer.py'),
            '--sequence',CASES[1]['domain_sequence'],'--rules',RULES,'--archetypes',ARCHETYPES,
            '--no-esm2','--no-esmfold','--n-generate','80','--n-select','30',
            '--target-hallmarks','FERG','--target-families','F_C2','--seed',str(seed),
            '--output-dir',str(folder),'--name','smoke']
        result=subprocess.run(args,cwd=ROOT,capture_output=True,text=True)
        assert result.returncode==0,result.stdout+result.stderr
        all_path=next(folder.glob('*_all.csv'))
        with all_path.open() as f: all_rows=list(csv.DictReader(f))
        selected_path=next(p for p in folder.glob('*.csv') if not p.name.endswith('_all.csv'))
        with selected_path.open() as f: selected=list(csv.DictReader(f))
        details=[json.loads(line) for line in next(folder.glob('*_detailed.jsonl')).read_text().splitlines()]
        report=json.loads(next(folder.glob('*_summary.json')).read_text())
        assert len(selected)==len(details)==report['selection']['n_selected']==30
        assert {r['seq_name'] for r in selected}=={r['id'] for r in details}
        ranked=[r for r in selected if r['status']=='RANKED']
        assert len({r['sequence'] for r in ranked})==len(ranked)
        parent=next(r for r in selected if r['status']=='LEAD')
        assert float(parent['combined_score'])!=999.
        assert parent['structure_status']=='not_requested' and parent['plddt_mean']==''
        assert len(all_rows)>len(selected)
        return [(r['id'],r['sequence'],r['combined_score']) for r in all_rows]
    one=run(42,tmp_path/'one')
    two=run(42,tmp_path/'two')
    other=run(43,tmp_path/'other')
    assert one==two
    assert one!=other
