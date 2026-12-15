"""Build figures and data exports for the cohesive research plan; no model fitting."""
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
FIG = OUT / 'figures'
FIG.mkdir(exist_ok=True)
POSITIONS = [15, 35, 42, 49, 50, 52, 54, 55, 57, 62, 66, 80, 98, 99]


def write_csv(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def markdown_tables(text):
    groups, current = [], []
    for line in text.splitlines() + ['']:
        if line.startswith('|'):
            current.append([cell.strip().replace('**', '') for cell in line.strip('|').split('|')])
        elif current:
            groups.append(current)
            current = []
    return groups


def main():
    ref_file = ROOT / 'analysis/germline_relationships/results/vhh17/aligned_references.csv'
    refs = list(csv.DictReader(ref_file.open()))
    baseline = next(r for r in refs if r['gene'] == 'IGHV3S65*01')
    export = [{'reference': r['gene'], 'tetrad': r['tetrad'], **{f'IMGT{p}': r[f'IMGT{p}'] for p in POSITIONS},
               'CDR1': r['CDR1'], 'CDR2': r['CDR2']} for r in refs]
    write_csv(OUT / 'reference_candidate_matrix.csv', export)
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10})
    fig, ax = plt.subplots(figsize=(12, 8))
    fig.patch.set_facecolor('white')
    for y, r in enumerate(refs):
        for x, p in enumerate(POSITIONS):
            aa = r[f'IMGT{p}']
            color = '#F4BD50' if aa == 'C' else ('#C8E1F6' if aa != baseline[f'IMGT{p}'] else '#EFF2F4')
            ax.add_patch(Rectangle((x - .46, y - .43), .92, .86, facecolor=color, edgecolor='white'))
            ax.text(x, y, aa, ha='center', va='center', fontsize=11, color='#102B3F', weight='bold')
    ax.set_xlim(-.6, len(POSITIONS)-.4); ax.set_ylim(len(refs)-.4, -.8)
    ax.set_xticks(range(len(POSITIONS)), [str(x) for x in POSITIONS])
    ax.xaxis.tick_top(); ax.xaxis.set_label_position('top')
    ax.set_xlabel('IMGT residue position', labelpad=12)
    ax.set_yticks(range(len(refs)), [r['gene'].replace('*01','')+'  '+r['tetrad'] for r in refs])
    ax.tick_params(length=0, pad=9)
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.legend(handles=[Patch(facecolor='#C8E1F6', label='Differs from S65'),Patch(facecolor='#EFF2F4',label='Matches S65'),Patch(facecolor='#F4BD50',label='Cysteine')],
              loc='lower center',bbox_to_anchor=(.44,-.12),ncol=3,frameon=False)
    fig.suptitle('Inherited residues: compare the actual sequence states',x=.05,ha='left',y=.98,fontsize=17,weight='bold',color='#102B3F')
    fig.text(.05,.925,'17 alpaca reference alleles. These are sequence differences, not measured CDR3 effects.',fontsize=10,color='#526474')
    fig.subplots_adjust(left=.23,right=.98,top=.84,bottom=.12)
    fig.savefig(FIG/'reference_candidates.png',dpi=220)
    fig.savefig(FIG/'reference_candidates.svg')
    plt.close(fig)

    score_file = ROOT / 'analysis/cdr3_prediction/results/model_comparison.csv'
    scores = list(csv.DictReader(score_file.open()))
    labels = {r['model']:r for r in scores}
    # Resolve by verified reported metric, retaining actual model identifier.
    targets = [('No sequence / median',3.8478207508),('V/J reference proxies',3.2902445479),('Tetrad',3.2169339594),
               ('Tetrad + vernier',3.2104965825),('All framework',3.06558),('Framework + CDR1/2',3.0217798)]
    selected=[]
    for label, value in targets:
        row=min(scores,key=lambda r:abs(float(r['mae'])-value))
        assert abs(float(row['mae'])-value)<.00001
        selected.append({'display':label,**row})
    write_csv(OUT/'existing_length_baselines.csv',selected)
    fig, ax=plt.subplots(figsize=(10.5,4.4))
    vals=[float(r['mae']) for r in selected]
    ax.barh(range(len(vals)),vals,color=['#BCC7CF']+['#477DA3']*4+['#007A73'],height=.62)
    ax.set_yticks(range(len(vals)),[r['display'] for r in selected]);ax.invert_yaxis()
    ax.set_xlim(0,4.3);ax.set_xlabel('Mean absolute error in CDR3 length (residues) - lower is better')
    for i,v in enumerate(vals):ax.text(v+.05,i,f'{v:.2f}',va='center',weight='bold',color='#102B3F')
    ax.set_axisbelow(True);ax.grid(axis='x',color='#E8EDF0');ax.tick_params(axis='both',length=0)
    for s in ax.spines.values():s.set_visible(False)
    fig.suptitle('Existing evidence: length remains uncertain',x=.04,ha='left',fontsize=16,weight='bold',color='#102B3F')
    fig.text(.04,.015,'Programme-held-out results; equal programme weighting. V/J labels are amino-acid proxies. No new fitting.',fontsize=9,color='#526474')
    fig.subplots_adjust(left=.26,right=.95,top=.86,bottom=.19)
    fig.savefig(FIG/'length_prediction_baseline.png',dpi=220)
    fig.savefig(FIG/'length_prediction_baseline.svg');plt.close(fig)

    alignment=json.loads((ROOT/'analysis/germline_relationships/results/vhh17/alignment.json').read_text())
    wanted=[{'IGHV3S61*01',g} for g in ['IGHV3S62*01','IGHV3S63*01','IGHV3S65*01','IGHV3S66*01']]
    pairs=[p for p in alignment['pairs'] if {p['a'],p['b']} in wanted]
    (OUT/'priority_reference_contrasts.json').write_text(json.dumps(pairs,indent=2)+'\n')
    doc=(OUT/'COHESIVE_RESEARCH_PLAN.md').read_text()
    tables=markdown_tables(doc)
    for start,name in [('Site or feature','candidate_residue_hypotheses.csv'),('Gate','analysis_decision_gates.csv')]:
        t=next(t for t in tables if t[0][0]==start)
        write_csv(OUT/name,[dict(zip(t[0],r)) for r in t[2:]])
    t=next(t for t in tables if t[0][0]=='Reference')
    for r in t[2:]:
        match=next(v for v in refs if v['gene']==r[0])
        expected=[match['tetrad'],match['IMGT15'],match['IMGT35'],match['IMGT54']+'/'+match['IMGT55'],
                  match['IMGT57']+'/'+match['IMGT62'],match['IMGT66'],match['IMGT80'],match['IMGT98']+'/'+match['IMGT99']]
        assert r[1:]==expected,(r,expected)
    manifest={'date':'2026-11-27','reference_rows':len(refs),'positions':POSITIONS,
              'reference_table_checks':len(t)-2,'baseline_rows':len(selected),'new_models_fitted':False,
              'sources':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [ref_file,score_file,OUT/'COHESIVE_RESEARCH_PLAN.md']}}
    (OUT/'cohesive_plan_data_verification.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({k:v for k,v in manifest.items() if k!='sources'}))


if __name__=='__main__':main()
