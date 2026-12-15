"""Reader-facing report and reproducible scientific figures from completed results."""
import collections,json,math,os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[2]/'.cache/matplotlib'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from prepare import HERE,OUT
from summarize import LABELS,PG_LABELS

R=HERE/'results'
VIZ=Path('/Users/sasenefrem/.codex/visualizations/2026/11/21/01a1fc02-432e-7c92-a6c8-f22de9e6d884/vhh-cdr3-length-predictors.html')
COLORS={'blue':'#075BD8','purple':'#9A2BB1','orange':'#D55E00','gray':'#687483'}

def j(name):return json.loads((R/name).read_text())

def main():
    bench=j('benchmark.json');summary=j('summary.json');near=j('near_benchmark.json');rand=j('random_split.json');without=j('without_cevica.json');strict=j('ancestry_signals_core_near.json')
    chosen=['median','sparse1__boost','tetrad__boost','vernier__boost','tetrad_vernier__boost','sparse8__boost','framework__boost','all_features__boost']
    short={'median':'Baseline','sparse1__boost':'Position 52','tetrad__boost':'Tetrad','vernier__boost':'Vernier','tetrad_vernier__boost':'Tetrad + vernier','sparse2__boost':'Selected 2 positions','sparse4__boost':'Selected 4 positions','sparse8__boost':'Selected 8 positions','framework__boost':'All frameworks','all_features__boost':'Frameworks + CDR1/2'}
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.labelcolor':'#213742','text.color':'#213742','xtick.color':'#526570','ytick.color':'#213742','pdf.fonttype':42})
    fig,ax=plt.subplots(figsize=(10,5.8));values=[bench[k]['macro']['mae'] for k in chosen];low=[bench[k]['macro']['mae_bootstrap_interval'][0] for k in chosen];hi=[bench[k]['macro']['mae_bootstrap_interval'][1] for k in chosen]
    yy=np.arange(len(chosen));ax.barh(yy,values,color=[COLORS['gray'] if k=='median' else COLORS['blue'] for k in chosen],height=.62,zorder=3)
    ax.errorbar(values,yy,xerr=[np.array(values)-low,np.array(hi)-values],fmt='none',ecolor='#213742',capsize=3,lw=1,zorder=4)
    ax.set_yticks(yy,[short[k] for k in chosen]);ax.invert_yaxis();ax.set_xlim(0,4.6);ax.set_xlabel('Held-out mean absolute error (amino acids) — lower is better');ax.grid(axis='x',alpha=.15,zorder=0)
    for i,(v,h) in enumerate(zip(values,hi)):ax.text(h+.06,i,f'{v:.2f}',va='center')
    fig.text(.04,.96,'Predicting CDR3 length across all VHH candidates',fontsize=16)
    fig.text(.04,.91,'353,200 representatives · 15 studies / 13 programmes · 5 programme-separated folds',fontsize=10,color='#526570')
    fig.text(.04,.025,'95% programme-bootstrap intervals. No CDR3 or total-sequence-length predictors.\nSubset selection stayed inside training folds; designer rules are unchanged.',fontsize=9,color='#526570')
    fig.subplots_adjust(left=.27,right=.94,bottom=.17,top=.84)
    for ext in ['png','pdf','svg']:fig.savefig(R/f'predictor-comparison.{ext}',dpi=190)
    plt.close(fig)
    picks=[(42,'F'),(42,'Y'),(52,'G'),(52,'L'),(52,'W'),(55,'A'),(55,'C'),(124,'V')]
    lookup={(r['position'],r['aa']):r for r in strict['contrasts']};effects=[lookup[k] for k in picks]
    fig,ax=plt.subplots(figsize=(10,5.8));v=np.array([r['mean_adjusted_difference'] for r in effects]);ci=np.array([r['programme_bootstrap_interval'] for r in effects]);yy=np.arange(len(picks))
    ax.barh(yy,v,height=.6,color=[COLORS['purple'] if p==(55,'A') else COLORS['blue'] for p in picks],zorder=3)
    ax.errorbar(v,yy,xerr=[v-ci[:,0],ci[:,1]-v],fmt='none',ecolor='#213742',capsize=3,lw=1,zorder=4);ax.axvline(0,color='#687483',lw=1)
    ax.set_yticks(yy,[f'{aa}{pos} · {r["n_programmes"]} programmes' for (pos,aa),r in zip(picks,effects)]);ax.invert_yaxis();ax.set_xlabel('Adjusted CDR3-length difference vs other residues at that position (AA)');fig.text(.04,.96,'Which associations survive stricter controls?',fontsize=16);ax.grid(axis='x',alpha=.15)
    fig.text(.04,.91,'Near-CDR3 collapse + programme + masked V/J proxies + mutation bin + other core sites',fontsize=10,color='#526570')
    fig.text(.04,.025,'Exploratory contrasts; coverage varies. 95% programme-bootstrap intervals are not multiplicity-adjusted.\nA55 is a follow-up candidate; novelty and causality are not established.',fontsize=9,color='#526570');fig.subplots_adjust(left=.26,right=.95,bottom=.18,top=.84)
    for ext in ['png','pdf','svg']:fig.savefig(R/f'controlled-residue-signals.{ext}',dpi=190)
    plt.close(fig)
    configs={}
    def barchart(key,keys,title):
        rows=[]
        for k in keys:
            m=bench[k]['macro'];rows.append({'predictors':short[k],'error':m['mae'],'lower':m['mae_bootstrap_interval'][0],'upper':m['mae_bootstrap_interval'][1],'representatives':summary['main_n'],'programmes':13,'within2':m['within2_rounded']})
        colors={short[k]:'var(--secondary)' if k=='median' else 'var(--chart-1)' for k in keys}
        return {'id':'cdr3-'+key,'title':title,'height':430,'description':'Equal programme weighting · lower error is better','spec':{'type':'horizontalBar','x':'error','y':'predictors','xLabel':'Mean absolute error (amino acids)','xDomain':[0,4.5],'showValues':True,'sortOrder':'original','valueFormat':{'style':'decimal','maximumFractionDigits':2},'uncertainty':{'lower':'lower','upper':'upper','style':'bars','label':'95% programme-bootstrap interval'},'tooltipFields':[{'field':'representatives','label':'Evaluated representatives'},{'field':'programmes','label':'Research programmes'},{'field':'within2','label':'Fraction within ±2 AA after rounding'}],'colors':colors},'rows':rows}
    configs['models']=barchart('models',chosen,'More framework information helps; vernier adds little to the tetrad')
    configs['subsets']=barchart('subsets',['median','sparse1__boost','sparse2__boost','sparse4__boost','sparse8__boost','all_features__boost'],'Position 52 is the strongest single-position predictor')
    pgkeys=sorted(bench['median']['programmes']);studymodels=['median','tetrad__boost','tetrad_vernier__boost','framework__boost','all_features__boost'];studylabs={'median':'Baseline','tetrad__boost':'Tetrad','tetrad_vernier__boost':'Tetrad + V','framework__boost':'Framework','all_features__boost':'+ CDR1/2'}
    studylabels={k:PG_LABELS[k].split(' · ')[0] for k in pgkeys};studylabels['PRJNA756264']='CeVICA (synthetic)'
    rows=[{'programme':studylabels[pg],'predictors':studylabs[k],'error':bench[k]['programmes'][pg]['mae'],'n':bench[k]['programmes'][pg]['n'],'r2':bench[k]['programmes'][pg]['r2']} for pg in pgkeys for k in studymodels]
    configs['studies']={'id':'cdr3-studies','title':'Prediction quality varies across research programmes','height':580,'description':'Mean absolute error (AA) · lower is better','spec':{'type':'heatmap','x':'predictors','y':'programme','value':'error','xOrder':[studylabs[k] for k in studymodels],'yOrder':[studylabels[pg] for pg in reversed(pgkeys)],'colorDomain':[min(row['error'] for row in rows),max(row['error'] for row in rows)],'showValues':True,'valueFormat':{'style':'decimal','maximumFractionDigits':2},'tooltipFields':[{'field':'n','label':'Evaluated representatives'},{'field':'r2','label':'Within-programme R²'}]},'rows':rows}
    rows=[]
    for (pos,aa),r in zip(picks,effects):
        rows.append({'residue':f'{aa}{pos}','difference':r['mean_adjusted_difference'],'lower':r['programme_bootstrap_interval'][0],'upper':r['programme_bootstrap_interval'][1],'programmes':r['n_programmes'],'same_direction':max(r['positive_programmes'],r['negative_programmes']),'covered_n':sum(p['covered_n'] for p in r['programmes'] if p['covered_n']>=500 and p['coverage']>=.05)})
    configs['signals']={'id':'cdr3-signals','title':'Residual associations after stricter controls','description':'Compared with other residues at that position; different covered subsets','height':420,'spec':{'type':'horizontalBar','x':'difference','y':'residue','xLabel':'Adjusted CDR3-length difference (AA)','xDomain':[-1.5,1.1],'showValues':True,'valueFormat':{'style':'decimal','maximumFractionDigits':2},'uncertainty':{'lower':'lower','upper':'upper','style':'bars','label':'95% programme-bootstrap interval; exploratory'},'colors':{r['residue']:'var(--chart-3)' if r['residue']=='A55' else 'var(--chart-1)' for r in rows},'tooltipFields':[{'field':'programmes','label':'Eligible programmes'},{'field':'same_direction','label':'Programmes in majority direction'},{'field':'covered_n','label':'Representatives in eligible matched strata'}]},'rows':rows}
    notes={'models':'The full sequence model reduces average error from 3.85 to 3.02 amino acids. CDR1/2 add only 0.04 AA beyond the framework; extra loop summaries add no clear benefit.',
           'subsets':'Position 52 ranked first in all five training-only searches. The remaining selected positions vary by fold; no single universal two- or eight-position recipe was established.',
           'studies':'The synthetic CeVICA library is the weakest transfer case. Natural repertoire preferences should not be treated as constraints on engineered VHHs.',
           'signals':'G52 and F42 retain smaller associations. L52 and C55 no longer show clear independent length effects here. A55 is a consistent follow-up candidate, not a confirmed new mechanism.'}
    blocks='\n'.join(f'<script type="application/json" data-viz-chart data-key="{k}">'+json.dumps(c,ensure_ascii=False).replace('<','\\u003c')+'</script>' for k,c in configs.items())
    html=(HERE/'visual.html').read_text().replace('__CONFIG_BLOCKS__',blocks).replace('__NOTES_JSON__',json.dumps(notes))
    VIZ.write_text(html);(R/'chart_configs.json').write_text(json.dumps(configs,indent=2))
    # All summaries below come from actual held-out predictions, never training accuracy.
    m=bench['all_features__boost']['macro'];base=bench['median']['macro'];gain=base['mae']-m['mae'];one=bench['sparse1__boost']['macro'];a55=lookup[(55,'A')]
    lines=[
      '# CDR3 length prediction across all VHH candidates',
      '',
      f'**Best single position: IMGT 52. Best tested residue feature set: all framework residues plus CDR1/CDR2.** The latter has mean absolute error **{m["mae"]:.2f} amino acids**, versus **{base["mae"]:.2f}** for a training-only median baseline ({gain/base["mae"]:.1%} lower error). The result supports broad length preferences, not exact-length or folding rules.',
      '',
      '## What was evaluated',
      '',
      'The scope is all VHH candidates, with no hallmark-specific restriction. The inventory contains 38,509,428 exact full-domain identities. Up to 50,000 identities per indexed study were sampled by minimum SHA256, giving 673,346 distinct domains across 19 studies. After annotation checks and exact-CDR3 redundancy controls, 353,493 representatives remain. The main benchmark uses 353,200 representatives from 15 studies / 13 conservatively grouped research programmes and includes 4,925 observed tetrads. Four small studies (293 representatives) form a separate challenge set. This is a study-balanced sample; the models were not fitted to all 38.5 million rows.',
      '',
      'Five outer folds hold out complete programmes. Wang/Zhang are grouped together, as are Hanke 2020/2022. No programme enters both training and evaluation in a fold. Exact full-sequence study sharing is audited against the full linkage table; exact/near-CDR3 sharing is controlled within the sampled cohort. Equal programme weighting prevents large projects dominating the headline. Per-study and per-programme results are supplied separately.',
      '',
      '## Main comparison',
      '',
      '| Predictors | Mean absolute error (AA) | 95% programme-bootstrap interval | Mean programme R² |',
      '|---|---:|---:|---:|']
    for k in chosen:
        a=bench[k]['macro'];lo,hi=a['mae_bootstrap_interval'];lines.append(f'| {LABELS.get(k,k)} | {a["mae"]:.3f} | {lo:.3f}–{hi:.3f} | {a["r2"]:.3f} |')
    lines += ['',
      f'The best sequence-only model has RMSE {m["rmse"]:.2f} AA and puts {m["within2_rounded"]:.1%} of predictions within ±2 AA after rounding predicted lengths to integers. Mean within-programme R² is {m["r2"]:.3f}; it ranges from −1.30 to 0.47 across programmes. This is not a percentage of VHH biology that is understood. Error bars above describe uncertainty in average performance, not a prediction interval for an individual sequence.',
      '',
      '## What the additional features actually add',
      '',
      '| Comparison | Error reduction (AA) | 95% paired programme-bootstrap interval | Programmes improved |',
      '|---|---:|---:|---:|']
    for c in summary['paired_comparisons']:
        lo,hi=c['programme_bootstrap_interval'];lines.append(f'| {LABELS.get(c["from"],c["from"])} → {LABELS.get(c["to"],c["to"])} | {c["mae_gain"]:.3f} | {lo:.3f} to {hi:.3f} | {c["programmes_improved"]}/{c["programmes"]} |')
    lines += ['',
      'Adding vernier positions to the tetrad gives no clear transferable improvement. Adding the remaining framework positions is the larger gain. CDR1/2 residues give a smaller, repeatable gain; their additional length/composition summaries add little. CDR1/CDR2 lengths alone are weak predictors (MAE 3.82 AA). Framework4 contributes some predictive information, but its link to J ancestry is not evidence that changing it will accommodate a chosen loop.',
      '',
      'Adding ancestry-reference proxies to the full residue/loop model lowers MAE from 3.022 to 3.007 AA. The paired gain is 0.015 AA (95% programme-bootstrap interval −0.006 to 0.041; improvement in 8/13 programmes), so it is the numerical best configuration but has no clear advantage over the full residue/loop model. All bootstrap intervals condition on the fitted predictions and do not include the uncertainty of repeating the entire model-fitting/search process.',
      '',
      '## Signal-guided subset and interaction search',
      '',
      f'All 115 non-CDR3 base positions were screened. Position 52 ranked first in each of five training-only searches and also had the lowest held-out error among single-position models. It captures approximately {(base["mae"]-one["mae"])/gain:.0%} of the full model’s reduction in MAE relative to the baseline. This ratio is about predictive error reduction, not information content or biological coverage.',
      '',
      'Inside each outer training fold, three programme-separated inner folds ranked individual residues. Forward selection examined the top 32 positions and retained subsets of 1, 2, 4 and 8 positions. Separately, all 120 pairs among the top 16 positions were screened in each training fold (600 pair evaluations across outer folds). All choices were then evaluated on the excluded programmes. Boosted models over the full sequence also allowed higher-order interactions.',
      '',
      '| Outer fold | Selected 8-position path (IMGT) | Best screened pair |',
      '|---|---|---|']
    for f in range(5):
        search=j(f'search_fold{f}.json');pair=j(f'pair_fold{f}.json');lines.append(f'| {f+1} | '+', '.join(map(str,search['selected']))+' | '+', '.join(map(str,pair['selected']['positions']))+' |')
    lines += ['',
      'Position 42 was the second greedy choice in four of five folds; other selected positions were less stable. The chosen eight-position models did not match the full framework/CDR1/CDR2 model. The selected pair interaction model improved MAE by only 0.019 AA over its additive counterpart, with a paired interval crossing zero. There is no strong evidence here for one exceptional nonlinear pair rule. This search is signal-guided, not an exhaustive proof of the globally best subset.',
      '',
      '## Which associations remain after stricter controls?',
      '',
      'The following exploratory comparisons use near-CDR3 collapse; within-programme, target-masked V-reference and J-reference matching; mismatch bins; and matching the other positions among 42, 52 and 55. Each effect compares one amino acid with all other amino acids at its position. Eligible strata require at least 10 observations in each arm; a programme requires at least 500 covered representatives and 5% coverage. Results apply to the covered subsets, which differ between contrasts.',
      '',
      '| Residue | Adjusted length difference (AA) | 95% programme-bootstrap interval | Direction consistency |',
      '|---|---:|---:|---:|']
    for (pos,aa),v in zip(picks,effects):
        lo,hi=v['programme_bootstrap_interval'];direction='longer' if v['mean_adjusted_difference']>0 else 'shorter';n=v['positive_programmes'] if direction=='longer' else v['negative_programmes'];lines.append(f'| {aa}{pos} | {v["mean_adjusted_difference"]:+.3f} | {lo:+.3f} to {hi:+.3f} | {n}/{v["n_programmes"]} {direction} |')
    lines += ['',
      '**A55 is the clearest follow-up candidate from these stricter contrasts:** +0.62 AA, positive in 11/11 eligible programmes. Its interval is descriptive and not corrected for the full adaptive search. Novelty is unestablished, and the analysis does not show a causal mutation benefit. L52, C55 and V124 lose a clear independent length effect under these combined controls; this does not refute their structural roles or show that their original associations were false.',
      '',
      'F42 and G52 length preferences are already described in [Zhang et al., 2025](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1647230/full), which also discusses germline contributions. That programme is represented in our inventory, so literature agreement is not a wholly independent replication. The added value here is cross-programme predictive testing and stricter conditional analysis, rather than claiming these familiar residues as novel discoveries.',
      '',
      'Related work on [TNP](https://www.nature.com/articles/s42003-026-09594-y) links tetrad/CDR3 interactions to loop compactness. The [NbFrame/NbForge preprint](https://doi.org/10.64898/2026.02.13.705647) predicts kinked/extended conformation from framework features. Those endpoints differ from exact CDR3 length; their structural results cannot validate our length predictor directly.',
      '',
      '## Robustness and failure cases',
      '',
      f'- Stricter one-substitution CDR3-component collapse retains 269,480 representatives in total. After refitting, the all-feature model has programme-mean MAE {near["all_features"]["macro"]["mae"]:.2f} AA, versus {near["tetrad_vernier"]["macro"]["mae"]:.2f} for tetrad + vernier. This changes the population and is a sensitivity comparison, not a matched estimate of the benefit of deduplication.',
      f'- A random sequence split gives all-feature MAE {rand["all_features"]["macro"]["mae"]:.2f} AA and mean programme R² {rand["all_features"]["macro"]["r2"]:.3f}, much more optimistic than programme holdout ({m["mae"]:.2f}, {m["r2"]:.3f}).',
      f'- PRJNA756264 is a [synthetic CeVICA library](https://www.ncbi.nlm.nih.gov/bioproject/756264). It is the poorest transfer case (R² −1.30). An exploratory refit excluding it from both training and evaluation yields MAE {without["macro"]["mae"]:.2f} AA and mean programme R² {without["macro"]["r2"]:.3f} across the other 12 programmes. The all-VHH result above remains primary; this sensitivity is not a fully natural-only cohort.',
      f'- The four small-study challenge sets have only 10–189 representatives each; their ensemble all-feature MAE averages {j("small_study_challenge.json")["all_features"]["macro"]["mae"]:.2f} AA. Their performance should not be presented as precise validation.',
      '- V/J assignments are nearest alpaca amino-acid reference proxies, not nucleotide-based germline calls, and are imperfect for other species. Donor identity, true clonal genealogy, assay selection and library design are not fully controlled.',
      '- The main sample retains 940 target lengths outside 5–35 AA, with a full range 1–57; these were not removed after inspecting model performance. Such extremes require additional annotation/sequence inspection before design use.',
      '- Exact-CDR3 and near-CDR3 proxies are imperfect and target-related. This study-balanced analysis describes generalization among the indexed sequence populations, not all possible functional VHHs or a validated folding probability.',
      '',
      '## Practical recommendation',
      '',
      'Use position 52 plus the broader framework as an interpretable length-preference baseline. If adding a learned predictor later, retain CDR1/CDR2 for their modest extra gain and report a length distribution or uncertainty, not a single “allowed” length. Keep synthetic libraries identifiable and validate separately. A55 deserves a preselected, independently replicated follow-up before it becomes a rule. No designer rules or prediction scores were changed.',
      '',
      '## Reproducibility',
      '',
      'The frozen protocol is `../PROTOCOL.md`; `data_audit.json` records its SHA256 and AntPack version. The original protocol anticipated greedy regularized combination tables; the implemented forward search uses one-hot ridge sufficient statistics, with regularized joint tables in the separate pair search. The primary aggregate uses equal programme weighting rather than separately weighting related studies; both levels are exported. These implementation details are recorded explicitly rather than rewriting the frozen protocol.',
      '',
      'Categorical histogram gradient boosting: 220 trees, maximum 15 leaves, learning rate 0.065, minimum 80 samples/leaf, L2=25, squared-error loss, no early stopping on test data. Additive one-hot ridge: alpha=100. Single-position shrinkage=50; pair interaction shrinkage=100. The models predict continuous mean length; ±2-AA accuracy is additionally reported after rounding. Categorical support and correlated-feature caveats follow the [scikit-learn documentation](https://scikit-learn.org/stable/modules/generated/sklearn.ensemble.HistGradientBoostingRegressor.html) and [permutation-importance guidance](https://scikit-learn.org/stable/modules/permutation_importance.html).',
      '',
      'The full benchmark includes 33 model configurations (five outer fits each), 30 stricter-redundancy fits, two random-split comparisons, five CeVICA-excluded fits, five inner subset searches, and five 120-pair screens. Source matrices and prediction arrays are under `data_library/derived/cdr3-prediction-v1`. Designer source and bundles are untouched by this analysis.',
      '',
      'Eight independent verification checks passed: feature leakage exclusions, target reconstruction, grouped splits, near-component separation, a synthetic interaction recovery test, prediction coverage/metric recalculation, search completeness and protocol checksum.',
      '',
      'Files: `model_comparison.csv`, `performance_by_study.csv`, `performance_by_programme.csv`, `single_position_scan.json`, `sparse_search.json`, `pair_search.json`, `ancestry_signals.json`, `ancestry_signals_core_near.json`, `paired_comparisons.json`, `near_benchmark.json`, `small_study_challenge.json`, `without_cevica.json`, `checks.json`, and the two PDF/PNG/SVG figure sets.',
    ]
    (R/'README.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps({'visual':str(VIZ),'html_bytes':VIZ.stat().st_size,'figures':2,'report':str(R/'README.md'),'configs':len(configs)}))

if __name__=='__main__':main()
