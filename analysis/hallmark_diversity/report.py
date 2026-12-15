"""Scientific figures, a compact inline explorer, and auditable methods."""
import json
import os
import subprocess
from pathlib import Path

import numpy as np

from annotate import ROOT, OUT, RESULTS

os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.cache/hallmark_matplotlib'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import FuncFormatter

VIZ = Path('/Users/sasenefrem/.codex/visualizations/2026/11/21/01a1fc02-432e-7c92-a6c8-f22de9e6d884')
SKILL = Path('/Users/sasenefrem/.codex/plugins/cache/openai-curated-remote/visualize/1.0.109/skills/visualize')
BLUE, ORANGE, PURPLE = '#075BD8', '#D55E00', '#9A2BB1'


def compact(h, v):
    def rounded(x):
        return round(x, 5) if isinstance(x, float) else x
    def cdr(d):
        s, l = d['similarity'], d['length']
        return [rounded(x) for x in [d['distinct_sequences'], l['mean'], l['sd'], l['minimum'], l['maximum'], l['p05'], l['median'], l['p95'], s['mean'], s['p10'], s['p90'], s['sample_domains'], s['pairs'], s['same_length_identity'], s['same_length_pairs'], l['histogram']]]
    projects = [r['study'] for r in h['projects']]
    data = {'h': [{'h': r['hallmark'], 'n': r['unique_sequences'], 'unknown': r['sequences_without_study'],
                   's': [r['study_counts'][k] for k in ('1','10','100')],
                   'st': [r['studies'][p] for p in projects], 'c': [cdr(r['cdrs'][k]) for k in ('cdr1','cdr2','cdr3')]} for r in h['patterns']],
            'rep': [[h['replication'][k]['replicated_patterns'], 128, h['replication'][k]['minimum_studies'], h['replication'][k]['maximum_studies'], h['replication'][k]['merged_programme_replicated_patterns']] for k in ('1','10','100')],
            'projects': projects, 'positions': v['positions'], 'vr': {}, 'v': {},
            'vrep': [[v['replication']['replicated_ge'+k],v['replication']['supported_groups'],v['replication']['minimum_studies_ge'+k],v['replication']['maximum_studies_ge'+k],v['replication']['programme_replicated_ge'+k]]for k in ('1','10','100')],
            'exclusions': f"Of {h['totals']['annotated']:,} complete-domain candidates, {h['totals']['missing_hallmark']:,} lacked at least one hallmark position and {h['totals']['inventory_mismatches']:,} disagreed with the stored framework/CDR3 annotation (categories may overlap). Within the 128-pattern panel, {h['totals']['panel_sequences']-v['totals']['all_sequences']:,} additional domains lack a required vernier position. The 128-panel counts cover {h['totals']['panel_fraction_of_included_sequences']:.1%} of the included hallmark-annotated sequences."}
    for r in v['replication_by_hallmark']:
        data['vr'][r['hallmark']] = [[r['replicated_ge'+k], r['supported_groups'], r['minimum_studies_ge'+k], r['maximum_studies_ge'+k], r['programme_replicated_ge'+k]] for k in ('1','10','100')]
    study_map = {}
    for r in v['top_studies']:
        study_map.setdefault((r['hallmark'],r['vernier']), {})[r['study']] = r['n']
    hist_map = {}
    for r in v['top_histograms']:
        hist_map.setdefault((r['hallmark'],r['vernier'],r['cdr']), []).append([r['length'],r['n']])
    for r in v['top_groups']:
        hm, ve = r['hallmark'], r['vernier']
        cs = []
        for c in ('cdr1','cdr2','cdr3'):
            cs.append([rounded(x) for x in [r[c+'_distinct'], r[c+'_mean_length'], r[c+'_sd_length'],
                r[c+'_min_length'],r[c+'_max_length'], *r[c+'_length_quantiles'],r[c+'_mean'],r[c+'_p10'],r[c+'_p90'],
                r[c+'_sample_domains'],r[c+'_pairs'],r[c+'_same_length_identity'],r[c+'_same_length_pairs'],hist_map[(hm,ve,c)]]])
        data['v'].setdefault(hm, []).append({'h': hm, 'v': ve, 'n':r['n'], 's':[r['studies_ge'+k]for k in ('1','10','100')],
                                           'st':[study_map.get((hm,ve),{}).get(p,0)for p in projects], 'c':cs})
    return data


def figures(h, v=None):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.titleweight':'medium','axes.labelcolor':'#15313A','text.color':'#15313A'})
    rows=h['patterns']
    fig,axes=plt.subplots(2,2,figsize=(20,22),layout='constrained')
    for page,ax in enumerate(axes.flat):
        block=rows[page*32:(page+1)*32]
        for i,r in enumerate(block):
            color=BLUE if r['study_counts']['10']>=2 else ORANGE
            ax.plot(r['unique_sequences'],i,'o',color=color,markersize=5)
            ax.annotate(f"{r['unique_sequences']:,}",(r['unique_sequences'],i),xytext=(5,0),textcoords='offset points',va='center',fontsize=8)
            ax.text(1.02,i,f"{r['study_counts']['1']:2d} / {r['study_counts']['10']:2d}",transform=ax.get_yaxis_transform(),va='center',fontsize=9)
        ax.set_yticks(range(len(block)),[r['hallmark']for r in block]);ax.set_ylim(len(block)-.5,-.5)
        ax.set_xscale('log');ax.set_xlim(min(r['unique_sequences']for r in rows)*.5,max(r['unique_sequences']for r in rows)*4)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x/1e6:g}M'if x>=1e6 else f'{x/1e3:g}K'if x>=1e3 else f'{x:g}'))
        ax.grid(axis='x',alpha=.18);ax.set_xlabel('Distinct complete sequences · logarithmic scale')
        ax.set_title(f"Ranks {page*32+1}–{page*32+len(block)}",loc='left',pad=18)
        ax.text(1.02,1.015,'Studies\n≥1 / ≥10',transform=ax.transAxes,ha='left',fontsize=9)
    fig.suptitle('The historical 128 hallmark patterns in the expanded database\nAll 128 have ≥10 distinct sequences in each of at least two original study groups',fontsize=18)
    for suffix in ('png','svg','pdf'):
        fig.savefig(RESULTS/('hallmark-counts.'+suffix),dpi=170,bbox_inches='tight',facecolor='white')
    plt.close(fig)
    with PdfPages(RESULTS/'cdr-variability-atlas.pdf')as pdf:
        for page in range(4):
            block=rows[page*32:(page+1)*32];y=np.arange(len(block))
            fig,axes=plt.subplots(1,6,figsize=(22,13),sharey=True,layout='constrained')
            for k,(cdr,color)in enumerate(zip(('cdr1','cdr2','cdr3'),(BLUE,ORANGE,PURPLE))):
                ax,bx=axes[k],axes[k+3]
                for i,r in enumerate(block):
                    d=r['cdrs'][cdr];l,s=d['length'],d['similarity']
                    ax.plot([l['p05'],l['p95']],[i,i],color=color,alpha=.6,linewidth=3)
                    ax.plot(l['median'],i,'o',color=color,markersize=4)
                    bx.plot([s['p10']*100,s['p90']*100],[i,i],color=color,alpha=.5,linewidth=3)
                    bx.plot(s['mean']*100,i,'o',color=color,markersize=4)
                ax.set_title(cdr.upper()+' length');ax.set_xlabel('Median + central 90% · aa');ax.set_xlim(0,max(r['cdrs'][cdr]['length']['p95']for r in rows)*1.05);ax.grid(axis='x',alpha=.18)
                bx.set_title(cdr.upper()+' similarity');bx.set_xlim(0,100);bx.set_xlabel('Mean + central 80% · %');bx.grid(axis='x',alpha=.18)
            axes[0].set_yticks(y,[r['hallmark']for r in block]);axes[0].set_ylim(len(block)-.5,-.5)
            fig.suptitle(f"CDR diversity · hallmark ranks {page*32+1}–{page*32+len(block)}\nRanges describe observed lengths or sampled pair similarities; they are not confidence intervals.",fontsize=16)
            pdf.savefig(fig,bbox_inches='tight',facecolor='white')
            if page==0:fig.savefig(RESULTS/'cdr-variability-preview.png',dpi=150,bbox_inches='tight',facecolor='white')
            plt.close(fig)
    if v is None:
        return
    rep={r['hallmark']:r for r in v['replication_by_hallmark']}
    fig,axes=plt.subplots(2,2,figsize=(20,22),layout='constrained')
    for page,ax in enumerate(axes.flat):
        block=rows[page*32:(page+1)*32]
        for i,r in enumerate(block):
            a=rep[r['hallmark']];total=a['supported_groups'];shared=a['replicated_ge10']
            ax.barh(i,shared/total if total else 0,color=BLUE,height=.65)
            ax.text(1.02,i,f'{shared:,} / {total:,}',transform=ax.get_yaxis_transform(),va='center',fontsize=8)
        ax.set_yticks(range(len(block)),[r['hallmark']for r in block]);ax.set_ylim(len(block)-.5,-.5);ax.set_xlim(0,1)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:.0%}'));ax.set_xlabel('Share of supported vernier subgroups replicated across studies')
        ax.set_title(f"Hallmark ranks {page*32+1}–{page*32+len(block)}",loc='left')
    fig.suptitle('What remains shared after including the vernier sequence?\nDenominator: exact subgroups with ≥10 domains overall. Replicated: ≥10 domains in each of ≥2 projects.',fontsize=17)
    for suffix in ('png','svg','pdf'):fig.savefig(RESULTS/('vernier-replication.'+suffix),dpi=150,bbox_inches='tight',facecolor='white')
    plt.close(fig)


def documentation(h,v):
    a=h['totals'];b=v['totals'];r=h['replication']
    lines=['# Hallmark and vernier diversity — expanded inventory',
       f"The original 128-pattern panel is the `SUB_Summary` sheet of the recovered workbook. It selects patterns with at least 5,000 original records. The workbook's full framework summary contains 13,037 patterns. Thus the earlier description of 128 as all observed patterns was incorrect. This analysis preserves the actual panel rather than substituting the current top 128.",
       f"The expanded analysis inspects {a['annotated']:,} complete-domain identities. {a['included']:,} have all four hallmark positions and agree with the stored framework/CDR3 annotation. They contain {a['all_observed_patterns']:,} distinct tetrads, including {a['panel_sequences']:,} domains in the historical panel ({a['panel_fraction_of_included_sequences']:.2%}). These are sequence candidates, not experimentally validated functional VHHs.",
       '## Across-study presence',
       '| Minimum distinct sequences per study | Patterns in ≥2 studies | Percent of 128 | Minimum studies | Maximum studies | After combining related Wang/Zhang projects |',
       '|---|---:|---:|---:|---:|---:|']
    for k in ('1','10','100'):
        x=r[k];lines.append(f"| {k} | {x['replicated_patterns']} | {x['fraction_replicated']:.1%} | {x['minimum_studies']} | {x['maximum_studies']} | {x['merged_programme_replicated_patterns']} |")
    for k in ('1','10','100'):
        x=r[k];lines.append(f"\nAt ≥{k} per project, minimum: {', '.join(x['minimum_hallmarks'])}; maximum: {', '.join(x['maximum_hallmarks'])}.")
    lines.extend(['\n## Adding verniers',
       'The 17-position signature uses IMGT '+', '.join(map(str,v['positions']))+'. Position 52 overlaps with the four hallmarks, so the joint signature contains 20 distinct positions. Exact signatures define subgroups; these are not inferred germline genes or validated biological families.',
       f"Within the same 128 hallmark panel, {b['all_sequences']:,} domains have complete vernier signatures. There are {b['all_groups']:,} exact joint groups, including {b['singleton_groups']:,} singletons. {b['supported_groups']:,} groups have ≥10 distinct full domains; these contain {b['supported_sequences']:,} domains. Every supported group has CDR-length and sequence-similarity analysis in the compressed CSV.",
       '| Per-study cutoff | Supported vernier groups in ≥2 studies | Percent of supported groups | Studies per group, min–max | After combining related projects |',
       '|---|---:|---:|---:|---:|'])
    for k in ('1','10','100'):
        x=v['replication'];n=x['replicated_ge'+k];lines.append(f"| {k} | {n:,} | {n/x['supported_groups']:.2%} | {x['minimum_studies_ge'+k]}–{x['maximum_studies_ge'+k]} | {x['programme_replicated_ge'+k]:,} |")
    extrema_path=RESULTS/'vernier_study_extrema.json'
    if extrema_path.exists():
        extrema=json.loads(extrema_path.read_text())
        highest=extrema['1'][0]['studies']
        names=[r['hallmark']+' / '+r['vernier']for r in extrema['1']if r['studies']==highest]
        lines.append(f"At the one-sequence presence cutoff, the most widely shared exact signatures are {'; '.join(names)}, each in {highest} projects. {extrema['no_indexed_study_groups']:,} supported groups have no indexed repertoire-project link; their study count of zero is unknown provenance, not evidence of biological absence.")
    lines.extend(['\n## Measurement definitions', *[f'- **{k}:** {val}'for k,val in h['methods'].items()],
       '- **Vernier similarity sampling:** '+v['methods']['similarity'],
       f"- **Annotation exclusions:** {a['missing_hallmark']:,} missing a hallmark and {a['inventory_mismatches']:,} numbering disagreements. Categories may overlap. The underlying sequence inventory is retained unchanged. Domains lacking a required vernier position are excluded from the vernier comparison; they are not assigned a consensus residue.",
       '- **Study dependence:** Original project accessions are not necessarily independent animals. The study-count denominator is the 19 indexed repertoire project groups; missing study IDs do not prove absence from other studies. Sequence deduplication removes exact database mirrors but does not remove clonal relationships or selection bias.',
       '- **Support cutoffs:** Stricter per-study thresholds disproportionately exclude rare groups and small studies. These percentages measure documented representation under the stated cutoff; they do not estimate biological uniqueness, global coverage, or the fraction of frameworks that cannot recur elsewhere.',
       '- **Rare length outliers:** Full observed length ranges retain rare empty and extreme annotations. These are raw annotation extrema, not validated biological limits. Central 90% ranges are reported separately. Empty CDRs are omitted from pairwise similarity, but remain in the exact length and string inventories.',
       '- **Interpretation:** A repeated hallmark or vernier signature is descriptive replication of that signature, not validation of a causal framework–CDR association. The CDR summaries pool distinct domains and are not germline-adjusted or study-balanced.',
       '\n## Files',
       '- `hallmark-counts.pdf` / `.svg` / `.png`: every one of the 128 patterns, counts and study representation.',
       '- `cdr-variability-atlas.pdf`: all 128 patterns, full-CDR length and pairwise similarity distributions.',
       '- `vernier-replication.pdf` / `.svg` / `.png`: per-hallmark sharing of supported vernier subgroups.',
       '- `hallmark_counts_and_replication.csv`, `hallmark_by_study.csv`, `cdr_variability.csv`: exact counts and clearly labelled sampled similarity.',
       '- `vernier_all_supported_groups.csv.gz`: every supported exact hallmark–vernier subgroup with CDR metrics and study counts.',
       '- `all_observed_hallmarks.csv`: all observed tetrads, including those outside the historical panel.',
       '- Bulk reusable annotations, group membership, per-study counts and samples are stored under `data_library/derived/hallmark-v1/`; raw source/study/assay links remain in the unchanged cross-database inventory.',
       '\n## Validation',
       'Five metric regression checks cover weighted length quantiles, identical-CDR weighting across distinct full domains, insertions/deletions, empty CDRs and a >13-residue CDR3. Exact count partitions, histogram totals, study-threshold ordering and full coverage of supported vernier groups are checked. All input full domains are reannotated; mismatches are excluded explicitly.'])
    text='\n\n'.join(lines)
    import re
    text=re.sub(r'(?<=\|)\n\n(?=\|)','\n',text)
    (RESULTS/'README.md').write_text(text)


def main():
    h=json.loads((RESULTS/'hallmark_diversity.json').read_text());v=json.loads((RESULTS/'vernier_diversity.json').read_text())
    data=compact(h,v)
    template=(Path(__file__).parent/'visual.html').read_text()
    for limit in (12,10,8,6):
        data['v']={k:rs[:limit]for k,rs in data['v'].items()}
        text=template.replace('__DATA__',json.dumps(data,separators=(',',':')).replace('<','\\u003c'))
        if len(text.encode())<950000:break
    assert len(text.encode())<1000000
    path=VIZ/'vhh-hallmark-cdr-diversity.html';path.write_text(text)
    subprocess.run([str(ROOT/'.venv/bin/python'),str(SKILL/'scripts/render.py'),str(path),'--check'],check=True)
    figures(h,v);documentation(h,v)
    print('Wrote',path,'bytes',len(text.encode()),'max subgroups per hallmark',limit,flush=True)


if __name__=='__main__':main()
