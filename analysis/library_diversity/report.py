"""Scientific export figures and an inline, inspectable diversity report."""
import csv,json,math,os,subprocess
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[2]/'.cache/library_diversity_matplotlib'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter,LogLocator
from build import OUT,PROJECT,log

REPORT=PROJECT/'analysis/library_diversity/results'
VIZ=Path('/Users/sasenefrem/.codex/visualizations/2026/11/21/01a1fc02-432e-7c92-a6c8-f22de9e6d884')
SKILL=Path('/Users/sasenefrem/.codex/plugins/cache/openai-curated-remote/visualize/1.0.109/skills/visualize')
COLORS={'exclusive':'#B53C10','shared':'#075BD8','observed':'#176B42','unseen':'#A45B08','ink':'#16313A','muted':'#576F78','grid':'#DDE5E3'}

def count(n):return f'{n:,.0f}'
def pct(x):return 'not estimable' if x is None else f'{100*x:.1f}%'
def savefig(fig,name):
    fig.savefig(REPORT/(name+'.png'),dpi=180,bbox_inches='tight',facecolor='white')
    fig.savefig(REPORT/(name+'.svg'),bbox_inches='tight',facecolor='white');plt.close(fig)

def figures(inv,fam):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,
        'axes.labelcolor':COLORS['ink'],'text.color':COLORS['ink'],'axes.titleweight':'medium','axes.grid':False})
    rows=inv['sources'];names=[x['source']for x in rows];y=np.arange(len(rows))
    fig,(ax,bx)=plt.subplots(1,2,figsize=(15,10),gridspec_kw={'width_ratios':[1.1,1]})
    for i,r in enumerate(rows):
        ax.plot(r['unique_sequences'],i,'o',color=COLORS['shared'],markersize=7)
        if r['exclusive_sequences']:
            ax.plot(r['exclusive_sequences'],i,'D',color=COLORS['exclusive'],markersize=6)
        else:ax.text(.01,i,'0 exclusive',transform=ax.get_yaxis_transform(),va='center',fontsize=9,color=COLORS['muted'])
    ax.set_xscale('log');ax.set_yticks(y,names);ax.invert_yaxis();ax.set_xlabel('Complete unique domains · logarithmic count scale')
    ax.grid(axis='x',color=COLORS['grid'],zorder=0);ax.set_title('How many distinct sequences does each collection hold?',loc='left',pad=18)
    ax.plot([],[],'o',color=COLORS['shared'],label='Unique within this database');ax.plot([],[],'D',color=COLORS['exclusive'],label='Found only in this database')
    ax.legend(loc='lower right',frameon=False)
    shares=np.array([r['exclusive_sequences']/r['unique_sequences']if r['unique_sequences']else 0 for r in rows])
    bx.barh(y,1-shares,color=COLORS['shared'],height=.62,label='Also found elsewhere')
    bx.barh(y,shares,left=1-shares,color=COLORS['exclusive'],height=.62,label='Exclusive')
    for i,r in enumerate(rows):bx.text(1.03,i,f"{count(r['unique_sequences'])} total · {count(r['exclusive_sequences'])} exclusive",va='center',fontsize=9)
    bx.set_yticks(y,[]);bx.invert_yaxis();bx.set_xlim(0,1);bx.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.0%}'))
    ax.set_ylim(len(rows)-.5,-.5);bx.set_ylim(len(rows)-.5,-.5)
    bx.set_title('Shared sequence does not mean redundant assay information',loc='left',pad=18)
    bx.set_xlabel('Share of each database’s complete-domain inventory');bx.legend(loc='lower center',bbox_to_anchor=(.6,-.13),ncol=2,frameon=False)
    fig.suptitle(f"{count(inv['unique_complete_domains'])} unique complete VHH / single-domain candidates",x=.02,ha='left',fontsize=20,y=1.02)
    fig.text(.02,-.015,'Exact amino-acid identity after uniform domain trimming. Source records and assays are retained. Counts do not certify folding or binding.',fontsize=10,color=COLORS['muted'])
    fig.subplots_adjust(wspace=.25);savefig(fig,'database-contributions')
    if fam is None:return

    main=next(t for t in fam['thresholds']if t['identity_threshold']==.95)
    fig,(ax,bx)=plt.subplots(2,1,figsize=(15,12),gridspec_kw={'height_ratios':[1,2]})
    xs=np.arange(len(fam['thresholds']));shared=[t['multi_database_groups_with_10_sequences']for t in fam['thresholds']];exclusive=[t['groups_with_10_sequences']-t['multi_database_groups_with_10_sequences']for t in fam['thresholds']]
    ax.bar(xs,shared,color=COLORS['shared'],label='Represented in ≥2 databases');ax.bar(xs,exclusive,bottom=shared,color=COLORS['exclusive'],label='Represented in one database')
    for i,t in enumerate(fam['thresholds']):ax.annotate(count(t['groups_with_10_sequences']),(i,t['groups_with_10_sequences']),xytext=(0,6),textcoords='offset points',ha='center')
    ax.set_xticks(xs,[f"{t['identity_threshold']:.0%}"+(' · exact strings'if t['identity_threshold']==1 else '')for t in fam['thresholds']]);ax.set_xlabel('Minimum framework identity to a cluster representative');ax.set_ylabel('Groups with ≥10 distinct complete sequences');ax.legend(frameon=False,loc='lower left',bbox_to_anchor=(0,1.08),ncol=2);ax.margins(y=.2)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x/1000:,.0f}K'if x else '0'))
    top=main['largest_groups'][:15];matrix=np.array([[s in r['sources']for s in names]for r in top])
    from matplotlib.colors import ListedColormap
    bx.imshow(matrix,aspect='auto',interpolation='nearest',cmap=ListedColormap(['#EDF1EF',COLORS['shared']]),vmin=0,vmax=1)
    bx.set_xticks(np.arange(len(names)),names,rotation=55,ha='right');bx.set_yticks(np.arange(len(top)),[f"Group {r['rank']:02d} · {count(r['unique_sequences'])} candidates"for r in top])
    bx.set_title('The 15 largest groups at 95% identity · blue means the database contributes a member',loc='left',pad=15)
    fig.suptitle('Framework diversity: a useful grouping, not a count of germline genes or clones',x=.02,ha='left',fontsize=19,y=1.02)
    fig.subplots_adjust(hspace=.45);fig.text(.02,-.01,'Frameworks only; all CDRs excluded. ≥98% bidirectional coverage. The 90% view merges 95% groups with all-member checks; 100% uses exact strings.',fontsize=10,color=COLORS['muted'])
    savefig(fig,'framework-diversity')

    # Directional containment answers whether a smaller resource adds new
    # sequence/family identities even when a symmetric Jaccard value is tiny.
    from matplotlib.colors import LinearSegmentedColormap
    cmap=LinearSegmentedColormap.from_list('shared_fraction',['#F4F7FA',COLORS['shared']])
    fig,axes=plt.subplots(1,2,figsize=(18,10),layout='constrained')
    for ax,pairs,field,title,totals in [
      (axes[0],inv['pairs'],'fraction_of_a','Exact complete VHH sequences',{r['source']:r['unique_sequences']for r in inv['sources']}),
      (axes[1],main['database_pairs'],'fraction_of_supported_a','Supported framework groups · 95% identity',{r['source']:r['supported_groups']for r in main['sources']})]:
        lookup={(r['a'],r['b']):r[field]for r in pairs}
        matrix=np.array([[lookup[a,b] if lookup[a,b]is not None else np.nan for b in names]for a in names])
        im=ax.imshow(matrix,cmap=cmap,vmin=0,vmax=1,interpolation='nearest')
        ax.set_xticks(np.arange(len(names)),names,rotation=65,ha='right',fontsize=9)
        short=lambda n:f'{n/1e6:.1f}M'if n>=1e6 else f'{n/1000:.1f}K'if n>=1000 else str(n)
        ax.set_yticks(np.arange(len(names)),[s+' · '+short(totals[s])for s in names],fontsize=9)
        ax.set_xlabel('Also represented in this database');ax.set_title(title,loc='left',pad=18)
    axes[0].set_ylabel('Fraction of this row’s inventory')
    cb=fig.colorbar(im,ax=axes,shrink=.7,pad=.025);cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.0%}'))
    cb.set_label('Share of the row also found in the column')
    fig.suptitle('Which databases cover each other’s sequences and framework groups?',fontsize=19)
    fig.supxlabel('Group support: ≥10 distinct complete sequences overall; each contributing database needs ≥1 member. Database sharing is not independent study replication.',fontsize=10)
    savefig(fig,'database-overlap')

    cov=main['coverage_by_minimum_sequences_per_project']['3']
    fig,(ax,bx)=plt.subplots(1,2,figsize=(14,6),gridspec_kw={'width_ratios':[1.4,1]})
    rr=cov['rarefaction'];xx=[r['projects']for r in rr]
    ax.fill_between(xx,[r['p10']for r in rr],[r['p90']for r in rr],color=COLORS['shared'],alpha=.12,label='10–90% of sampled project orders')
    ax.plot(xx,[r['expected']for r in rr],color=COLORS['shared'],lw=2.4,label='Exact mean accumulation')
    ax.set_xlabel('Number of original project groups included');ax.set_ylabel('Framework groups observed');ax.set_xlim(1,max(xx));ax.set_ylim(bottom=0);ax.legend(frameon=False,loc='upper left');ax.grid(axis='y',color=COLORS['grid'])
    ax.set_xticks([1,5,10,15,max(xx)])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x/1e6:.1f}M'if x else '0'))
    ax.set_title('Additional studies still reveal framework groups',loc='left',pad=18)
    bx.axis('off')
    lines=[('Observed in these project groups',count(cov['observed_groups'])),
           ('Estimated groups still unseen (Chao2)',f"≈{cov['chao2_unseen']/1e6:.1f} million"),
           ('Share found under this sampling model','≈'+pct(cov['observed_share_of_chao2'])),
           ('Fraction of ALL possible VHH space','NOT IDENTIFIABLE')]
    for i,(label,value)in enumerate(lines):
        yy=.93-i*.235;bx.text(0,yy,label,transform=bx.transAxes,color=COLORS['muted'],fontsize=11)
        bx.text(0,yy-.095,value,transform=bx.transAxes,fontsize=23 if i<3 else 19)
    fig.suptitle('Study overlap suggests substantial unseen framework diversity',x=.02,ha='left',fontsize=20,y=1.03)
    fig.text(.02,-.06,'95% framework identity; presence requires ≥3 distinct complete VHH domains per project. Chao2 is an assumption-sensitive richness diagnostic,\nnot a confidence bound or a global coverage estimate. Selected studies, unequal sampling and shared donors can bias it. Order bands are not confidence intervals.',fontsize=10,color=COLORS['muted'])
    fig.subplots_adjust(wspace=.3);savefig(fig,'coverage')

def configs(inv,fam):
    result={}
    for t in fam['thresholds']:
        key=format(t['identity_threshold'],'.3g')
        for view in ['sequences','families','supported_families']:
            rows=[]
            for r in inv['sources']if view=='sequences'else t['sources']:
                total=r['unique_sequences']if view=='sequences'else r['supported_groups']if view=='supported_families'else r['groups'];exclusive=r['exclusive_sequences']if view=='sequences'else r['supported_exclusive_groups']if view=='supported_families'else r['exclusive_groups']
                if not total:continue
                rows.append({'source':r['source'],'label':r['source']+' · '+count(total)+' total','fraction':exclusive/total,'total':total,'exclusive':exclusive,'shared':total-exclusive,'new_to_legacy':r['supported_additional_to_legacy']if view=='supported_families'else r['additional_to_legacy']})
            unit='complete sequences'if view=='sequences'else'framework groups with ≥10 distinct sequences'if view=='supported_families'else'framework groups'
            result['sources-'+view+'-'+key]={'id':'source-exclusivity','title':'What each database adds that no other collection contains',
                'description':f'Exclusive {unit} as a fraction of that database’s total. Inspect a bar for exact counts. Shared entries retain their distinct study and assay records.',
                'height':max(450,60+30*len(rows)),'spec':{'type':'horizontalBar','x':'fraction','y':'label','xLabel':'Fraction found only in this database',
                'xDomain':[0,1],'valueFormat':{'style':'percent','maximumFractionDigits':1},'showValues':True,
                'colors':{'fraction':'var(--chart-2)'},
                'tooltipFields':[{'field':'exclusive','label':'Exclusive '+unit},{'field':'total','label':'Total '+unit},{'field':'shared','label':'Also represented elsewhere'},{'field':'new_to_legacy','label':'Not in the recovered legacy library'}]},'rows':rows}
        for cut in ['1','3','10']:
            c=t['coverage_by_minimum_sequences_per_project'][cut]
            result['coverage-'+key+'-'+cut]={'id':'study-accumulation','title':'How framework diversity grows as original projects are added',
                'description':f"{c['projects']} project groups; presence requires ≥{cut} distinct complete domains per project. Exact mean over possible project orders; this describes the sampled projects.",
                'height':310,'spec':{'type':'line','x':'projects','y':'expected','xLabel':'Original project groups included','yLabel':'Framework groups observed','colors':{'expected':'var(--chart-1)'}},'rows':c['rarefaction']}
    return result

def inline(inv,fam):
    cfgs=configs(inv,fam)
    main=next(t for t in fam['thresholds']if t['identity_threshold']==.95)
    data={'unique':inv['unique_complete_domains'],'thresholds':fam['thresholds']}
    template=(Path(__file__).parent/'visual.html').read_text()
    payload='\n'.join('<script type="application/json" data-viz-chart data-key="'+k+'">'+json.dumps(v).replace('<','\\u003c')+'</script>'for k,v in cfgs.items())
    template=template.replace('__CHARTS__',payload).replace('__DATA__',json.dumps(data).replace('<','\\u003c'))
    template=template.replace('__TOTAL__',count(inv['unique_complete_domains'])).replace('__GROUPS__',count(main['groups'])).replace('__SUPPORTED__',count(main['groups_with_10_sequences'])).replace('__MULTI__',pct(main['multi_database_groups_with_10_sequences']/main['groups_with_10_sequences']))
    template=template.replace('__NEW__',count(inv['added_beyond_legacy_domains'])).replace('__OLD__',count(inv['legacy_unique_complete_domains']))
    p=VIZ/'vhh-database-diversity.html';p.write_text(template)
    subprocess.run([str(PROJECT/'.venv/bin/python'),str(SKILL/'scripts/render.py'),str(p),'--check'],check=True)
    return p

def documentation(inv,fam,assays):
    t=next(x for x in fam['thresholds']if x['identity_threshold']==.95);c=t['coverage_by_minimum_sequences_per_project']['3']
    lines=[f"# VHH collection diversity — {inv['created_at'][:10]}",
      f"The exact inventory contains **{count(inv['unique_complete_domains'])} distinct complete VHH/single-domain candidate amino-acid sequences** across {len(inv['sources'])} source collections, including the recovered legacy library. This is an exact count under the eligibility definition below, not a count of independently validated functional VHHs.",
      f"{count(inv['raw_observations'])} mapped source/domain observations are retained. Uniform numbering inspected {count(inv['unique_input_strings'])} distinct input strings. Incomplete, ambiguous and failed-numbering inputs remain linked to their original records but do not inflate the complete-domain count.",
      f"Using the same completeness definition, the recovered legacy library contains {count(inv['legacy_unique_complete_domains'])} unique complete domains. The expanded collection adds {count(inv['added_beyond_legacy_domains'])} complete domains beyond that baseline. Per-database additions beyond this baseline overlap one another and must not be summed.",
      '## Database contribution',
      '“Unique within database” removes duplicates inside that database. “Exclusive” is absent from every other included collection and is independent of acquisition order. “Adds after earlier rows” uses the displayed order, so its column sums to the global total. “Average marginal credit” splits a shared sequence equally among its databases; it also sums to the total.',
      'These contributions compare complete-domain inventories. A newly counted full domain might complete a partial record already present in another collection. Partial-to-full compatibility has not been resolved, so complete-sequence exclusivity is not a claim that the biological molecule or every part of its sequence was previously unknown.',
      '| Database | Unique within database | Exclusive | Adds after earlier rows | Average marginal credit |',
      '|---|---:|---:|---:|---:|']
    for r in inv['sources']:lines.append(f"| {r['source']} | {count(r['unique_sequences'])} | {count(r['exclusive_sequences'])} | {count(r['added_in_display_order'])} | {r['fair_share']:,.1f} |")
    lines+=['## Framework groups',
      'These are operational framework similarity groups, not established biological subfamilies, germline genes or B-cell clones. They are also much finer than the designer’s categories based on a few hallmark positions. We concatenate IMGT framework regions, exclude all CDRs, deduplicate the frameworks, then use MMseqs2 Linclust at 95% actual alignment identity normalized by the longer sequence, ≥98% coverage of both sequences, greedy clustering and 80 k-mers per sequence. This is approximate clustering; representative choice and search sensitivity can split or merge borderline groups.',
      'The full 95% workflow uses a cached initial candidate-match graph, followed by alignment/clustering, representative refinement and final merge. In the pinned MMseqs2 source the cached graph parameters choose the same initial k-mer length (14) and reduced alphabet (13). An equivalence audit on 5,000 frameworks produced identical ordinary-versus-reused 95% partitions. The shared graph uses hard links rather than extra data copies.',
      '**The broader 90% groups use hierarchical refinement of the 95% groups.** The Linclust2 all-member gate checks every member against a proposed new representative before merging: ≥90% identity and ≥98% bidirectional coverage. This is a conservative operational coarsening, not an independent full 90% clustering run. These broader groups are unions of the 95% groups. The 100% endpoint counts exact framework strings without alignment or similarity merging; the three reported views are nested by construction.',
      '| Framework identity | Groups | Multiple databases | Multiple NGS projects | Groups with ≥10 distinct domains |','|---|---:|---:|---:|---:|']
    for r in fam['thresholds']:lines.append(f"| {r['identity_threshold']:.1%} | {count(r['groups'])} | {count(r['multi_database_groups'])} | {count(r['multi_project_groups'])} | {count(r['groups_with_10_sequences'])} |")
    lines+=['The ≥10-domain column is a support filter, not proof that a group is biological. Low-frequency sequencing/PCR artifacts and engineered libraries can inflate fine-resolution counts. The supported-group count can increase at broader resolution: merging small groups can lift them above the support cutoff, even while the total number of groups decreases.',
      f"At 95% identity, {count(t['singleton_groups'])} groups contain just one distinct sequence. The {count(t['groups_with_10_sequences'])} groups with ≥10 distinct domains contain {pct(t['sequences_in_groups_with_10_sequences']/inv['unique_complete_domains'])} of the complete inventory; {count(t['multi_database_groups_with_10_sequences'])} of those supported groups occur in multiple databases. Distinct sequences within a group are not necessarily independent clones.",
      f"Across all {count(t['groups_with_10_sequences'])} supported 95% groups, **{count(t['supported_groups_in_two_projects_with_three_sequences_each'])} have at least 3 distinct complete sequences in each of at least 2 original NGS projects**. This is a separate cross-project check, not a subset restricted to the multi-database groups. Project accessions still do not guarantee independent donors or functional validation.",
      '### Coverage sensitivity',
      'Coverage calculations include all groups meeting the selected within-project presence cutoff. They are not restricted to the ≥10-sequence supported-group subset above, so their observed-group totals differ.',
      '| Identity | Minimum distinct domains per project | Observed groups | Chao2 additional groups | Observed / estimated richness | Median project shared fraction |',
      '|---|---:|---:|---:|---:|---:|']
    for r in fam['thresholds']:
        for cut,v in r['coverage_by_minimum_sequences_per_project'].items():
            lines.append(f"| {r['identity_threshold']:.1%} | {cut} | {count(v['observed_groups'])} | {count(v['chao2_unseen'])} | {pct(v['observed_share_of_chao2'])} | {pct(v['median_project_shared_fraction'])} |")
    lines+=['The related Wang/Zhang project accessions are also combined as one programme. Support counts use the union of distinct domain sequences, so the same sequence in both accessions is counted once. Pooling can promote a group over the ≥3-sequence threshold, so the observed total can change.',
      '| Identity | Groups under combined-programme sampling | Observed / estimated richness |',
      '|---|---:|---:|']
    for r in fam['thresholds']:
        p=r.get('programme_sensitivity')
        if p:lines.append(f"| {r['identity_threshold']:.1%} | {count(p['observed_groups'])} | {pct(p['observed_share_of_chao2'])} |")
    lines+=['## What the coverage estimate means',
      f"At 95% identity, requiring at least 3 distinct complete VHH sequences per project gives {count(c['observed_groups'])} observed groups across {c['projects']} original project groups. {count(c['one_project_groups'])} occur in only one project and {count(c['two_project_groups'])} in exactly two. The Chao2 diagnostic adds {count(c['chao2_unseen'])} potentially unseen groups, giving an observed/estimated ratio of {pct(c['observed_share_of_chao2'])}.",
      f"The median project has {pct(c['median_project_shared_fraction'])} of its qualifying framework groups also represented in other projects. This is empirical overlap within this snapshot, not a prediction for every future dataset.",
      '**This percentage is not coverage of all possible, natural, functional or antigen-binding VHH space.** The global denominator cannot be identified from overlapping, selected repositories. Many database records are mirrors of the same experiment. We collapse NGS observations by original project accession; literature databases do not become independent biological samples. Different projects can still share animals, cohorts or laboratory protocols.',
      'Chao2 is a lower-richness estimator under a sampling model, so observed/Chao2 is an optimistic coverage diagnostic within that model, not a calibrated probability or confidence interval. Unequal sequencing depth, species composition, library selection, PCR/sequencing artifacts and nonrandom study selection can invalidate its interpretation as a population bound. The report includes 1/3/10-sequence presence thresholds and a sensitivity analysis combining the related Wang/Zhang projects. Rarefaction uses exact project-subset expectations; shaded bands describe random project order, not uncertainty in the global universe.',
      'Project overlap uses clusters fitted on the pooled collection; it is a descriptive overlap analysis, not prospective validation on an untouched study. No association-rule outcomes or designer scores were updated.',
      '## Identity, provenance and assays', inv['methods']['identity'],inv['methods']['qualification'],
      'Standardization is run once per distinct input string using AntPack 0.3.8.6.3. Tags outside the numbered domain are removed; genuine substitutions and insertions remain distinct. Partial sequences are not guessed or merged into full sequences. A complete numbered heavy domain does not establish camelid origin: provider-labelled VHHs, engineered single domains and a small number of explicitly marked candidate records remain distinguishable by source/scope.',
      'Immutable original downloads remain untouched. The local index stores a sequence entity, every source observation, original project/run fields, original construct/domain offsets where available, and retrievable native row/member pointers. Unknown study/assay metadata stay unknown. Original nucleotide records and read data are not counted as extra protein sequences unless a supplied CDS translation was recovered. Known VNARs and conventional antibody entries from mixed resources are excluded.',
      f"The explicit thermal/yield/refolding table retains {count(assays['measured_observations_retained'])} measurement observations; {count(assays['linked_to_complete_inventory'])} link to {count(assays['unique_sequences_with_these_measurements'])} complete inventory sequences. All other source-native binding, structural and assay fields remain in their indexed records and original downloads. Repeated measurements across databases were not averaged or asserted to be independent. Multi-domain construct assays retain construct-level context.",
      'The snapshot excludes SNAC-DB from analysis because of its additional reserved mining/AI rights; metadata-only ABCD entries, unavailable bulk repositories, untranslated original reads and absent sequences are not counted. The 29 NbThermo records without a supplied sequence remain assay records. Source-specific exclusions are recorded in curated_qc.json.',
      '## Local outputs',
      '`data_library/derived/crossdb-v1/sequences.parquet`: one entity per complete amino-acid domain, stable SHA256 identifiers, framework IDs and database membership.',
      '`observation_links.parquet` + `input_domain_map.parquet`: source/study/run/native record references and all retained numbering outcomes. Original observations retain the actual input sequence and source-native links.',
      '`sequence_studies.parquet`, `measured_assay_observations.parquet`, `sequence_assays.parquet`: many-to-many provenance, without duplicated sequences or lost assay context.',
      '`clusters_*/membership.parquet`, `groups.parquet`, `study_counts.parquet`: every framework-group assignment and project contribution. `work.duckdb` provides local views; all bulk data stay outside Git.',
      '## Method references',
      '- [OAS-nano resource and processing](https://doi.org/10.1093/nar/gkag1009).',
      '- [MMseqs2 official clustering documentation](https://github.com/soedinglab/MMseqs2/wiki).',
      '- [Linclust: clustering huge protein sequence sets in linear time](https://doi.org/10.1038/s41467-018-04964-5).',
      '- [AntPack annotation documentation](https://antpack.readthedocs.io/en/latest/index.html).',
      '- [Chao & Jost: coverage-based rarefaction and extrapolation](https://doi.org/10.1890/11-1952.1).',
      '- [Chao & Colwell: richness with incidence data and incomplete sampling](https://www.idescat.cat/sort/sort411/41.1.1.chao-colwell.pdf).',
      '- [Inventory statistics meet big data: complications for estimating numbers of species](https://pmc.ncbi.nlm.nih.gov/articles/PMC7229767/).']
    text='\n\n'.join(lines)
    # Keep adjacent Markdown table rows together.
    text=__import__('re').sub(r'(?<=\|)\n\n(?=\|)','\n',text)
    (REPORT/'README.md').write_text(text)

def main():
    REPORT.mkdir(parents=True,exist_ok=True)
    if not (OUT/'partials.json').exists():raise RuntimeError('Near-complete inventory is not finished; inspect partials.log before finalizing')
    inv=json.loads((OUT/'inventory.json').read_text());fam=json.loads((OUT/'families.json').read_text());assays=json.loads((OUT/'assays.json').read_text())
    from families import refresh_programme_sensitivity
    fam=refresh_programme_sensitivity(fam)
    from verify_results import main as verify_results
    (REPORT/'artifact_checks.json').write_text(json.dumps(verify_results(),indent=2))
    for name,data in [('inventory',inv),('families',fam),('assays',assays)]: (REPORT/(name+'.json')).write_text(json.dumps(data,indent=2))
    audit=OUT/'shared_prefilter_audit/passed.json'
    if audit.exists():(REPORT/'shared_prefilter_audit.json').write_text(audit.read_text())
    for name in ['hierarchy_audit.json','coarse_hierarchy.json','numbering_audit.json','framework_qc.json','provider_quality_audit.json','oas_native_flag_audit.json','oas_accepted_flags.json','legacy_project_identifier_audit.json']:
        if (OUT/name).exists():(REPORT/name).write_text((OUT/name).read_text())
    with (REPORT/'database_contributions.csv').open('w')as h:
        w=csv.DictWriter(h,fieldnames=list(inv['sources'][0]));w.writeheader();w.writerows(inv['sources'])
    exports={
      'framework_contributions':[{'identity_threshold':t['identity_threshold'],**r}for t in fam['thresholds']for r in t['sources']],
      'framework_overlap':[{'identity_threshold':t['identity_threshold'],**r}for t in fam['thresholds']for r in t['database_pairs']],
      'largest_framework_groups':[{'identity_threshold':t['identity_threshold'],**r,'sources':'; '.join(r['sources'])}for t in fam['thresholds']for r in t['largest_groups']],
      'group_size_distribution':[{'identity_threshold':t['identity_threshold'],**r}for t in fam['thresholds']for r in t['group_size_bins']]}
    for name,rows in exports.items():
        with (REPORT/(name+'.csv')).open('w')as h:
            w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    figures(inv,fam);documentation(inv,fam,assays);p=inline(inv,fam)
    if (OUT/'study_link_coverage.json').exists():
        links=json.loads((OUT/'study_link_coverage.json').read_text())
        (REPORT/'study_link_coverage.json').write_text(json.dumps(links,indent=2))
        with (REPORT/'README.md').open('a')as h:
            h.write(f"\n\n## Original-project linkage\n\n{count(links['unique_complete_sequences_with_ngs_project'])} complete sequence identities ({pct(links['fraction_with_ngs_project'])}) have an original NGS-project link. {count(links['unique_complete_sequences_without_ngs_project'])} do not; their available native records and source information remain attached. The {links['project_groups']} project groups are not assumed to represent independent animals.\n")
            h.write(f"\n{count(inv['shared_across_databases'])} complete identities occur in multiple databases, but only {count(links['unique_complete_sequences_in_multiple_projects'])} have links to ≥2 original NGS projects. Of the identities shared between databases, {count(links['sequences_shared_across_databases_and_projects'])} also have multiple NGS-project links. Missing project metadata prevents treating the remainder as a proven biological single-study set.\n")
            pairs={}
            for row in links['multi_project_pairs']:
                key=tuple(row['projects']);pairs[key]=pairs.get(key,0)+row['unique_sequences']
            h.write('\n| Project pair | Exact complete sequences shared |\n|---|---:|\n')
            for pair,n in sorted(pairs.items(),key=lambda row:-row[1]):h.write('| '+' + '.join(pair)+' | '+count(n)+' |\n')
            h.write('\nThe largest pair is not automatically pooled as one animal: the original PRJNA638614 paper describes the male alpaca Tyson, whereas the PRJNA814713 paper describes the female alpaca Funny. Shared exact sequences alone do not prove a shared donor, contamination, or independent functional replication. The same research programme and similar laboratory processing can still create dependence. [Hanke et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7473855/); [Hanke et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8956255/).\n')
            h.write('\n| Original project group | Distinct complete sequences |\n|---|---:|\n')
            for r in links['project_sequence_counts']:h.write('| '+r['study']+' | '+count(r['unique_complete_sequences'])+' |\n')
            counts={r['study']:r['unique_complete_sequences']for r in links['project_sequence_counts']}
            related=('PRJNA1148326','PRJNA1291406')
            union=sum(counts.get(s,0)for s in related)-pairs.get(related,0)
            h.write(f"\nThe related Wang/Zhang accessions account for {count(union)} distinct complete sequences, or {pct(union/inv['unique_complete_domains'])} of the entire complete inventory. This concentration and the wide range of project sizes are further reasons to treat the coverage estimates as conditional diagnostics. [Original programme report](https://pmc.ncbi.nlm.nih.gov/articles/PMC12394203/).\n")
    if (OUT/'partials.json').exists():
        partials=json.loads((OUT/'partials.json').read_text())
        (REPORT/'partials.json').write_text(json.dumps(partials,indent=2))
        with (REPORT/'README.md').open('a')as h:
            h.write(f"\n\n## Near-complete records retained separately\n\n{count(partials['unique_near_complete_domain_strings'])} distinct near-complete domain strings were also deduplicated across sources. {partials['note']}\n")
    if (OUT/'oas_accepted_flags.json').exists():
        rows=json.loads((OUT/'oas_accepted_flags.json').read_text());states={s:sum(r['accepted_complete_observations']for r in rows if r['productive']==s)for s in ['T','F','']}
        with (REPORT/'README.md').open('a')as h:
            h.write('\n\n## Protein completeness and original quality flags\n\nThe main count applies a uniform protein-domain completeness rule; it does not require every provider’s nucleotide-productivity or completeness label to be positive. Native flags are retained and must be used when selecting a biological analysis cohort. In OAS-nano source observations that pass this protein-domain rule:\n\n| Native productivity label | Complete-domain source observations |\n|---|---:|\n')
            for s,label in [('T','Productive'),('F','Nonproductive'),('','Not supplied')]:h.write('| '+label+' | '+count(states[s])+' |\n')
            h.write('\nThese are source observations, not additional unique VHHs. Native completeness and uniform protein-domain completeness are different definitions. A numbered, stop-free amino-acid string can originate from a rearrangement flagged as nonproductive. Thus the headline is an exact inventory of **candidate sequence identities**, not an exact census of real functional VHH molecules. Before association mining, use native productivity, read/consensus support, error control and study/clone-aware sampling; even a supported framework group is not experimental evidence of folding.\n')
    with (REPORT/'README.md').open('a')as h:
        h.write('\n\n## Figures and tables\n\n')
        for title,stem in [('Database contributions','database-contributions'),('Framework groups and their contributing databases','framework-diversity'),('Database overlap for sequences and supported groups','database-overlap'),('Conditional coverage and study accumulation','coverage')]:
            h.write(f'- {title}: [PNG]({stem}.png) · [SVG]({stem}.svg)\n')
        h.write('- [Exact database contribution table](database_contributions.csv)\n')
        h.write('- [Framework contributions by database and resolution](framework_contributions.csv)\n- [Largest framework groups and their sources](largest_framework_groups.csv)\n- [Group support distribution](group_size_distribution.csv)\n')
        h.write('- [Pairwise framework overlap, counts and row percentages](framework_overlap.csv)\n')
    # Complete the local query surface after the clustering writer has closed it.
    import duckdb
    from build import q,LIB,reader
    with duckdb.connect(str(OUT/'work.duckdb'))as db:
        for name in ['measured_assay_observations','sequence_assays','near_complete_domains']:
            if (OUT/(name+'.parquet')).exists():db.execute('CREATE OR REPLACE VIEW '+name+' AS SELECT * FROM read_parquet('+q(OUT/(name+'.parquet'))+')')
        snap=json.loads((OUT/'input_snapshot.json').read_text())
        db.execute('CREATE OR REPLACE VIEW oas_native_annotations AS SELECT * FROM '+reader([LIB/r['path']for r in snap['oas']]))
        ngs=next(v['paths']for k,v in snap['indi'].items()if k.endswith('unpaired_ngs/annotated_reads'))
        db.execute('CREATE OR REPLACE VIEW indi_native_annotations AS SELECT * FROM read_parquet(['+','.join(q(p)for p in ngs)+'],hive_partitioning=true,filename=true)')
    log('Report and figures ready',REPORT,'inline',p)

if __name__=='__main__':main()
