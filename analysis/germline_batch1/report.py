"""Create standalone scientific figures and a self-contained visual report."""
from common import *
import html, hashlib, re, textwrap
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

ALL=json.load(open(R/'associations.json'));SENS=json.load(open(R/'audit_sensitivity.json'))
P=[r for r in ALL if r['stage']=='primary'];ROWS=ALL+SENS
seq=pd.read_parquet(D/'sequences.parquet');structures=pd.read_parquet(D/'structures.parquet')
audit=json.load(open(R/'sequence_ancestry_audit.json'));provider=json.load(open(R/'provider_audit.json'))
names=json.load(open(ROOT/'analysis/cdr3_prediction/results/summary.json'))['programme_labels']
LABELS=[f'{a}{p} − {b}{p}' for p,a,b in CONTRASTS]
C={'ink':'#172F3D','blue':'#0866D9','purple':'#8B26A8','orange':'#C76109','gray':'#87939C','teal':'#008877','light':'#E9EEF2','bg':'#FAFCFD'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.labelcolor':C['ink'],'text.color':C['ink'],'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#CDD6DC','xtick.color':'#4A616E','ytick.color':'#243D4B','figure.facecolor':'white','axes.facecolor':'white','svg.fonttype':'none'})
def get(contrast,stage='primary',outcome='cdr3_length'):
    return next(r for r in ROWS if r['contrast']==contrast and r['stage']==stage and r['outcome']==outcome)
def ci(r):return f"{r['effect']:+.2f} [{r['low']:+.2f}, {r['high']:+.2f}]" if 'low'in r else 'Not identifiable'
def save(fig,name):
    for ax in fig.axes:
        lo,hi=ax.get_xlim()
        for container in ax.containers:
            if isinstance(container,matplotlib.container.ErrorbarContainer):
                for collection in container.lines[2]:
                    for segment in collection.get_segments():
                        if len(segment):assert segment[:,0].min()>=lo-1e-8 and segment[:,0].max()<=hi+1e-8,(name,lo,hi,segment)
    fig.savefig(R/'figures'/f'{name}.png',dpi=180,bbox_inches='tight',facecolor='white')
    fig.savefig(R/'figures'/f'{name}.svg',bbox_inches='tight',facecolor='white');plt.close(fig)
def dots(ax,r,y,color,marker='o'):
    if 'low'in r:
        ax.errorbar(r['effect'],y,xerr=[[r['effect']-r['low']],[r['high']-r['effect']]],fmt=marker,color=color,ecolor=color,markersize=6,capsize=3,lw=1.5,zorder=4)

# 1. Forest plot: direct differences, not absolute length or mutation effects.
fig,ax=plt.subplots(figsize=(13,9.0));fig.subplots_adjust(left=.14,right=.75,top=.80,bottom=.26)
fig.text(.06,.95,'Which residues still track CDR3 length?',fontsize=21,weight='bold')
fig.text(.06,.907,'269,480 representatives • 19 source studies in 17 programmes • all positions use IMGT',fontsize=11,color='#526B78')
stages=[('marginal','Unadjusted',C['gray'],'D',-.23),('primary','Masked ancestry + study',C['blue'],'o',0),('provider','Original gene calls + study',C['purple'],'s',.23)]
for i,label in enumerate(LABELS):
    y=len(LABELS)-1-i
    if i%2==0:ax.axhspan(y-.48,y+.48,color='#F4F7F9',zorder=0)
    for stage,_,color,marker,offset in stages:dots(ax,get(label,stage),y+offset,color,marker)
    r=get(label);suffix=' *' if r['q_primary_24']<.05 else ''
    ax.text(1.035,y,f"q = {r['q_primary_24']:.3f}{suffix}",transform=ax.get_yaxis_transform(),va='center',fontsize=11,color=C['blue'] if suffix else '#526B78')
    ax.text(1.035,y-.26,f"{r['n']:,} matched • {int(r['studies'])} programmes",transform=ax.get_yaxis_transform(),va='center',fontsize=8,color='#526B78')
ax.set_yticks(range(8),LABELS[::-1]);ax.set_ylim(-.65,7.65);ax.set_xlim(-5.2,7.3)
ax.axvline(0,c='#4D626E',lw=1);ax.grid(axis='x',alpha=.16);ax.set_axisbelow(True)
ax.set_xlabel('Difference in CDR3 length (amino acids)\n← shorter with the first residue                  longer with the first residue →',labelpad=15)
handles=[Line2D([0],[0],marker=m,color=c,label=l,lw=1.5) for _,l,c,m,_ in stages]
fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.06,.875),ncol=3,frameon=False,fontsize=10)
fig.text(.06,.075,'* Passes the primary BH correction across 24 planned tests. Only G52 − L52 also passes the stricter BY correction.',fontsize=10)
fig.text(.06,.040,'Bars: pointwise 95% study-cluster t intervals. Purple uses a smaller, species-matching provider-call cohort.\nThese are associations after CDR3 redundancy reduction; actual germline genotypes and clone identities are unavailable.',fontsize=9,color='#526B78')
save(fig,'length_associations')

# 2. Assignment audit.
fig,(ax,bx)=plt.subplots(1,2,figsize=(13,6.4),gridspec_kw={'width_ratios':[1,1.2]});fig.subplots_adjust(left=.08,right=.97,top=.76,bottom=.30,wspace=.43)
fig.text(.06,.94,'The ancestry audit changes how much we can claim',fontsize=20,weight='bold')
fig.text(.06,.885,'Assignment uniqueness is not assignment accuracy. All 73 reference V proteins are alpaca.',fontsize=11,color='#526B78')
n=audit['n'];vals=[audit['unique_V_unmasked']/n*100,audit['unique_V_masked']/n*100]
for i,(v,label) in enumerate(zip(vals,['Candidates included','Candidates withheld'])):
    y=1-i;ax.barh(y,v,color=C['teal'],height=.48);ax.barh(y,100-v,left=v,color='#E3B250',height=.48)
    ax.text(v/2,y,f'{v:.1f}% unique',ha='center',va='center',color='white',weight='bold',fontsize=10)
    ax.text(v+(100-v)/2,y,f'{100-v:.1f}% tied',ha='center',va='center',fontsize=10)
ax.set_yticks([1,0],['Candidates\nincluded','Candidates\nwithheld']);ax.set_xlim(0,100);ax.set_ylim(-.7,1.7);ax.set_xlabel('Nearest V reference assignment (%)');ax.set_title('Protein reference ambiguity',loc='left',fontsize=13)
counts=[n,provider['sequences_with_metadata'],provider['strict_species_matching_VJ']]
for i,v in enumerate(counts):
    y=2-i;bx.barh(y,v/1000,color=[C['gray'],C['blue'],C['purple']][i],height=.48);bx.text(v/1000+5,y,f'{v:,}',va='center',fontsize=10)
bx.set_yticks([2,1,0],['Exact-CDR3 sample','Provider metadata','Species-matching\nconsistent V/J calls']);bx.set_xlim(0,430);bx.set_xlabel('Sequences (thousands)');bx.set_title('Gene-call coverage before near-CDR3 reduction',loc='left',fontsize=12)
fig.text(.06,.13,'53.8% change their best-reference tie set when the five framework candidates are withheld.\nPosition 62 is in CDR2 and was never used by this framework-only proxy.',fontsize=10)
fig.text(.06,.055,'142,223 metadata-linked sequences have a V-reference species mismatch. Provider calls remain inferred;\n88,589 near-CDR3 representatives retain species-matching, consistent V/J calls. No true clone IDs were found.',fontsize=9,color='#526B78')
save(fig,'assignment_audit')

# 3. Why experimental structural tests are inconclusive.
fig,(ax,bx)=plt.subplots(1,2,figsize=(13,8.7),gridspec_kw={'width_ratios':[1.1,1]});fig.subplots_adjust(left=.13,right=.96,top=.78,bottom=.27,wspace=.32)
fig.text(.06,.95,'Architecture: the limiting factor is matched evidence',fontsize=20,weight='bold')
fig.text(.06,.905,'616 experimental structure representatives; exact ancestry × species × publication comparisons',fontsize=11,color='#526B78')
for i,label in enumerate(LABELS):
    y=7-i;r=get(label,'primary','framework_mid_fraction')
    ax.barh(y,r['cohort_n'],color=C['light'],height=.57)
    ax.barh(y,r['n'],color=C['blue'],height=.57)
    ax.text(r['cohort_n']+8,y,f"{r['n']} / {r['cohort_n']}",va='center',fontsize=10)
    if r.get('inferential'):dots(bx,r,y,C['blue'])
    elif r.get('estimable'):
        dots(bx,r,y,C['gray']);bx.text(58,y,'sparse',va='center',fontsize=9,color='#6A7580')
    else:bx.text(0,y,'No identifiable estimate',ha='center',va='center',fontsize=10,color='#788692')
ax.set_yticks(range(8),LABELS[::-1]);ax.set_xlim(0,730);ax.set_ylim(-.6,7.6);ax.set_xlabel('Structures: matched / available for the residue pair')
ax.set_title('Most pairs lose all usable overlap',loc='left',fontsize=12)
bx.set_yticks(range(8),[]);bx.set_ylim(-.6,7.6);bx.set_xlim(-50,80);bx.axvline(0,c='#4D626E',lw=1);bx.grid(axis='x',alpha=.16)
bx.set_xlabel('Difference in midpoint framework contact\n(percentage points; adjusted for length)');bx.set_title('No supported architecture association',loc='left',fontsize=12)
fig.text(.06,.115,'F42 − Y42: −3.0 percentage points [−24.4, +18.3]; reach −1.02 Å [−4.39, +2.35].\nF52 − L52 has only five residual degrees of freedom, so its estimates are exploratory.',fontsize=10)
fig.text(.06,.04,'Contact = a middle CDR3 residue within 4.5 Å of framework. The middle window contains 4–5 residues.\nReach = maximum CDR3 Cα distance from the 104/118 base midpoint. Neither endpoint is a canonical kink label.\nZero overlap means this dataset cannot answer the question under these controls; it does not mean zero biological effect.',fontsize=9,color='#526B78')
save(fig,'architecture_support')

# 4. Strongest lead and its uncertainty under progressively different checks.
fig,ax=plt.subplots(figsize=(12,8.2));fig.subplots_adjust(left=.31,right=.78,top=.78,bottom=.25)
fig.text(.06,.95,'G52 versus L52 is the leading length candidate',fontsize=20,weight='bold')
fig.text(.06,.905,'The direction is fairly stable; the magnitude depends strongly on ancestry control.',fontsize=11,color='#526B78')
checks=[('marginal','Unadjusted',C['gray']),('primary','All-six masked ancestry',C['blue']),('single_site_mask','Only position 52 withheld',C['blue']),('joint_sites','Also adjust other five sites',C['blue']),('provider','Original provider gene calls',C['purple']),('provider_agreement','Provider + unique masked agreement',C['purple']),('provider_donor','Also match donor labels',C['orange'])]
for i,(stage,label,color) in enumerate(checks):
    y=6-i;r=get('G52 − L52',stage);dots(ax,r,y,color)
    ax.text(1.03,y,f"{r['effect']:+.2f} aa",transform=ax.get_yaxis_transform(),va='center',color=color,weight='bold')
    ax.text(1.03,y-.24,f"n={r['n']:,}; {int(r['studies'])} programmes",transform=ax.get_yaxis_transform(),fontsize=8,va='center',color='#526B78')
ax.set_yticks(range(7),[c[1] for c in checks][::-1]);ax.set_ylim(-.65,6.65);ax.set_xlim(-2.2,7.2);ax.axvline(0,c='#4D626E',lw=1);ax.grid(axis='x',alpha=.15)
ax.set_xlabel('G52 minus L52: conditional CDR3 length difference (amino acids)',labelpad=13)
fig.text(.06,.105,'Primary qBH = 0.0117; qBY = 0.0442. Positive in all 13 individually estimable primary programme fits.\nThe strict agreement subset includes zero; donor-controlled data cover only three programmes.',fontsize=10)
fig.text(.06,.04,'Rows are sensitivity analyses, not independent replications. Samples and controls differ; a same-row check is in the report.\nA 3.81-aa association does not mean that changing L52 to G52 will lengthen an existing CDR3.',fontsize=9,color='#526B78')
save(fig,'g52_sensitivity')

# 5. Identical-row check exposes ancestry-dependent residual associations.
fig,ax=plt.subplots(figsize=(12,8.2));fig.subplots_adjust(left=.14,right=.76,top=.77,bottom=.25)
fig.text(.06,.95,'Changing ancestry controls changes the answer',fontsize=20,weight='bold')
fig.text(.06,.905,'Each pair of estimates below uses exactly the same sequences, studies and redundancy filter.',fontsize=11,color='#526B78')
for i,label in enumerate(LABELS):
    y=7-i;r=get(label,'common_overlap_masked');s=get(label,'provider_common_overlap')
    ax.plot([r['effect'],s['effect']],[y-.12,y+.12],c='#CED7DD',lw=1,zorder=0)
    dots(ax,r,y-.12,C['blue']);dots(ax,s,y+.12,C['purple'],'s')
    ax.text(1.025,y,f"same {r['n']:,} rows",transform=ax.get_yaxis_transform(),va='center',fontsize=9,color='#526B78')
ax.set_yticks(range(8),LABELS[::-1]);ax.set_ylim(-.6,7.6);ax.set_xlim(-1.7,8.0);ax.axvline(0,c='#4D626E',lw=1);ax.grid(axis='x',alpha=.15);ax.set_xlabel('Conditional CDR3 length difference (amino acids)')
fig.legend(handles=[Line2D([0],[0],marker='o',color=C['blue'],label='Masked protein ancestry'),Line2D([0],[0],marker='s',color=C['purple'],label='Provider V/J calls')],bbox_to_anchor=(.06,.875),loc='upper left',ncol=2,frameon=False)
fig.text(.06,.10,'C55 − A55 shrinks from +2.72 to +0.06 aa; G52 − L52 shrinks from +5.38 to +1.65 aa.\nThis change cannot be attributed simply to comparing different sets of sequences.',fontsize=10)
fig.text(.06,.04,'Provider calls also see the tested residue and are not ground truth. These comparisons diagnose sensitivity to ancestry\ncontrol; they cannot prove that a residue effect is causal or that an attenuated association is entirely inherited.',fontsize=9,color='#526B78')
save(fig,'same_rows_controls')

# Additional multiple-test labels for sensitivity panels, separate from primary.
for stage in ['provider','provider_agreement','single_site_mask']:
    rows=[r for r in ROWS if r['stage']==stage and r['outcome']=='cdr3_length']
    for r,q in zip(rows,bh24([r.get('p',1) for r in rows],m=8)):r['q_sensitivity_8']=float(q)
flat=pd.DataFrame([{k:v for k,v in r.items() if not isinstance(v,dict)} for r in ROWS])
flat.to_csv(R/'all_results_with_sensitivity_q.csv',index=False)

verdict={
 'F42 − Y42':'Secondary lead; primary q > 0.05',
 'G52 − L52':'Leading candidate; uncertainty remains',
 'F52 − L52':'Sensitive to ancestry control',
 'W52 − L52':'No primary support; subset-only lead',
 'C55 − A55':'Largely attenuated by gene-call control',
 'D62 − G62':'Small conditional signal; needs replication',
 'Y66 − N66':'No primary support; ancestry-sensitive',
 'R80 − S80':'Secondary candidate; strict check inconclusive'}
table=[]
for label in LABELS:
    r=get(label);s=get(label,'provider');g=get(label,'provider_agreement')
    table.append({'Contrast (IMGT)':label,'Primary effect [95% CI], aa':ci(r),'BH q / BY q':f"{r['q_primary_24']:.4f} / {r['q_BY_24']:.4f}",'Provider-call effect [95% CI], aa':ci(s),'Interpretation':verdict[label]})
table_df=pd.DataFrame(table);table_df.to_csv(R/'reader_summary.csv',index=False)
def mdtable(df):
    cols=list(df);return '| '+' | '.join(cols)+' |\n| '+' | '.join(['---']*len(cols))+' |\n'+'\n'.join('| '+' | '.join(str(v) for v in row)+' |' for row in df.itertuples(index=False,name=None))

intro='G52 versus L52 is the strongest length-associated candidate in this batch. Three contrasts pass the primary BH correction (G52/L52, D62/G62 and R80/S80); only G52/L52 also passes the more conservative BY correction for dependence among tests. None is established as a causal, germline-independent or clone-independent mechanism. No architecture association is established under the strict controls.'
audittext='The audit covered 353,493 exact-CDR3 representatives. Original provider metadata were recovered for 270,732 (76.6%). Of those, 128,425 had consistent primary V/J calls with both reference species matching the organism; 142,223 had a V-reference species mismatch. After near-CDR3 redundancy reduction, 88,589 of 269,480 representatives retained the species-matching consistent calls. These are inferred nucleotide-derived labels, not experimentally verified animal genotypes.'
masktext='Using the five tested framework positions in the ancestry calculation gives 242,278 unique nearest V assignments (68.5%). Withholding them reduces this to 181,670 (51.4%); 190,343 sequences change their best-reference tie set, including 18,203 with no shared candidate before and after masking. IMGT62 is CDR2 and was never used by the framework-only ancestry proxy. The 73 reference genes form 72 distinct complete framework profiles before masking and 68 after masking. Sequence mutations, distance and tied near-matches create substantially more ambiguity than reference identity alone.'
clonetext='No reliable clone identifier was available. The sequence analysis uses one representative per equal-length CDR3 connected component with ≤1 amino-acid substitution per edge and excludes components spanning programmes. Exact-CDR3 representatives provide a sensitivity check. Structural data were independently reduced to one best-resolution representative per equivalent near-CDR3 component. These controls reduce redundancy; they cannot establish independence of real B-cell clones. Within-clone length regression is not possible with this proxy because its definition holds length constant. Donor-label matching leaves only three informative programmes, so it does not resolve the limitation.'
architecturetext='The experimental cohort contains 674 unique domains, reduced to 616 near-CDR3 representatives (516 with a known publication; 437 publication-or-PDB groups overall). Most candidates lack both amino-acid states within the same publication, species and masked V/J ancestry group. G52/L52, W52/L52, C55/A55 and R80/S80 have zero such overlap. D62/G62 has five overlapping structures and Y66/N66 fourteen, but the length/covariate adjustment exhausts their residual degrees of freedom. F52/L52 has nineteen structures and only five residual degrees of freedom, below the planned inferential gate.'
methodtext='This is an analysis sample, not the entire database: it reuses the existing deterministic selection of up to 50,000 domains per source study, followed by exact- and near-CDR3 redundancy filters. All VHH hallmark groups are eligible. For each contrast, only the two named amino-acid states are compared. The primary sequence estimator compares rows within the exact original source-study link set × full masked V tie set × J tie set × species. It also adjusts for V/J mismatch counts. Related studies share one uncertainty cluster (Hanke and Wang/Zhang programmes); multi-study sequence links remain one observation. Structural comparisons use publication/PDB groups and also adjust for CDR3 length with a cubic spline. Only strata containing both residue states contribute. Uncertainty uses study-clustered CR1 t intervals. The testing p value is the larger of the t-test and null-imposed cluster-score sign-flip p values. The latter assumes symmetric programme-level errors; enumeration does not make this an exact randomized-experiment test. At least five informative programmes and eight residual degrees of freedom are required for inferential status.'
limits='The primary sample includes 36,771 known synthetic CeVICA representatives; excluding them leaves the G52/L52 estimate essentially unchanged at +3.81 aa. That exclusion alone does not establish a natural-only cohort. This is targeted follow-up of data already explored, not a held-out replication. BH correction covers the 24 planned contrast × endpoint tests, not all previous project searches. The BY calculation is a separate, more conservative dependence sensitivity. Non-identifiable or sparse tests count as p=1 in that correction, but are displayed as unavailable rather than biological nulls. Provider and agreement sensitivity p values are corrected separately across eight length contrasts; none passes that separate BH family. Pointwise t intervals are not simultaneous and do not invert the conservative combined p value, so an interval can exclude zero while its p/q fails the evidence gate. Species and donor metadata are incomplete; cross-species nearest-alpaca ancestry is especially uncertain. Missing IMGT62 can be a numbered CDR2 gap, not a failed residue measurement. Structures are selected experimental/engineered molecules and may include antigen or crystal-environment effects.'
nexttext='Prioritize G52/L52 for a genuinely independent cohort with species-specific nucleotide germline assignments and donor/clone identifiers. Inspect the contrary provider-controlled study, PRJDB13473, before fitting another global interaction model. Keep D62/G62 and R80/S80 as smaller secondary candidates. Treat C55 as a cysteine-topology hypothesis rather than a validated independent length rule. For architecture, the missing resource is matched variation: seek or generate pairs in the same independently assigned germline and study that vary at the target residue, with independent CDR3 lineages and comparable lengths. Fit loop-contact and reach outcomes first; add explicit kink geometry only after measuring it. An engineered residue swap can test accommodation, conformation and stability across fixed loop lengths; it cannot itself change the encoded CDR3 length. Use prediction models to select such experiments, not as independent proof of the discovered association.'

md=f'''# Batch 1 — germline audit and CDR3 associations

Executed 27 November 2026. IMGT positions 42, 52, 55, 62, 66 and 80. All VHHs; no tetrad-specific restriction.

## What the batch establishes

{intro}

![Length associations](figures/length_associations.png)

{mdtable(table_df)}

The primary controlled estimates are conditional mean differences, not exact-length prediction accuracy, structural necessity, or the effect of experimentally changing a residue.

## Germline assignment audit

{audittext}

{masktext}

251,050 metadata-linked sequences have an alternate V call; this does not automatically mean an equal-quality assignment. For 17,716 sequences, the primary and second support values are equal to within 0.01 log10 units. These are descriptive provider-score flags, not calibrated confidence probabilities. Provider calls agree with at least one masked protein candidate for 182,794 of 270,519 sequences with consistent primary V/J labels (67.6%). The masked median framework distance is nine amino acids. A unique nearest reference is therefore not sufficient to call the germline confidently.

![Assignment audit](figures/assignment_audit.png)

## Length: the leading signal and what weakens it

G52/L52 has a primary difference of **+3.81 aa [2.19, 5.43]**, qBH=0.0117 and qBY=0.0442, using 111,192 overlapping representatives across 15 programmes. It is positive in all 13 individually estimable programme fits. Leaving out any one programme gives +3.11 to +4.23 aa. Effective programme support is about 6.2, reflecting unequal contributions; the largest supplies 26.8% of residual exposure information.

The magnitude drops to **+2.10 aa** when only position 52 is withheld from ancestry assignment, and **+2.67 aa** when the other five target sites are also adjusted. With original species-matching provider V/J calls it is **+1.74 aa [0.29, 3.20]**, using 47,611 representatives across seven programmes. Its conservative p=0.0313 does not pass the separate eight-sensitivity BH correction. In the stricter provider/unique-masked agreement subset it is **+0.92 aa [−0.64, 2.49]**, so that subset does not establish the effect. Donor matching gives +1.63 aa [−1.63, 4.89] from only three programmes. This is the best follow-up candidate, not a finished discovery.

![G52 sensitivities](figures/g52_sensitivity.png)

R80/S80 and D62/G62 pass the primary BH screen, with −1.01 aa and +0.56 aa respectively, but do not pass BY and remain inconclusive under the strict agreement checks. F42/Y42 is directionally interesting but misses the primary correction. F52/L52 and Y66/N66 are strongly ancestry-sensitive. W52/L52 becomes more negative in the strict agreement subset (−1.25 aa), but its primary test fails; that subset result is a secondary hypothesis, not a rescued primary finding.

## Is the attenuation just a different sample?

No: an additional check iteratively retained rows that had residue-state overlap under both ancestry definitions, then fit both controls to exactly the same rows. For C55/A55, 37,582 identical rows give +2.72 aa with masked protein ancestry versus +0.06 aa with original provider calls. For G52/L52 the corresponding same-row contrast is +5.38 versus +1.65 aa. The precise row counts for every contrast are in the downloadable results. Provider calls use the tested residue and may over-control or misclassify ancestry, while broad masking may under-control it. Neither is a gold standard; the discrepancy is a finding that must guide follow-up.

![Same-row ancestry comparison](figures/same_rows_controls.png)

## Architecture: inconclusive, not disproven

{architecturetext}

F42/Y42 is the only pair with adequate residual information for the planned architecture inference: 32 structures in ten groups. Its adjusted contact difference is −3.0 percentage points [−24.4, +18.3], and reach difference −1.02 Å [−4.39, +2.35]. Neither supports an association. The broad unadjusted F42/Y42 contact difference is +32.5 percentage points, but the fully controlled sample is much smaller; loss of significance cannot be interpreted as proof that ancestry explains the entire raw difference.

![Architecture support](figures/architecture_support.png)

Midpoint contact measures the fraction of CDR3 residues within ±2 positions of its geometric midpoint that have a framework heavy-atom contact within 4.5 Å: five residues for odd lengths and four for even lengths. Reach is the maximum CDR3 Cα distance from the midpoint of Cα positions 104 and 118. Architecture models condition on length. These measurements capture local fold-back and extension, **not a canonical kink/extended base classification**, and no predicted structures were treated as experimental evidence.

## What “controlling clones” means here

{clonetext}

## Design, uncertainty and limitations

{methodtext}

{limits}

## Next batch

{nexttext}

## Files and reproducibility

- [Visual report](report.html), [primary results](primary_results.csv), [all results with sensitivity q values](all_results_with_sensitivity_q.csv), [reader summary](reader_summary.csv).
- [Per-study estimates](per_study.csv), [leave-one-programme-out estimates](leave_one_study_out.csv), [audit-driven sensitivity results](audit_sensitivity.csv).
- [Gene × site × amino-acid state counts](gene_site_state_counts.csv), [experimental structures in overlap cells](experimental_structure_overlap.csv), [assignment by species](assignment_by_species.csv), [reference profile collisions](reference_profile_collisions.csv).
- [Frozen protocol and recorded clarifications](../PROTOCOL.md), [verification checks](verification.json). Data snapshots remain in `data_library/derived/germline-batch1-v1`; no source rows were overwritten.

All estimates were generated locally from existing sequence and experimental structure data. No designer rules, prediction scores, external services or paid modelling jobs were changed or launched. This batch does not assess literature novelty.
'''
# Pull potentially changing counts directly from results rather than hand-copying.
c=get('C55 − A55','common_overlap_masked')['n'];md=md.replace('37,582 identical rows',f'{c:,} identical rows')
(R/'REPORT.md').write_text(md)

def figure(name,alt):
    svg=(R/'figures'/f'{name}.svg').read_text();svg=svg[svg.index('<svg'):]
    svg=re.sub(r'id="([^"]+)"',lambda m:f'id="{name}_{m[1]}"',svg)
    svg=re.sub(r'url\(#([^)]+)\)',lambda m:f'url(#{name}_{m[1]})',svg)
    svg=re.sub(r'href="#([^"]+)"',lambda m:f'href="#{name}_{m[1]}"',svg)
    return f'<figure aria-label="{html.escape(alt)}">{svg}<figcaption>{html.escape(alt)} · <a href="figures/{name}.png">PNG</a> · <a href="figures/{name}.svg">SVG</a></figcaption></figure>'
def p(text):return '<p>'+html.escape(text)+'</p>'
def paras(text):return ''.join(p(s) for s in text.split('\n\n') if s)
cards='''<div class="cards"><div><b>269,480</b><span>Sequence representatives</span></div><div><b>616</b><span>Experimental structure representatives</span></div><div><b>3 / 24</b><span>Primary tests pass BH; one passes BY</span></div><div><b>0</b><span>Established architecture associations</span></div></div>'''
htmltable=table_df.to_html(index=False,escape=True,border=0,classes='results')
interactive=[]
for r in ROWS:
    interactive.append({k:r.get(k) for k in ['outcome','contrast','stage','effect','low','high','n','studies','inferential','reason','p','q_primary_24','q_BY_24','q_sensitivity_8']})
scriptdata=json.dumps(interactive,allow_nan=False).replace('</','<\/')
style='''*{box-sizing:border-box}body{margin:0;background:#f5f8fa;color:#172f3d;font:16px/1.65 system-ui,-apple-system,sans-serif}main{max-width:1230px;margin:auto;padding:48px 28px 80px}header{padding:0 0 30px}.eyebrow{color:#0866d9;text-transform:uppercase;letter-spacing:.13em;font-size:12px;font-weight:750}h1{font-size:46px;line-height:1.13;letter-spacing:-.035em;max-width:920px;margin:16px 0}h2{font-size:29px;line-height:1.2;letter-spacing:-.02em;margin:0 0 20px}h3{font-size:20px;margin:28px 0 10px}.lead{font-size:20px;max-width:1000px}p{max-width:1030px;margin:12px 0 20px}.muted,figcaption{color:#526b78;font-size:13px}nav{display:flex;flex-wrap:wrap;gap:10px;margin:24px 0}nav a,.download{padding:9px 15px;background:white;border:1px solid #ccd9e0;border-radius:8px;text-decoration:none}a{color:#0866d9}section{background:white;border:1px solid #dce5eb;border-radius:15px;padding:30px;margin:24px 0;scroll-margin-top:15px}.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:12px}.cards div{padding:19px;background:#eaf1f6;border-radius:10px}.cards b{display:block;font-size:30px;line-height:1.25}.cards span{font-size:12px;display:block;margin-top:8px}.note{background:#fff5df;border-left:4px solid #c76109;padding:16px 20px;border-radius:4px}.key{background:#edf4ff;border-left:4px solid #0866d9;padding:16px 20px}figure{margin:26px -10px 20px}figure svg{width:100%;height:auto;display:block}figcaption{padding:0 10px}table{width:100%;border-collapse:collapse;font-size:13px;line-height:1.5}td,th{border-bottom:1px solid #dce5eb;text-align:left;padding:12px 10px;vertical-align:top}thead{background:#eaf1f6}tbody tr:nth-child(even){background:#f7f9fb}.scroll{overflow:auto}select{font:inherit;padding:8px;margin:4px 18px 12px 6px;max-width:100%;border:1px solid #bacbd5;border-radius:7px}ul{padding-left:22px}footer{font-size:13px;color:#526b78}@media(max-width:750px){main{padding:25px 12px}h1{font-size:34px}section{padding:21px 15px}.cards{grid-template-columns:repeat(2,1fr)}.lead{font-size:18px}}@media print{body{background:white}main{padding:0}nav,.filters{display:none}section{border:0;padding:0;break-inside:avoid}figure{break-inside:avoid}h1{font-size:32px}.cards{break-inside:avoid}}'''
js='''const rows=DATA;const outcome=document.querySelector('#outcome'),stage=document.querySelector('#stage'),body=document.querySelector('#test-body');
const labels={cdr3_length:'CDR3 length (amino acids)',framework_mid_fraction:'Midpoint framework contact (percentage points)',reach:'Reach (Å)'};
for(const [value,label] of Object.entries(labels)){const o=new Option(label,value);outcome.add(o)}
const stageNames={marginal:'Unadjusted',study_only:'Study control only',primary:'Primary: masked ancestry + study',all_exact:'Without near-CDR3 reduction',unmasked_proxy:'Ancestry includes tested residues',joint_sites:'Also control other five sites',without_cevica:'Exclude synthetic CeVICA',provider:'Species-matching provider gene calls',provider_donor:'Provider genes + donor labels',alpaca:'Alpaca-only sensitivity',unique_masked_V:'Unique masked V candidates',known_publication:'Known publications only',no_extra_bond_observed:'No extra disulfide observed',provider_cohort_masked:'Provider-eligible rows: masked ancestry',provider_agreement:'Provider / masked assignment agreement',close_reference:'At most five framework mismatches',single_site_mask:'Withhold only the tested site',common_overlap_masked:'Same rows: masked ancestry',provider_common_overlap:'Same rows: provider gene calls'};for(const value of [...new Set(rows.map(r=>r.stage))])stage.add(new Option(stageNames[value]??value,value));stage.value='primary';
const fmt=v=>v==null?'—':Number(v).toFixed(3);function draw(){body.replaceChildren();for(const r of rows.filter(r=>r.outcome===outcome.value&&r.stage===stage.value)){const tr=document.createElement('tr');const status=r.effect==null?'Not identifiable':r.inferential===false?'Sparse / descriptive':'Estimable';for(const t of [r.contrast,fmt(r.effect),r.low==null?'—':`[${fmt(r.low)}, ${fmt(r.high)}]`,r.n??'—',r.studies??'—',fmt(r.p),fmt(r.q_primary_24??r.q_sensitivity_8),status]){const td=document.createElement('td');td.textContent=t;tr.append(td)}body.append(tr)}if(!body.children.length){const tr=document.createElement('tr'),td=document.createElement('td');td.colSpan=8;td.textContent='This analysis was not run for this outcome. Select another analysis.';tr.append(td);body.append(tr)}}outcome.addEventListener('change',draw);stage.addEventListener('change',draw);draw();'''.replace('DATA',scriptdata)
page=f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>VHH batch 1 — germline audit and CDR3 associations</title><style>{style}</style></head><body><main><header><div class="eyebrow">VHH Designer · Analysis batch 1 · 27 November 2026</div><h1>Which residue associations survive ancestry controls?</h1><p class="lead">{html.escape(intro)}</p><nav><a href="#length">Length findings</a><a href="#audit">Germline audit</a><a href="#architecture">Experimental architecture</a><a href="#explore">All tests</a><a href="#methods">Methods & files</a></nav>{cards}</header>
<section id="length"><h2>G52 leads; several apparent effects shrink</h2>{figure('length_associations','First residue minus second. Blue is the primary test; purple is the species-matching provider-call sensitivity.')}<div class="scroll">{htmltable}</div><p class="muted">All positions use IMGT. The intervals are pointwise; BH and BY account for the 24 planned tests. Purple uses fewer sequences. None of these estimates is a mutation effect or an exact-length prediction score.</p><h3>Follow the strongest signal through the controls</h3>{figure('g52_sensitivity','The G52 signal remains a candidate; agreement and donor sensitivities leave substantial uncertainty.')}<p class="note">No length contrast passes every stringent check. The provider and strict-agreement analyses also have their own eight-test BH correction; none passes those sensitivity families. No claim of novelty or independent replication is made.</p><h3>The ancestry sensitivity is visible on identical rows</h3>{figure('same_rows_controls','Changing the ancestry control on exactly the same rows materially changes several associations.')}<p>For C55/A55, masked ancestry gives +2.72 aa while provider calls give +0.06 aa on the same {c:,} rows. G52/L52 retains +1.65 aa in the analogous same-row provider check. Provider labels are inferred and use the tested residue; this does not prove that all attenuation is inherited.</p></section>
<section id="audit"><h2>Audit germline labels before interpreting residues</h2>{p(audittext)}{figure('assignment_audit','About half of the protein assignments are tied after the candidate positions are withheld.')} {p(masktext)}<div class="note">A unique nearest reference is not a validated germline. The median masked-framework distance is nine amino acids. The available protein reference panel is alpaca-only; there is no calibrated assignment accuracy or verified animal genotype in this batch.</div><h3>Clone effects are only partly addressed</h3>{p(clonetext)}</section>
<section id="architecture"><h2>There is not enough matched structural variation</h2>{p(architecturetext)}{figure('architecture_support','Zero matched overlap is a data limitation, not evidence of no structural role.')}<p>F42/Y42 is the only contrast with adequate residual information for the planned architecture inference: 32 structures in ten groups. Contact difference: −3.0 percentage points [−24.4, +18.3]. Reach difference: −1.02 Å [−4.39, +2.35]. Both remain inconclusive.</p><p class="note">These outcomes measure local midpoint contact and extension. They do not classify the canonical base kink, measure folding success, or prove that a longer loop requires a specific contact. No predicted structures were used as experimental evidence.</p></section>
<section id="explore"><h2>Explore every estimate</h2><div class="filters"><label>Outcome <select id="outcome"></select></label><label>Analysis <select id="stage"></select></label></div><div class="scroll"><table><thead><tr><th>Contrast</th><th>Effect</th><th>95% interval</th><th>Matched N</th><th>Programmes / groups</th><th>Conservative p</th><th>BH q</th><th>Status</th></tr></thead><tbody id="test-body"></tbody></table></div><p class="muted">Primary q uses 24 tests. Provider, strict-agreement and single-site sensitivity q values use their own eight-test families. A blank q means no multiplicity claim for that exploratory sensitivity. Sparse tests are assigned p=1 in primary correction; they are not biological nulls.</p><noscript><p>Enable JavaScript for the explorer, or open the CSV files below. All main figures and findings remain visible.</p></noscript></section>
<section id="methods"><h2>Methods, limits and the next experiment</h2>{p(methodtext)}{p(limits)}<h3>The next step that would strengthen the claim</h3>{p(nexttext)}<h3>Read, download and reproduce</h3><ul><li><a href="REPORT.md">Full written report</a> · <a href="reader_summary.csv">Reader summary</a></li><li><a href="primary_results.csv">24 primary results</a> · <a href="all_results_with_sensitivity_q.csv">Every result and sensitivity</a></li><li><a href="per_study.csv">Per-study estimates</a> · <a href="leave_one_study_out.csv">Leave-one-programme-out estimates</a></li><li><a href="gene_site_state_counts.csv">Germline × site × amino-acid counts</a> · <a href="experimental_structure_overlap.csv">Specific structures with matched variation</a></li><li><a href="assignment_by_species.csv">Assignment audit by species</a> · <a href="reference_profile_collisions.csv">Reference profile collisions</a></li><li><a href="../PROTOCOL.md">Protocol and recorded clarifications</a> · <a href="verification.json">Verification checks</a></li></ul></section><footer>Computed from existing local sequence and experimental structure data. The designer remains unchanged. No external model jobs were launched.</footer></main><script>{js}</script></body></html>'''
(R/'report.html').write_text(page)
(R/'report_explorer.js').write_text(js)
manifest={'date':'2026-11-27','primary_tests':24,'all_estimates':len(ROWS),'figures':[p.name for p in (R/'figures').glob('*.png')],'inputs':{str(p.relative_to(ROOT)):{'size_bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in [D/'sequences.parquet',D/'structures.parquet',D/'provider_calls.parquet',HERE/'PROTOCOL.md']},'primary_BH_pass':[r['contrast'] for r in P if r['q_primary_24']<.05],'primary_BY_pass':[r['contrast'] for r in P if r['q_BY_24']<.05]}
dump(R/'run_manifest.json',manifest)
print(json.dumps({'report':str(R/'report.html'),'figures':len(manifest['figures']),'primary_BH_pass':manifest['primary_BH_pass'],'primary_BY_pass':manifest['primary_BY_pass']},indent=2))
