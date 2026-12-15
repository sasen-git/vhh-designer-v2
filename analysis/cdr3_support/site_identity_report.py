"""Publication-ready three-residue-bin figures and a portable analysis report."""
import argparse,base64,json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.patches import Rectangle
import site_identity as main

R=main.R
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                    'axes.labelcolor':'#173443','text.color':'#173443','xtick.color':'#49616d','ytick.color':'#173443',
                    'axes.edgecolor':'#cbd6dc','savefig.facecolor':'white','svg.fonttype':'none'})
CMAP=LinearSegmentedColormap.from_list('vhh_frequency',['#f2f6f8','#b7d7e8','#559abe','#1b5884','#07334e'])


def save(fig,name):
    for ext in ['png','svg','pdf']:fig.savefig(R/f'{name}.{ext}',dpi=180,bbox_inches='tight')
    plt.close(fig)


def frequencies():
    d=pd.read_csv(R/'length_bin_amino_acids.csv');names={42:'FR2 · hallmark',52:'FR2 · hallmark',55:'FR2 · possible cysteine anchor',57:'CDR2',66:'FR3 · beside CDR2'}
    for value,suffix,title in [('frequency','','Observed amino-acid frequencies'),('equal_study_frequency','-study-balanced','Frequencies with equal weight per study')]:
        fig,axes=plt.subplots(5,2,figsize=(13,14.2));fig.subplots_adjust(left=.10,right=.97,top=.87,bottom=.065,wspace=.23,hspace=.72)
        for i,pos in enumerate(main.PRIMARY):
            dd=d[d.position==pos]
            rank=dd.groupby(['cohort','aa']).apply(lambda x:np.average(x.frequency,weights=x.denominator),include_groups=False).groupby('aa').max()
            aas=rank.nlargest(4 if pos in [42,52] else 5).index.tolist();labels=aas+['Other']
            for j,cohort in enumerate(['structures','repertoire']):
                g=dd[dd.cohort==cohort];mat=g.pivot(index='aa',columns='bin_index',values=value)
                values=np.vstack([mat.loc[aas].to_numpy(),mat.loc[~mat.index.isin(aas)].sum(axis=0).to_numpy()])*100
                ax=axes[i,j];im=ax.imshow(values,vmin=0,vmax=100,cmap=CMAP,aspect='auto')
                ax.set_yticks(range(len(labels)),labels);n=g.groupby('bin_index').denominator.first().reindex(range(6)).to_numpy()
                ax.set_xticks(range(6),[f'{label}\nn={den:,}'for label,den in zip(main.LABELS,n)],fontsize=9)
                ax.set_title(f'IMGT {pos}   {names[pos]}',loc='left',fontweight='bold',fontsize=11,pad=10)
                for yy in range(len(labels)):
                    for xx in range(6):
                        v=values[yy,xx];ax.text(xx,yy,f'{v:.0f}%',ha='center',va='center',color='white'if v>=50 else'#173443',fontsize=10)
                for side in ax.spines.values():side.set_visible(False)
                if cohort=='structures':ax.add_patch(Rectangle((4.5,-.5),1,len(labels),fill=False,edgecolor='#c56a00',lw=2,clip_on=False))
        fig.suptitle(title+' in three-residue CDR3 bins',x=.10,ha='left',y=.99,fontsize=18,fontweight='bold')
        fig.text(.10,.963,'Each column describes amino-acid identity at one outside position. Counts exclude unknown or unobserved site identities.',fontsize=10)
        for x,label,sub in [(.10,'EXPERIMENTAL STRUCTURES','674 domains · 464 publication/PDB groups'),(.585,'BROADER SEQUENCE SAMPLE','330,836 representatives · 13 programmes')]:
            fig.text(x,.935,label,fontsize=12,fontweight='bold');fig.text(x,.913,sub,fontsize=10,color='#49616d')
        fig.text(.10,.012,'Orange border: only 19 structures in the longest bin. Frequencies describe sampled sequences; they are not folding probabilities.',fontsize=10)
        save(fig,'site-amino-acids-3aa'+suffix)
    # Expose the non-monotonic 52 pattern with study-balanced uncertainty.
    fig,axes=plt.subplots(1,2,figsize=(12,4.7),sharey=True)
    colors={'L':'#7040a0','F':'#cc6000','G':'#0069a6','W':'#56705d'}
    for ax,cohort in zip(axes,['structures','repertoire']):
        for aa in ['L','F','G','W']:
            s=d[(d.position==52)&(d.cohort==cohort)&(d.aa==aa)].sort_values('bin_index')
            ax.plot(s.bin_index,s.equal_study_frequency*100,'o-',color=colors[aa],label=aa,lw=2,ms=5)
            ax.fill_between(s.bin_index,s.equal_study_low*100,s.equal_study_high*100,color=colors[aa],alpha=.10)
        ax.set_xticks(range(6),main.LABELS);ax.set_ylim(0,100);ax.grid(axis='y',alpha=.15)
        ax.set_title('Experimental structures'if cohort=='structures'else'Broader repertoire sample',loc='left',fontweight='bold')
        ax.set_xlabel('CDR3 length (residues)');ax.legend(ncol=4,frameon=False)
    axes[0].set_ylabel('Equal-study amino-acid frequency (%)')
    fig.suptitle('Position 52 changes identity across the length range',x=.07,ha='left',y=1.05,fontsize=16,fontweight='bold')
    fig.text(.07,-.04,'Shading: study-bootstrap 95% intervals, conditional on these sampled studies. The timing of the F-to-G transition differs between cohorts.',fontsize=9)
    fig.tight_layout();save(fig,'position52-length-transition')


def prediction_figures():
    c=pd.read_csv(R/'prediction_comparisons.csv')
    keys=['length_given_tetrad','tetrad_given_length','cdr3_given_length_tetrad','ends_given_length_tetrad']
    labels=['Length\nbeyond tetrad','Tetrad\nbeyond length','CDR3 composition\n+ ends','CDR3 ends\nonly']
    fig,axes=plt.subplots(1,2,figsize=(12.4,5.5),sharey=True)
    matrices=[]
    for cohort in ['structures','repertoire']:
        z=c[(c.cohort==cohort)&c.comparison.isin(keys)];mat=z.pivot(index='position',columns='comparison',values='relative_loss_reduction').loc[main.PRIMARY,keys]*100;matrices.append(mat)
    extent=max(10,float(max(abs(m.to_numpy()).max()for m in matrices)));norm=TwoSlopeNorm(vmin=-extent,vcenter=0,vmax=extent)
    for ax,cohort,mat in zip(axes,['structures','repertoire'],matrices):
        im=ax.imshow(mat,cmap='RdBu',norm=norm,aspect='auto')
        for i,pos in enumerate(main.PRIMARY):
            for j,key in enumerate(keys):
                z=c[(c.cohort==cohort)&(c.position==pos)&(c.comparison==key)].iloc[0]
                text=f'{mat.iloc[i,j]:+.1f}%'+('\n●'if z.gain_nats>0 and z.q_joint<.05 else'')
                ax.text(j,i,text,ha='center',va='center',color='white'if abs(mat.iloc[i,j])>.6*extent else'#173443',fontsize=11)
        ax.set_xticks(range(len(keys)),labels,fontsize=10);ax.set_yticks(range(5),['IMGT '+str(p)for p in main.PRIMARY]);ax.set_title('Held-out structural studies'if cohort=='structures'else'Held-out repertoire programmes',loc='left',fontweight='bold',pad=15)
    fig.suptitle('Which inputs improve amino-acid prediction on unseen studies?',x=.06,ha='left',y=1.04,fontsize=16,fontweight='bold')
    fig.text(.06,-.01,'Blue: lower prediction error. Red: higher error. ● = positive gain with joint BH q < 0.05. Every comparison also includes target-masked ancestry.',fontsize=9)
    fig.text(.06,-.055,'At 42 and 52, tetrad predictors contain only the other three hallmark residues. Improvements are model comparisons, not causal effects.',fontsize=9)
    fig.subplots_adjust(left=.09,right=.97,top=.85,bottom=.20,wspace=.20);save(fig,'site-identity-predictor-gains')
    standalone=pd.read_csv(R/'standalone_prediction_scores.csv')
    fig,axes=plt.subplots(1,2,figsize=(12.4,4.5),sharey=True)
    for ax,cohort in zip(axes,['structures','repertoire']):
        s=standalone[standalone.cohort==cohort].pivot(index='position',columns='model',values='log_loss').loc[main.PRIMARY]
        for j,(key,label,color)in enumerate([('L','Length','#c17600'),('T','Other tetrad sites','#0068a2'),('C_E','CDR3 composition + ends','#9a348b')]):
            improvement=(1-s[key]/s.prior)*100
            ax.bar(np.arange(5)+(j-1)*.25,improvement,width=.23,color=color,label=label)
        ax.set_xticks(range(5),['IMGT '+str(p)for p in main.PRIMARY]);ax.axhline(0,color='#8da0aa',lw=1);ax.grid(axis='y',alpha=.15)
        ax.set_title('Experimental structures'if cohort=='structures'else'Broader repertoire sample',loc='left',fontweight='bold')
    axes[0].set_ylabel('Lower held-out error versus frequency-only baseline (%)')
    fig.suptitle('The tetrad is the strongest standalone input in these benchmarks',x=.07,ha='left',y=1.05,fontsize=16,fontweight='bold')
    handles,labels=axes[0].get_legend_handles_labels();fig.legend(handles,labels,loc='lower left',bbox_to_anchor=(.06,-.08),ncol=3,frameon=False)
    fig.text(.07,-.12,'No ancestry predictors in this comparison. This information can include inherited associations. At a tetrad target, its own identity is excluded.',fontsize=9)
    fig.tight_layout();save(fig,'site-identity-standalone-inputs')


def table(headers,rows):
    return '\n'.join(['| '+' | '.join(headers)+' |','|'+'|'.join(['---']*len(headers))+'|']+['| '+' | '.join(map(str,r))+' |'for r in rows])


def report():
    meta=json.loads((R/'cohorts.json').read_text());scores=pd.read_csv(R/'prediction_scores.csv');comp=pd.read_csv(R/'prediction_comparisons.csv');scan=pd.read_csv(R/'controlled_identity_associations.csv')
    freq=pd.read_csv(R/'length_bin_amino_acids.csv');nl=pd.read_csv(R/'nonlinear_comparisons.csv')if(R/'nonlinear_comparisons.csv').exists()else pd.DataFrame()
    rows=[]
    for cohort in ['structures','repertoire']:
        for pos in main.PRIMARY:
            s=scores[(scores.cohort==cohort)&(scores.position==pos)].set_index('model')
            z=comp[(comp.cohort==cohort)&(comp.position==pos)&(comp.comparison=='cdr3_given_length_tetrad')].iloc[0]
            rows.append([cohort,pos,f'{s.loc["A_L","log_loss"]:.3f}',f'{s.loc["A_T","log_loss"]:.3f}',f'{s.loc["A_C_E","log_loss"]:.3f}',f'{s.loc["A_L_T","log_loss"]:.3f}',f'{s.loc["full","log_loss"]:.3f}',f'{z.relative_loss_reduction*100:+.1f}%'])
    mt=table(['Cohort','Site','Ancestry + length','Ancestry + tetrad','Ancestry + CDR3','Ancestry + length + tetrad','All inputs','CDR3 gain beyond length+tetrad'],rows)
    nr=[]
    for z in nl.itertuples():nr.append([z.cohort,f'{z.aa}{z.position}',f'{100*z.relative_reduction:+.1f}%',f'{z.low:+.4f} to {z.high:+.4f}',f'{z.q_joint:.3g}',f'{z.positive_groups}/{z.groups}'])
    nt=table(['Cohort','Target identity','CDR3 Brier-error reduction','95% interval for absolute gain','Joint q','Groups improved'],nr)if len(nr)else'Nonlinear diagnostics were not run.'
    cy=pd.read_csv(R/'cysteine_presence_comparisons.csv')
    ct=table(['Cohort','Comparison','Error reduction','Joint q'],[[z.cohort,z.before+' → '+z.after,f'{z.relative_gain*100:+.1f}%',f'{z.q_joint:.3g}']for z in cy.itertuples()])
    text=f'''# Outside-site amino acids across finer CDR3-length bins

Completed 24 November 2026. All VHH contexts; no selected hallmark-family restriction. The primary five sites are IMGT 42, 52, 55, 57 and 66; exported frequency matrices and the controlled association scan cover all 107 previously eligible outside positions.

**Main result:** the remaining tetrad is the strongest standalone input among length, tetrad and CDR3 descriptors at all five sites in both cohorts. Fine length bins expose a non-monotonic F52 peak and a rise in G52. CDR3 endpoint information helps 42/66 in the structural cohort but does not show the same incremental performance in the broader repertoire. CDR3 cysteine is the clearest specific chemical association with C55. No new exact amino-acid rule is established by the controlled structural scan.

## Finer bins reveal transitions that a short/long split hides

![Three-residue-bin amino-acid frequencies](site-amino-acids-3aa.png)

The six bins are **9–11, 12–14, 15–17, 18–20, 21–23 and 24–26 residues**. Structural counts are 87, 128, 193, 178, 69 and 19 before per-site missing/unknown exclusions. Percentages describe recognized amino-acid identities at observed sites; the full CSV preserves each denominator and missing count. “Other” combines the remaining recognized amino acids, not missing data.

At **52**, the structural data shift from predominantly L in shorter loops, through an F-rich intermediate range, to G in the longest loops. F is **not** monotonically increasing: its structural frequencies are 17%, 21%, 51%, 54%, 30% and 5%, whereas G rises from 2% to 79%. The broader repertoire also shifts toward G with length, but F peaks earlier. This is a descriptive association and can reflect changing scaffold and study composition.

At **42**, F increases while Y decreases. At **55**, C increases; this is cysteine identity, not proof of a formed disulfide. At **57**, T decreases and S tends to increase. At **66**, Y increases and then approximately plateaus. The 19-domain longest structural bin does not provide precise universal proportions.

![Position 52 with equal-study frequencies and uncertainty](position52-length-transition.png)

The second figure weights studies equally within each bin, with study-bootstrap intervals. The [complete study-balanced heatmaps](site-amino-acids-3aa-study-balanced.png) help distinguish sequence-count patterns from dominance by large studies. Weighting cannot remove all inherited or study-specific differences.

## What predicts the amino acid after accounting for ancestry?

![Standalone input comparison](site-identity-standalone-inputs.png)

![Held-out predictive gains](site-identity-predictor-gains.png)

Models predict **amino-acid identity**, not folding, binding or contact. The table reports held-out multiclass log loss: lower is better, and comparisons should be made within the same site/cohort. “CDR3” includes its 20 amino-acid fractions and first/last three identities. “Ancestry” includes species where available and target-masked V/J amino-acid reference proxies. These are not validated germline assignments.

{mt}

The full model is not automatically the best model. Adding many correlated sequence descriptors can worsen predictions on unseen studies. The comparison table and figure show the added value of length, tetrad, composition and endpoints separately, rather than interpreting feature coefficients as physical causes. [All paired comparisons with confidence intervals and corrected q-values](prediction_comparisons.csv).

At sites 42 and 52, the predicted site is removed from the tetrad; the model uses the other three positions. The target is also masked when recomputing ancestry labels and mismatch counts. No observed contact information or exact-CDR3 lookup is used.

The marginal length trend and its additional predictive value are different questions. Beyond ancestry+tetrad, length lowers repertoire prediction error by about 1.7% at 42 (joint q≈0.029), and 1.9% at 52 (q≈0.057). The latter is borderline after the full correction; neither establishes a causal length requirement.

## Which part of CDR3 carries the structural endpoint signal?

Using only the six end identities beyond ancestry+length+tetrad lowers structural prediction error by 6.3% at 42 (joint q≈0.0097) and 1.8% at 66 (q≈0.0084). These gains do not reproduce reliably in the broader repertoire benchmark. Adding all composition descriptors can obscure them by worsening generalization.

An exploratory leave-one-end-out and single-end analysis localizes the structural signal to **the first two CDR3 residues for site 42**, and **the last CDR3 residue for site 66**. Removing N1 or N2 worsens the 42 model (24-test diagnostic q≈0.032 and 0.023); removing the final residue worsens the 66 model (q≈0.0043). The endpoint variables are correlated, so these are predictive ablations, not mutational effects or proof of direct contacts.

For a concrete descriptive example, a CDR3 beginning with A accompanies F42 in 397/464 structural domains (85.6%); a CDR3 beginning with N accompanies Y42 in 95/106 (89.6%). In the broader prediction sample the analogous frequencies are 73.1% and 74.1%. The raw relationship therefore appears in both populations, even though incremental prediction beyond ancestry+tetrad is not comparably established in both. These percentages are unadjusted and are not probabilities of folding. The existing [novelty audit](../controlled/NOVELTY_AUDIT.md) documents closely related prior sequence/conformation work; no novelty claim is assigned here.

For site 66, the structural final-residue association is much less transferable. For example, Y66 appears in 14/22 structures ending in F (63.6%), versus 28.3% of the repertoire model sample ending in F. This divergence illustrates why a structural-cohort signal is not automatically a broad design rule. [Complete endpoint frequencies](endpoint_site_frequencies.csv) and [localization diagnostics](endpoint_localization.csv).

## Broad sequence check and independence

The frequency check contains **{meta['repertoire_frequency_n']:,} exact-CDR3 representatives from 13 sequencing programmes**, restricted to the same 9–26 length range. Five exact CDR3 matches to the structural cohort were removed. This is an existing study-balanced sample, not all sequences in the full database.

Prediction uses **{meta['repertoire_prediction_n']:,} representatives**, up to 2,000 per programme, after the existing <=1-substitution CDR3 connected-component reduction and exclusion of components shared across programmes. All representatives from a programme are held out together. Structural prediction holds linked publication/exact-CDR3 groups out together (436 groups before site-specific exclusions). Close relatives and true clone relationships can still remain; the graph is not a germline/clone assignment.

The known synthetic CeVICA programme remains included, and every programme's results are exported. A sequence-population check does not independently validate structural contacts or biological folding effects. Publication/source overlap beyond exact sequence matching is not completely resolved.

## Controlled association search

The structural scan evaluated **{len(scan):,} eligible site-amino-acid × CDR3-feature tests** across the 107-site coverage universe. Length tests adjust publication, ancestry proxies and the remaining tetrad. CDR3 composition/end tests additionally adjust a length spline. Outcomes and endpoint indicators require at least 20 examples per arm and representation in at least ten publications. Supported patterns additionally require at least eight publications varying in both predictor and target identity.

**{int(scan.supported.sum())} tests pass the joint correction and support threshold.** This is not evidence that all such biological dependencies are absent. The available within-publication and within-ancestry contrasts are much smaller than 674, and the correction covers a large exploratory search. Nominal hits must not be presented as confirmed residue recipes. [All associations, including nulls and common-support counts](controlled_identity_associations.csv).

The [staged length analysis](staged_length_associations.csv) also shows what happens when ancestry, tetrad and CDR3 composition controls are added in succession. It is a linear-trend diagnostic; non-monotonic relationships such as the F52 peak require the spline models and finer bins.

## Nonlinear follow-up

After inspecting the finer bins and initial structural models, shallow boosted models were tested for four specific identities: G52, F52, C55 and Y66. They compare ancestry+length+tetrad with the same inputs plus CDR3 composition/end identities, using the frozen held-out splits. These are explicitly exploratory diagnostics on reused test folds, not independently selected confirmatory benchmarks. Positive reduction means lower Brier error.

{nt}

The strong C55 signal prompted a further diagnostic using CDR3 cysteine presence alone, then its count/fraction. In structures, C55 occurs in 77/124 CDR3-cysteine-containing domains (62.1%), versus 3/549 without CDR3 cysteine (0.55%). The analogous model-sample repertoire frequencies are 51.0% versus 10.2%. These are sequence identities; cysteine presence alone does not prove a particular bond.

{ct}

Most of the structural C55 improvement is captured by CDR3 cysteine presence alone (about 50% lower binary prediction error; exploratory q≈0.0043). In the repertoire, the complete CDR3 descriptor set provides a small additional improvement beyond cysteine presence/count/fraction (about 2.3%; exploratory q≈0.019). This is a distributed predictive lead, not an identified residue-pair mechanism. Its apparent significance belongs to this explicitly post-hoc eight-test diagnostic family, and requires new validation. The broader baseline-to-full C55 comparison does not survive its own eight-test nonlinear correction (q≈0.108), so it should not be promoted to a generally validated model improvement.

The [standalone-input comparison](standalone_prediction_scores.csv) separately evaluates length, the remaining tetrad and CDR3 features without ancestry predictors. Its apparent predictive power can include inherited and source-specific associations. Differences between the linear and nonlinear analyses indicate model dependence, not a new mechanism by themselves.

## Statistical and practical limits

- Model scores give equal weight to held-out publication/CDR3 groups or repertoire programmes. Reported bootstrap intervals condition on fitted predictions and omit full training uncertainty; only 13 repertoire programmes are available.
- The primary model comparisons correct jointly across sites and cohorts. Nonlinear follow-ups have their own clearly labeled eight-test exploratory family. No claim of project-wide false-discovery control is made.
- Endpoint localization (24 tests) and cysteine diagnostics (eight tests) followed inspection of the initial results and reuse the held-out folds. Their q-values do not correct for every possible adaptive follow-up.
- CDR3 composition/end sequences can carry length information themselves. A weak additional length gain after CDR3 does not establish length independence.
- Ancestry adjustment describes amino-acid similarity to existing alpaca references; residual inherited, donor, antigen and engineering effects remain.
- Predictions are evaluated on the sampled sequence distribution. They do not justify editing a scaffold or certify that a graft will fold.

## Outputs and reproduction

- [All 107-site frequency matrices](length_bin_amino_acids.csv), [study-level counts](length_bin_amino_acids_by_study.csv.gz), [remaining-tetrad × length contexts](length_tetrad_context_frequencies.csv)
- [Prediction scores](prediction_scores.csv), [paired comparisons](prediction_comparisons.csv), [per-group outcomes](prediction_per_group.csv)
- [Controlled association scan](controlled_identity_associations.csv), [staged controls](staged_length_associations.csv), [nonlinear comparisons](nonlinear_comparisons.csv)
- [Cysteine diagnostic comparisons](cysteine_presence_comparisons.csv), [endpoint localization](endpoint_localization.csv), [endpoint/site frequency pairs](endpoint_site_frequencies.csv)
- [Cohort definitions](cohorts.json), [verification](verification.json)

Figures are available as PNG, SVG and PDF. The plan is `analysis/cdr3_support/SITE_IDENTITY_PROTOCOL.md`; implementation and rendering use `site_identity.py`, `site_identity_extensions.py` and `site_identity_report.py` in the project Python environment. All modelling decisions and follow-ups here are exploratory. The designer has not been changed.
'''
    (R/'README.md').write_text(text)
    (R/'parent_summary.md').write_text('''**Updated 24 November 2026:** the [three-residue-bin analysis](../site_identity/README.md) replaces the coarse visual with bins 9–11, 12–14, 15–17, 18–20, 21–23 and 24–26, plus a broader repertoire check and held-out identity models. Position 52 is non-monotonic: F peaks at intermediate lengths while G becomes more common in the longest loops. The original two-group summary below remains a coarse descriptive reference.

![Amino-acid frequencies in three-residue bins](../site_identity/site-amino-acids-3aa.png)
''')
    sections=[]
    for name,title in [('site-amino-acids-3aa','Three-residue bins'),('site-amino-acids-3aa-study-balanced','Equal study weighting'),('position52-length-transition','Position 52 transition'),('site-identity-standalone-inputs','Which input predicts best?'),('site-identity-predictor-gains','What adds information after adjustment?')]:
        image=base64.b64encode((R/(name+'.svg')).read_bytes()).decode();sections.append(f'<section><h2>{title}</h2><img alt="{title}" src="data:image/svg+xml;base64,{image}"></section>')
    html='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>VHH site identities · three-residue bins</title><style>body{margin:0;background:#f3f6f8;color:#173443;font:17px/1.6 system-ui,sans-serif}main{max-width:1250px;margin:auto;padding:40px 22px}h1{font-size:clamp(28px,4vw,46px);line-height:1.15}h2{font-size:24px}section{background:white;border:1px solid #dce4e8;border-radius:15px;padding:24px;margin:28px 0}img{width:100%;height:auto}a{color:#005c9e}small{color:#526976}.note{border-left:4px solid #bc6000;padding-left:18px}</style><main><small>VHH sequence and structure analysis · 24 November 2026</small><h1>Which amino acids accompany different CDR3 lengths?</h1><p>Six length bins, two sequence populations, and predictions tested on held-out studies. All VHH contexts are included.</p><p class="note">These figures describe amino-acid associations. They do not establish folding requirements or causal design rules. The longest structural bin contains only 19 domains.</p><p><a href="README.md">Read the full analysis, confidence intervals and limitations</a> · <a href="length_bin_amino_acids.csv">Download all 107-site matrices</a></p>'''+''.join(sections)+'</main></html>'
    (R/'site-amino-acids-3aa.html').write_text(html)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['frequencies','complete']);args=p.parse_args()
    frequencies()
    if args.mode=='complete':prediction_figures();report()
