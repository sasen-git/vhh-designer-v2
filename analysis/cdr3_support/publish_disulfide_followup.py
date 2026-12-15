"""Publish the audited follow-up, figures, and a reviewed copy of the supplied HTML."""
import base64
import hashlib
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from controlled_common import RES, DEST
from common import RESULTS, ROOT

R=RES/'disulfide_followup'
T=pd.read_csv(R/'length_contact_trends.csv',dtype={'position':str})
P=pd.read_csv(R/'profile_contrasts.csv')
F=pd.read_csv(R/'profile_study_ancestry_adjusted.csv')
META=json.loads((R/'profile_metadata.json').read_text())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                    'axes.spines.right':False,'axes.labelcolor':'#183342','text.color':'#183342',
                    'xtick.color':'#49616d','ytick.color':'#183342','axes.edgecolor':'#c9d2d8',
                    'savefig.facecolor':'white','svg.fonttype':'none'})


def row(sub,pos,out):
    return T[(T.subset==sub)&(T.position==str(pos))&(T.outcome==out)].iloc[0]


def save(fig,name):
    for ext in ['png','svg','pdf']:
        fig.savefig(R/f'{name}.{ext}',dpi=180,bbox_inches='tight')
    plt.close(fig)


def figures():
    fig,axes=plt.subplots(1,2,figsize=(12.2,5.5))
    positions=['42','52','55','57','66']
    for ax,out,scale,title in zip(axes,['any_contact','partner_count'],[100,1],
            ['Chance of contacting CDR3','Number of CDR3 partners']):
        for j,pos in enumerate(positions):
            for subset,dy,color in [('all',.12,'#165da8'),('no_extra',-.12,'#cf5b00')]:
                z=row(subset,pos,out);q=z.q_321_family if subset=='all' else z.q_joint_642_family
                ax.errorbar(z.effect*scale,j+dy,xerr=np.array([[z.effect-z.low],[z.high-z.effect]])*scale,
                            fmt='o',color=color,mfc=color if q<.05 else 'white',mec=color,ms=7,capsize=3,lw=1.7)
        ax.axvline(0,color='#8f9da5',lw=1,zorder=0);ax.set_yticks(range(5),['IMGT '+x for x in positions]);ax.invert_yaxis()
        ax.set_ylim(4.55,-.55);ax.grid(axis='y',color='#edf0f2');ax.set_title(title,loc='left',fontweight='bold',pad=17)
        ax.set_xlabel('Percentage-point change per +4 residues' if scale==100 else 'Additional partners per +4 residues',labelpad=13)
    fig.suptitle('Length-associated contacts persist without an extra disulfide',x=.06,ha='left',y=1.02,fontsize=17,fontweight='bold')
    handles=[Line2D([0],[0],color='#165da8',marker='o',ls='',label='All domains · 674'),
             Line2D([0],[0],color='#cf5b00',marker='o',ls='',label='No extra disulfide · 560'),
             Line2D([0],[0],color='#4d5960',mfc='white',marker='o',ls='',label='Open marker: does not pass correction')]
    fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.045,-.045),ncol=3,frameon=False)
    fig.text(.06,-.095,'Publication and ancestry-proxy adjusted; bars = pointwise 95% intervals. Filled: BH q < 0.05.',fontsize=9)
    fig.text(.06,-.132,'All-domain correction: 321 tests. Subset correction: 642 tests across both restrictions. Canonical bond is not excluded.',fontsize=9)
    fig.subplots_adjust(left=.09,right=.98,top=.86,bottom=.17,wspace=.32)
    save(fig,'disulfide-sensitivity')
    fig,axes=plt.subplots(1,3,figsize=(13.2,4.9),sharey=True)
    for ax,region,prefix,title in zip(axes,['framework','CDR2','intra_loop'],['fw','c2','slf'],['Framework contact','CDR2 contact','Contact within CDR3']):
        a=P[(P.analysis=='exact_length_standardized')&(P.region==region)].sort_values('bin')
        b=F[F.profile.str.startswith(prefix)].copy();b['bin']=[(int(x[-1])+.5)/10 for x in b.profile];b=b.sort_values('bin')
        for data,color,offset in [(a,'#165da8',-.008),(b,'#b03180',.008)]:
            ax.errorbar(data.bin+offset,data.effect*100,yerr=np.vstack([(data.effect-data.low)*100,(data.high-data.effect)*100]),
                        fmt='o-',color=color,ms=3.5,lw=1.2,capsize=2,alpha=.9)
        ax.axhline(0,color='#687c89',lw=1);ax.set_title(title,loc='left',fontweight='bold',pad=15)
        ax.set_xticks([.05,.25,.5,.75,.95],['Start','¼','Middle','¾','End']);ax.grid(axis='y',color='#e9edf0');ax.set_ylim(-95,105)
    axes[0].set_ylabel('C55-anchored − no extra bond observed (percentage points)')
    fig.suptitle('Placement differences remain uncertain after study and ancestry adjustment',x=.06,ha='left',y=1.02,fontsize=15,fontweight='bold')
    fig.legend(handles=[Line2D([0],[0],color='#165da8',marker='o',label='Equal weighting of 11 exact lengths'),
                        Line2D([0],[0],color='#b03180',marker='o',label='Study + ancestry proxies + exact length')],
               loc='lower left',bbox_to_anchor=(.055,-.015),ncol=2,frameon=False)
    fig.text(.06,-.065,'The two analyses use different weighting/contrasts. Bars = pointwise 95% clustered intervals; none of 30 adjusted tests passes BH correction.',fontsize=9)
    fig.subplots_adjust(left=.08,right=.99,top=.82,bottom=.16,wspace=.12)
    save(fig,'c55-placement-audit')


def md_table(headers,rows):
    return '\n'.join(['| '+' | '.join(headers)+' |','|'+'|'.join(['---']*len(headers))+'|']+['| '+' | '.join(map(str,r))+' |' for r in rows])


def report():
    table=[]
    for pos,out in [('52','any_contact'),('52','partner_count'),('57','any_contact'),('57','partner_count'),('66','any_contact'),('66','partner_count'),('42','partner_count'),('55','partner_count')]:
        z=row('no_extra',pos,out);scale=100 if out=='any_contact' else 1;unit=' pp' if scale==100 else ' partners'
        table.append([pos,'Contact probability' if scale==100 else 'Partner count',f'{z.effect*scale:+.2f}{unit}',f'{z.low*scale:+.2f} to {z.high*scale:+.2f}',f'{z.q_joint_642_family:.4g}',f'{z.BY_q_joint_642_family:.4g}'])
    results_table=md_table(['IMGT','Outcome','Change per +4 residues','Pointwise 95% CI','BH q, 642 tests','BY q, 642 tests'],table)
    cdr=P[(P.analysis=='band_17_22')&(P.profile=='c22')].iloc[0]
    fw=P[(P.analysis=='exact_length_standardized')&(P.profile=='fw5')].iloc[0]
    adj=F[F.profile=='fw5'].iloc[0]
    intra=P[(P.analysis=='band_17_22')&(P.profile=='slf8')].iloc[0]
    checks=json.loads((R/'verification.json').read_text())['passed']
    text=f'''# Extra disulfides: audited sensitivity analysis

Completed 24 November 2026. This follow-up audits the submitted Claude note and preserves its scripts and outputs. It reuses the existing 674-domain structural cohort; it is not independent biological replication.

**Supported:** the length-associated contact surface at IMGT 57 and 66 persists among domains without an observed extra disulfide. Position 52 also passes the broad corrected search in this subset. **Unresolved:** whether the C55 bond changes loop placement or stability. The data do not establish a “local fixative, not a gate or placement switch” mechanism.

![Length effects with and without extra disulfides](disulfide-sensitivity.png)

## 1. What reproduced

The supplied corrected script (`a1b.py`) recomputes the V/J ancestry proxy with each tested outside position excluded. The first script omitted this masking and is retained only as superseded provenance. All 45 targeted coefficient estimates reproduce. In addition, this audit uses a separately implemented full dummy-variable regression, rather than importing the original fixed-effect estimator, and reproduces all 321 original effects, confidence bounds and p-values to numerical tolerance below 1e-8. That is numerical verification; it does not validate every modeling assumption or establish methodological novelty.

The full original 107-position × 3-outcome search was retained in each restriction. We report BH correction within each 321-test family and jointly across the two restrictions (642 tests), plus the more conservative BY correction. The submitted 15-test q-values are not directly comparable to the original 321-test q-values. The joint family covers this audit, not every exploratory analysis ever performed on this project.

## 2. The disulfide-free restriction

“No extra disulfide” does not exclude the canonical framework bond. Groups are based on the existing geometric bond annotation. The legacy label “canonical only” actually means no extra bond was detected: 471 of the 560 domains have a canonical bond satisfying the geometric criterion, and 558 have all cysteine sulfur atoms observed. The remaining cases should not be described as confirmed one-bond proteins.

| Cohort | Available domains | Rows retained in the position-57 fixed-effect fit | Publication/PDB groups in that fit | Groups with length variation |
|---|---:|---:|---:|---:|
| All | 674 | 331 | 121 | 103 |
| No extra disulfide | 560 | 260 | 98 | 77 |
| No extra disulfide and no CDR3 cysteine | 549 | 258 | 97 | 76 |
| Extra disulfide only | 114 | 22 | 10 | Not estimable with the specified controls |

A further quality restriction requires an observed canonical bond, complete cysteine sulfur coordinates and no ambiguous bonds (471 domains). The 52/57/66 probability and partner-count effects also pass BH across all three restrictions (963 tests), although 57 partner count is borderline at q=0.04998. This additional sensitivity was introduced during the audit after noticing the legacy topology-label limitation. Its full results are included in `length_contact_trends.csv`.

Below are effects in the 560-domain restriction. Both restrictions produce the same displayed coefficients. Removing the remaining 11 CDR3-cysteine domains eliminates ten singleton-publication observations and one member of a two-domain publication (whose partner is then also excluded); it adds little identifying information. The slight confidence-interval differences do not constitute independent replication.

{results_table}

Interpretation:

- The 57/66 association cannot be attributed solely to inclusion of extra-disulfide domains. This does not prove that their contacts are energetically stabilizing, or eliminate residual ancestry effects.
- Position 52 contact probability and partner count are supported in the restricted cohort. This alone does not establish why the full-cohort result was sensitive to residue-composition adjustment.
- Position 42 partner count is nominally positive but fails the broad correction (BH q≈0.194). Position 55 partner count also fails (q≈0.513).
- Position 57 partner fraction does not pass the joint correction (q≈0.074). Position 66 partner fraction passes BH (q≈0.032) but not BY. Avoid merging these with the more robust probability/count results.
- “Gets stronger” is not a tested difference between groups. Some coefficients increase and others decrease. The extra-disulfide-only group has insufficient residual degrees of freedom under these controls; a difference between slopes has not been established.

## 3. C55 and loop placement

![Exploratory and adjusted C55 profile contrasts](c55-placement-audit.png)

All 20,220 saved profile cells were reconstructed from the original residue-distance records. There are 72 C55–CDR3-bonded domains and 560 with no extra bond detected (legacy label: “canonical only”). The 17–22-residue band contains 48 versus 250; this is restriction to a length band, not exact-length matching. Exact-length standardization uses 67 versus 381 domains across 11 lengths (14, 16–24, and 26); the exact list is in `profile_metadata.json`.

The supplied bootstrap resamples publications separately in the two groups, even though 17 publications appear in both groups in the length band. We instead keep each publication together across both groups. Primary intervals/p-values use a publication-clustered sandwich for the contrast of group-by-length cell means. Joint-publication bootstraps are exported as sensitivity checks. In exact-length resampling, only 4,694/6,000 draws retain all cells; their percentile intervals are conditional and are not used for the primary test.

All 30 region×bin comparisons are reported in both the band and the equal-length-weighted analysis, with BH correction over the 60 comparisons. These are exploratory observational contrasts, without study-mean or ancestry adjustment:

- The early-CDR2 contact difference at relative position 0.25 is +{100*cdr.effect:.1f} percentage points in the band; joint q={cdr.q_joint_60_family:.3g}. It remains a lead, not a corrected discovery.
- A framework-contact difference at relative position 0.55 is +{100*fw.effect:.1f} points after equal weighting of exact lengths; q={fw.q_joint_60_family:.3g}. Thus the data are not simply an absence of profile differences. Heterogeneity in signs across small strata does not by itself negate a pooled contrast.
- Intra-loop contact at 0.85 is lower in C55-bonded domains within the band (+{100*intra.effect:.1f} points; q={intra.q_joint_60_family:.3g}). A tether substituting for internal packing is a possible explanation, not a demonstrated mechanism.

A separate model adjusts exact length, publication fixed effects, species and site-55-masked ancestry proxies. It uses 194 repeated-publication rows, with 21 publications containing both topologies. **None of its 30 profile tests passes correction.** For example, the 0.55 framework contrast changes to {100*adj.effect:+.1f} points (95% interval {100*adj.low:+.1f} to {100*adj.high:+.1f}). The adjusted intervals allow substantial effects in either direction. These two approaches have different weighting/estimands and their difference cannot uniquely be attributed to confounding.

A contact-frequency profile is also not a complete measurement of loop conformation or dynamics. Lack of corrected significance cannot establish equivalence of conformations, flexibility, or folding stability.

## 4. Conclusions that should change

Use: **“The 57/66 length-associated contact surface persists without an extra disulfide. C55-related placement differences remain unresolved after study/ancestry adjustment.”**

Do not use: “three independent nulls,” “the bond has no effect on placement,” or “a local fixative, not a gate.” The two structural analyses reuse the same cohort; persistence of an association is not a null result; and none of these analyses is a perturbation experiment or a pre-specified equivalence test.

The older repertoire comparison concerns a sequence-compatible cysteine anchor, not an experimentally observed bond. Its near-zero adjusted length association does not identify a causal effect of adding/removing a disulfide. It is retained as prior observational context, not counted as a newly verified result in this audit.

## 5. Protocol status and provenance

The submitted note says the two follow-ups were specified in an earlier message before execution. That earlier proposal/timestamp was not supplied here, so prospective specification is recorded as **reported by the author, not independently verified**. This expanded audit and its correction families were chosen after reading the submitted results and are explicitly retrospective.

The original scripts, erroneous first-pass output, corrected outputs, note and original HTML are preserved unchanged in `source_snapshot/`, with source paths and SHA-256 hashes. `a1_results.csv` is superseded and must not be used for inference. The original temporary scripts contain absolute paths; reproduction of this audit uses the project scripts and archived inputs instead.

Verification: **{checks} audit checks passed**, including full-design regression replication and raw-distance reconstruction. Verification concerns computations and alignment, not independent confirmation of biology.

Files:

- [Full length/contact results, including nulls and unidentifiable fits](length_contact_trends.csv)
- [All profile contrasts](profile_contrasts.csv), [exact-length strata](profile_length_strata.csv), [study/ancestry-adjusted profiles](profile_study_ancestry_adjusted.csv)
- [Cohort counts](cohort_counts.json), [profile metadata](profile_metadata.json), [verification](verification.json), [original-file manifest](source_snapshot/manifest.json)
- [Reviewed copy of the original visual](../../cdr3-support-reviewed.html); only its disulfide section was revised in this audit.

Figures are available as PNG, SVG and PDF. Reproduce with the project Python environment using `analysis/cdr3_support/disulfide_followup.py`, then `analysis/cdr3_support/publish_disulfide_followup.py`.
'''
    text=text.replace('(+−','(−').replace('(+-', '(-')
    (R/'README.md').write_text(text)
    parent='''## 2a. Additional disulfide sensitivity audit — 24 November 2026

The 57/66 length-associated surface persists in 560 domains with no observed extra disulfide, and in the nested 549-domain restriction also excluding CDR3 cysteine. The canonical bond is not excluded. Position 52 is also supported in this subset. The audit retains all 107 positions and three outcomes, with correction across both restrictions (642 tests): 57 contact probability q=0.00192, 57 partner count q=0.0125, 66 probability q=0.00192 and 66 partner count q=0.00310. Position 42 partner count does not pass (q=0.194). A further 471-domain restriction requiring confirmed canonical-bond geometry also retains these probability/count effects, with 57 partner count borderline after joint correction across all three restrictions.

These are sensitivity analyses on the same cohort, not independent replication. No C55 profile contrast survives the separate study/ancestry-adjusted search; the intervals remain too wide to establish no effect on placement. [Full audit, figures and preserved source files](disulfide_followup/README.md).

'''
    (R/'parent_summary.md').write_text(parent)


def html_copy():
    original=(R/'source_snapshot/cdr3-support.original.html').read_text()
    pattern=r'<section>\s*<h2>Does the extra disulfide license the length\?</h2>.*?</section>'
    match=re.search(pattern,original,re.S)
    if match is None:raise RuntimeError('Original disulfide section not found')
    section=match.group(0)
    section=section.replace('Does the extra disulfide license the length?','What does the extra disulfide explain?')
    section=section.replace('The obvious mechanism for holding a long loop down is the extra disulfide &mdash; your C4\n  families. In the structures it looks decisive.',
        'Extra disulfides are one possible source of loop stabilization. The following structural comparisons are descriptive and use the displayed bond-count cohorts.')
    section=section.replace('Then the controls run, and the effect mostly dissolves.','The raw length association decreases after adjustment.')
    section=section.replace('&minus;0.54 to +0.41. It is gone.','&minus;0.54 to +0.41. This is an adjusted association with a sequence-compatible cysteine anchor, not a causal test of a bond or proof that its effect is zero.')
    begin=section.index('  <div class="verdict">')
    section=section[:begin]+'''  <div class="verdict">
    <span class="b part">Verified sensitivity · 24 November 2026</span>
    <p><strong>The 57/66 contact surface persists without an extra disulfide.</strong>
    The restriction retains 560 domains; excluding all CDR3 cysteine leaves 549. It does not exclude the canonical framework bond.
    Position 52 also passes the broad corrected search. Position 42 does not.</p>
  </div>
  <div class="card">
    <p class="ct">Which length effects survive?</p>
    <p class="cs">Effects per four added CDR3 residues, adjusted for publication and ancestry proxies.
    Pointwise intervals are shown; filled markers pass multiple-testing correction.</p>
    <img style="width:100%;height:auto" src="FOREST_IMAGE" alt="Adjusted length effects at positions 42, 52, 55, 57 and 66, with and without extra disulfides">
  </div>
  <div class="card">
    <p class="ct">Placement remains unresolved</p>
    <p class="cs">An exact-length comparison contains some profile differences, but none of 30 contrasts
    survives the separate study/ancestry-adjusted search. Wide intervals allow substantial differences.</p>
    <img style="width:100%;height:auto" src="PROFILE_IMAGE" alt="C55 profile contrasts before and after study and ancestry adjustment, showing wide adjusted uncertainty">
  </div>
  <div class="verdict">
    <span class="b part">What we can conclude</span>
    <p>The extra bond is not necessary for the observed 57/66 length-associated contact pattern.
    Whether it changes loop placement, flexibility or stability remains unresolved here. These are
    overlapping observational analyses, not three independent null results or proof of a local-fixative mechanism.</p>
  </div>
  <p class="cs">The audit reproduced all 321 original effects with a separate regression implementation,
  retained the full search for both restrictions, and accounted for publications shared between topology groups.
  In the legacy tables, “canonical only” means no extra bond was detected; 471 of those 560 domains also
  have confirmed canonical-bond geometry. The 57/66 findings persist in that stricter group.
  <a href="controlled/disulfide_followup/README.md">Read the full audit and protocol status</a>.
  Other sections retain the original analyses and their cohort definitions.</p>
</section>'''
    for key,name in [('FOREST_IMAGE','disulfide-sensitivity.svg'),('PROFILE_IMAGE','c55-placement-audit.svg')]:
        section=section.replace(key,'data:image/svg+xml;base64,'+base64.b64encode((R/name).read_bytes()).decode())
    updated=original[:match.start()]+section+original[match.end():]
    (RESULTS/'cdr3-support-reviewed.html').write_text(updated)
    for anchor in ['c-bonds','t-top','t-matched']:
        assert f'id="{anchor}"' in updated
    assert original.count('<script>')==updated.count('<script>')
    # Inline JavaScript is unchanged; retain its existing visual behavior.
    assert re.findall(r'<script>(.*?)</script>',original,re.S)==re.findall(r'<script>(.*?)</script>',updated,re.S)


def provenance():
    paths=[DEST/'domains.parquet',DEST/'positions.npz',DEST/'site_observations.parquet',
           ROOT/'analysis/cdr3_support/disulfide_followup.py',ROOT/'analysis/cdr3_support/publish_disulfide_followup.py']
    payload={'date':'2026-11-24','retrospective_audit':True,'files':[{'path':str(p.relative_to(ROOT)),
             'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size}for p in paths]}
    (R/'audit_provenance.json').write_text(json.dumps(payload,indent=2)+'\n')


if __name__=='__main__':
    figures();report();html_copy();provenance();print(R/'README.md')
