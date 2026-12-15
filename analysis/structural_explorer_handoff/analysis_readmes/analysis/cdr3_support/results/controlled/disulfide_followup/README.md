# Extra disulfides: audited sensitivity analysis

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

| IMGT | Outcome | Change per +4 residues | Pointwise 95% CI | BH q, 642 tests | BY q, 642 tests |
|---|---|---|---|---|---|
| 52 | Contact probability | +25.50 pp | +14.09 to +36.91 | 0.001924 | 0.01355 |
| 52 | Partner count | +0.66 partners | +0.38 to +0.93 | 0.0008617 | 0.006069 |
| 57 | Contact probability | +30.15 pp | +16.53 to +43.78 | 0.001924 | 0.01355 |
| 57 | Partner count | +0.73 partners | +0.34 to +1.11 | 0.01253 | 0.08824 |
| 66 | Contact probability | +25.89 pp | +14.15 to +37.64 | 0.001924 | 0.01355 |
| 66 | Partner count | +0.73 partners | +0.38 to +1.07 | 0.003096 | 0.0218 |
| 42 | Partner count | +0.69 partners | +0.18 to +1.19 | 0.194 | 1 |
| 55 | Partner count | +0.41 partners | +0.06 to +0.76 | 0.5127 | 1 |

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

- The early-CDR2 contact difference at relative position 0.25 is +16.2 percentage points in the band; joint q=0.129. It remains a lead, not a corrected discovery.
- A framework-contact difference at relative position 0.55 is +17.6 points after equal weighting of exact lengths; q=0.000416. Thus the data are not simply an absence of profile differences. Heterogeneity in signs across small strata does not by itself negate a pooled contrast.
- Intra-loop contact at 0.85 is lower in C55-bonded domains within the band (-15.9 points; q=0.00808). A tether substituting for internal packing is a possible explanation, not a demonstrated mechanism.

A separate model adjusts exact length, publication fixed effects, species and site-55-masked ancestry proxies. It uses 194 repeated-publication rows, with 21 publications containing both topologies. **None of its 30 profile tests passes correction.** For example, the 0.55 framework contrast changes to -6.6 points (95% interval -42.7 to +29.5). The adjusted intervals allow substantial effects in either direction. These two approaches have different weighting/estimands and their difference cannot uniquely be attributed to confounding.

A contact-frequency profile is also not a complete measurement of loop conformation or dynamics. Lack of corrected significance cannot establish equivalence of conformations, flexibility, or folding stability.

## 4. Conclusions that should change

Use: **“The 57/66 length-associated contact surface persists without an extra disulfide. C55-related placement differences remain unresolved after study/ancestry adjustment.”**

Do not use: “three independent nulls,” “the bond has no effect on placement,” or “a local fixative, not a gate.” The two structural analyses reuse the same cohort; persistence of an association is not a null result; and none of these analyses is a perturbation experiment or a pre-specified equivalence test.

The older repertoire comparison concerns a sequence-compatible cysteine anchor, not an experimentally observed bond. Its near-zero adjusted length association does not identify a causal effect of adding/removing a disulfide. It is retained as prior observational context, not counted as a newly verified result in this audit.

## 5. Protocol status and provenance

The submitted note says the two follow-ups were specified in an earlier message before execution. That earlier proposal/timestamp was not supplied here, so prospective specification is recorded as **reported by the author, not independently verified**. This expanded audit and its correction families were chosen after reading the submitted results and are explicitly retrospective.

The original scripts, erroneous first-pass output, corrected outputs, note and original HTML are preserved unchanged in `source_snapshot/`, with source paths and SHA-256 hashes. `a1_results.csv` is superseded and must not be used for inference. The original temporary scripts contain absolute paths; reproduction of this audit uses the project scripts and archived inputs instead.

Verification: **141 audit checks passed**, including full-design regression replication and raw-distance reconstruction. Verification concerns computations and alignment, not independent confirmation of biology.

Files:

- [Full length/contact results, including nulls and unidentifiable fits](length_contact_trends.csv)
- [All profile contrasts](profile_contrasts.csv), [exact-length strata](profile_length_strata.csv), [study/ancestry-adjusted profiles](profile_study_ancestry_adjusted.csv)
- [Cohort counts](cohort_counts.json), [profile metadata](profile_metadata.json), [verification](verification.json), [original-file manifest](source_snapshot/manifest.json)
- [Reviewed copy of the original visual](../../cdr3-support-reviewed.html); only its disulfide section was revised in this audit.

Figures are available as PNG, SVG and PDF. Reproduce with the project Python environment using `analysis/cdr3_support/disulfide_followup.py`, then `analysis/cdr3_support/publish_disulfide_followup.py`.
