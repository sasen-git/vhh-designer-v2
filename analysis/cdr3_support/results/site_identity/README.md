# Outside-site amino acids across finer CDR3-length bins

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

| Cohort | Site | Ancestry + length | Ancestry + tetrad | Ancestry + CDR3 | Ancestry + length + tetrad | All inputs | CDR3 gain beyond length+tetrad |
|---|---|---|---|---|---|---|---|
| structures | 42 | 0.616 | 0.477 | 0.583 | 0.472 | 0.457 | +3.0% |
| structures | 52 | 1.271 | 1.155 | 1.311 | 1.131 | 1.157 | -2.2% |
| structures | 55 | 2.089 | 2.011 | 2.145 | 2.008 | 2.072 | -3.2% |
| structures | 57 | 1.967 | 1.926 | 2.045 | 1.933 | 2.023 | -4.7% |
| structures | 66 | 2.167 | 2.082 | 2.187 | 2.131 | 2.198 | -3.2% |
| repertoire | 42 | 0.726 | 0.637 | 0.711 | 0.626 | 0.626 | +0.1% |
| repertoire | 52 | 1.232 | 1.151 | 1.251 | 1.129 | 1.142 | -1.1% |
| repertoire | 55 | 1.856 | 1.811 | 1.861 | 1.804 | 1.804 | -0.0% |
| repertoire | 57 | 1.942 | 1.879 | 1.955 | 1.882 | 1.901 | -1.0% |
| repertoire | 66 | 2.085 | 2.078 | 2.106 | 2.075 | 2.093 | -0.9% |

The full model is not automatically the best model. Adding many correlated sequence descriptors can worsen predictions on unseen studies. The comparison table and figure show the added value of length, tetrad, composition and endpoints separately, rather than interpreting feature coefficients as physical causes. [All paired comparisons with confidence intervals and corrected q-values](prediction_comparisons.csv).

At sites 42 and 52, the predicted site is removed from the tetrad; the model uses the other three positions. The target is also masked when recomputing ancestry labels and mismatch counts. No observed contact information or exact-CDR3 lookup is used.

The marginal length trend and its additional predictive value are different questions. Beyond ancestry+tetrad, length lowers repertoire prediction error by about 1.7% at 42 (joint q≈0.029), and 1.9% at 52 (q≈0.057). The latter is borderline after the full correction; neither establishes a causal length requirement.

## Which part of CDR3 carries the structural endpoint signal?

Using only the six end identities beyond ancestry+length+tetrad lowers structural prediction error by 6.3% at 42 (joint q≈0.0097) and 1.8% at 66 (q≈0.0084). These gains do not reproduce reliably in the broader repertoire benchmark. Adding all composition descriptors can obscure them by worsening generalization.

An exploratory leave-one-end-out and single-end analysis localizes the structural signal to **the first two CDR3 residues for site 42**, and **the last CDR3 residue for site 66**. Removing N1 or N2 worsens the 42 model (24-test diagnostic q≈0.032 and 0.023); removing the final residue worsens the 66 model (q≈0.0043). The endpoint variables are correlated, so these are predictive ablations, not mutational effects or proof of direct contacts.

For a concrete descriptive example, a CDR3 beginning with A accompanies F42 in 397/464 structural domains (85.6%); a CDR3 beginning with N accompanies Y42 in 95/106 (89.6%). In the broader prediction sample the analogous frequencies are 73.1% and 74.1%. The raw relationship therefore appears in both populations, even though incremental prediction beyond ancestry+tetrad is not comparably established in both. These percentages are unadjusted and are not probabilities of folding. The existing [novelty audit](../controlled/NOVELTY_AUDIT.md) documents closely related prior sequence/conformation work; no novelty claim is assigned here.

For site 66, the structural final-residue association is much less transferable. For example, Y66 appears in 14/22 structures ending in F (63.6%), versus 28.3% of the repertoire model sample ending in F. This divergence illustrates why a structural-cohort signal is not automatically a broad design rule. [Complete endpoint frequencies](endpoint_site_frequencies.csv) and [localization diagnostics](endpoint_localization.csv).

## Broad sequence check and independence

The frequency check contains **330,836 exact-CDR3 representatives from 13 sequencing programmes**, restricted to the same 9–26 length range. Five exact CDR3 matches to the structural cohort were removed. This is an existing study-balanced sample, not all sequences in the full database.

Prediction uses **25,978 representatives**, up to 2,000 per programme, after the existing <=1-substitution CDR3 connected-component reduction and exclusion of components shared across programmes. All representatives from a programme are held out together. Structural prediction holds linked publication/exact-CDR3 groups out together (436 groups before site-specific exclusions). Close relatives and true clone relationships can still remain; the graph is not a germline/clone assignment.

The known synthetic CeVICA programme remains included, and every programme's results are exported. A sequence-population check does not independently validate structural contacts or biological folding effects. Publication/source overlap beyond exact sequence matching is not completely resolved.

## Controlled association search

The structural scan evaluated **13,723 eligible site-amino-acid × CDR3-feature tests** across the 107-site coverage universe. Length tests adjust publication, ancestry proxies and the remaining tetrad. CDR3 composition/end tests additionally adjust a length spline. Outcomes and endpoint indicators require at least 20 examples per arm and representation in at least ten publications. Supported patterns additionally require at least eight publications varying in both predictor and target identity.

**0 tests pass the joint correction and support threshold.** This is not evidence that all such biological dependencies are absent. The available within-publication and within-ancestry contrasts are much smaller than 674, and the correction covers a large exploratory search. Nominal hits must not be presented as confirmed residue recipes. [All associations, including nulls and common-support counts](controlled_identity_associations.csv).

The [staged length analysis](staged_length_associations.csv) also shows what happens when ancestry, tetrad and CDR3 composition controls are added in succession. It is a linear-trend diagnostic; non-monotonic relationships such as the F52 peak require the spline models and finer bins.

## Nonlinear follow-up

After inspecting the finer bins and initial structural models, shallow boosted models were tested for four specific identities: G52, F52, C55 and Y66. They compare ancestry+length+tetrad with the same inputs plus CDR3 composition/end identities, using the frozen held-out splits. These are explicitly exploratory diagnostics on reused test folds, not independently selected confirmatory benchmarks. Positive reduction means lower Brier error.

| Cohort | Target identity | CDR3 Brier-error reduction | 95% interval for absolute gain | Joint q | Groups improved |
|---|---|---|---|---|---|
| structures | G52 | +8.5% | -0.0017 to +0.0144 | 0.237 | 228/434 |
| structures | F52 | +5.0% | -0.0018 to +0.0139 | 0.237 | 233/434 |
| structures | C55 | +55.1% | +0.0081 to +0.0283 | 0.00479 | 336/435 |
| structures | Y66 | +0.7% | -0.0124 to +0.0150 | 0.826 | 236/435 |
| repertoire | G52 | +1.7% | -0.0042 to +0.0073 | 0.564 | 9/13 |
| repertoire | F52 | +6.9% | -0.0094 to +0.0177 | 0.564 | 11/13 |
| repertoire | C55 | +10.9% | +0.0018 to +0.0115 | 0.108 | 9/13 |
| repertoire | Y66 | +0.7% | +0.0002 to +0.0028 | 0.163 | 11/13 |

The strong C55 signal prompted a further diagnostic using CDR3 cysteine presence alone, then its count/fraction. In structures, C55 occurs in 77/124 CDR3-cysteine-containing domains (62.1%), versus 3/549 without CDR3 cysteine (0.55%). The analogous model-sample repertoire frequencies are 51.0% versus 10.2%. These are sequence identities; cysteine presence alone does not prove a particular bond.

| Cohort | Comparison | Error reduction | Joint q |
|---|---|---|---|
| structures | baseline → cysteine_presence | +50.5% | 0.0043 |
| structures | cysteine_presence → full_cdr3 | +9.3% | 0.261 |
| structures | cysteine_presence → cysteine_summary | -6.4% | 0.111 |
| structures | cysteine_summary → full_cdr3 | +14.8% | 0.0844 |
| repertoire | baseline → cysteine_presence | +8.9% | 0.0844 |
| repertoire | cysteine_presence → full_cdr3 | +2.2% | 0.0308 |
| repertoire | cysteine_presence → cysteine_summary | -0.0% | 0.85 |
| repertoire | cysteine_summary → full_cdr3 | +2.2% | 0.0189 |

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
