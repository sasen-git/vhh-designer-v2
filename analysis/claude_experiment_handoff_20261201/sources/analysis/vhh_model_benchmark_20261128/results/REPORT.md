# VHH structure benchmark — 28 November 2026

Five exposure-screened experimental VHHs; 255 predictions (5 NbForge, 125 Boltz-2, 125 Protenix), plus 40 ITsFlexible evaluations. Sequence-only inputs; no native template, contacts, disulfide restraints or antigen supplied.

| Model | Median H3 backbone RMSD | ≤2 Å | Median contact F1 | Extra disulfides | Geometry pass |
|---|---:|---:|---:|---:|---:|
| NbForge | 3.64 Å | 0/5 | 0.67 | 3/3 | 4/5 |
| Boltz-2 | 4.70 Å | 1/5 | 0.58 | 2/3 | 5/5 |
| Protenix | 2.85 Å | 2/5 | 0.81 | 3/3 | 4/5 |

Protenix has the lowest median error on this small panel; this is descriptive, not evidence of universal superiority. Boltz-2 is best for E6/9QTO, NbForge for 9Y7F and 9QJR by RMSD, though all three are poor for 9Y7F.

The original nine targets were not suitable as a new NbForge holdout: eight exact sequences and one 95% CDR3 match exist in the screened pre-weight-commit pool. The five new cases have no ≥80% H3 match in the screened structural pools. Complete NbForge/Boltz structural training manifests and distillation exposure remain unresolved; these are not proven leak-free targets.

Primary metric: IMGT 105–117 backbone RMSD after fitting framework N/CA/C/O atoms. Contact F1 uses common observed heavy atoms within 4.5 Å with sequential neighbors excluded. All 255 outputs map to the correct query and cover every observed reference atom. Endpoint labels are geometric comparisons with deposited conformations, not proof of correct apo dynamics.

Important diagnostics: Boltz-2 9VWQ ranks a 5.14 Å loop above a sampled 0.77 Å loop (rank 19); the best-of-samples metric is an oracle, not deployable accuracy. 9Y7F has 11.10–12.29 Å top-ranked error despite framework errors below 1 Å. Its experimental state is antigen-bound; these monomer predictions do not establish induced fit or flexibility. Boltz-2 misses the extra 55–109 disulfide of 9YZ8 (8.35 Å SG separation versus 2.24 Å observed). NbForge and Protenix recover all three extra pairs within the stated distance range.

Geometry limitations: NbForge 9VWQ retains 16 out-of-range peptide C–N distances (0.59–2.01 Å) after default minimization. Its unminimized diagnostic is also distorted; the primary prediction is retained and flagged. Protenix 9Y7F has a severe nonlocal heavy-atom clash. Bond distances alone do not establish disulfide chemistry; angle/torsion details are provided.

ITsFlexible evaluates internal loop and anchor-relative flexibility separately on all top-ranked models and experimental reference coordinates. Scores are not calibrated VHH probabilities and cannot be validated as flexibility from a single experimental conformer. Training/validation window screens found no ≥80% match.

Recommended next step: expand the independent target panel and calibrate ranking against H3-specific confidence, contact agreement and geometry failures before adding any prediction score to the designer. Add antigen-conditioned comparisons and alternate experimental conformers for 9Y7F; keep that separate from this monomer benchmark.

[Interactive report](report.html) · [All sample metrics](all_sample_metrics.csv) · [Top-ranked metrics](top_ranked_metrics.csv) · [Audit](training_audit.csv) · [Protocol](../PROTOCOL.md) · [Amendments](../AMENDMENTS.md)

Sources: [NbForge code and weights](https://gitlab.doc.ic.ac.uk/sormanni-lab/nbforge), [Boltz-2](https://github.com/jwohlwend/boltz), [Protenix](https://github.com/bytedance/Protenix), [ITsFlexible](https://github.com/oxpig/ITsFlexible), and the RCSB entries linked in the report.
