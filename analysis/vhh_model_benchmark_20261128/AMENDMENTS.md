# Operational changes

- Before inference: Tamarind rejected the optional two-hour runtime cap because that feature requires an organization Premium plan. No jobs were created (confirmed with getJobs). Remove only maxRuntimeSeconds and submit the same validated scientific settings. The fixed five-case/25-sample budget remains; monitor execution manually. No numerical spending estimate is provided by this free account.

- Local NbForge startup initially lacked HMMER on PATH. Reused the existing HMMER binary from the earlier IgFold environment; no model/input changes. The downloaded checkpoint SHA-256 matches the official GitLab weight metadata.
- ITsFlexible CPU workers initially failed because the restricted runner denied shared-memory access. The authorized local execution with shared-memory access succeeded; no algorithm changes. Both loop and anchors predictors are kept separate.
- After scoring, the minimized NbForge 9VWQ output showed peptide-bond distortions. Ran a separately labelled unminimized local diagnostic on the same five sequences. Raw outputs also have peptide geometry defects; minimized primary outputs and predeclared ranking remain unchanged. No geometry repair or reference-based selection is substituted into primary results.
- Host-provided raw download lists can truncate at 250 matches; complete per-job listings and selected structure/score downloads were used. Intermediate analysis of partially downloaded jobs was not treated as model failure. Final completeness checks require 255 successfully mapped structures.
