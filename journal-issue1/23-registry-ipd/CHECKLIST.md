# Reporting checklist: honest fit

Prepared 9 December 2026 by an AI agent (Claude). Not independently reviewed.

**No published checklist fits.** The article describes software that reconstructs pseudo-IPD, and validates it by re-analysis of existing data and by simulation. TRIPOD (prediction models), STARD (diagnostic accuracy) and PRISMA (reviews) do not apply and were not used. The closest is ADEMP for simulation studies (Morris, White, Crowther, Stat Med 2019, doi:10.1002/sim.8086), which covers only analysis D. Items below are stated with their real status.

| Item | Where | Met? |
|---|---|---|
| Aims stated | Introduction (Aim) | Yes |
| Software described, version pinned | Methods: Software and scope (commit 19d0426, SHA-256) | Yes |
| Scope and limits of the output (what cannot be reconstructed) | Methods; Discussion | Yes |
| Data sources and what is absent | Methods: Evidence table | Yes: AACT snapshot absent, stored outputs flagged |
| Data-generating mechanism (simulation) | Methods D | Partly: one n, one effect size |
| Estimands, performance measures, uncertainty | Methods; Results | Partly: no Monte Carlo SE for simulation cells |
| Comparison with baselines | Methods B; Table 2 | Yes (two trivial baselines) |
| Pre-specification | Methods: Design | No |
| Seeds and code | CHECKS.md; code/ | Yes |
| Software and package versions | Methods | Partly (Node and Python versions only) |
| Circular / tuned validation looked for | Discussion | Yes |
| Independent replication | Limitations | No |
| Real registry curves against true patient-level data of the same trial | Limitations; External validation needed | No: not available |
