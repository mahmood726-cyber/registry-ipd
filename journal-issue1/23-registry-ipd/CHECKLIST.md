# Reporting checklist: honest fit

Updated 16 December 2026 by an AI agent (Claude). Not checked by a human.

No published checklist covers validation of software that rebuilds pseudo-IPD. ADEMP (Morris, White, Crowther, Stat Med 2019, doi:10.1002/sim.8086) covers the simulation only.

| Item | Where | Met? |
|---|---|---|
| Aims | Introduction | Yes |
| Software version pinned | Methods: Software (commit f91657d; first characters of the SHA-256 of the engine file) | Yes |
| Data flow | Figure 1 | Yes |
| Data checked against source | Methods: Real registry records | Partly: automated screens and endpoint links, not checked record by record by a human |
| Simulation design | Methods: Simulation | Partly: one sample size and effect size |
| Uncertainty and Monte Carlo error | Tables 1, 2, 5 (bound for Table 4 shares in its caption) | Partly: none for Table 3 or the grid sensitivity figures |
| Baselines without reconstruction | Tables 1 and 3; grid sensitivity paragraph | Partly: registry and true data; none in the simulation |
| Seeds, code, versions | Code and data statements; Methods | Yes |
| Pre-specification | Methods: Design | No (post hoc) |
| Independent or human verification | Limitations | No |
