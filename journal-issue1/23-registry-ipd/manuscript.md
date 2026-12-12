# Reconstructing survival pseudo-individual patient data from ClinicalTrials.gov summary results: method, software and what a fair validation shows

**Article type:** Research (methods and software; simulation and re-analysis validation).

**Author:** [OWNER TO CONFIRM: full author list and order; as a journal editor the author should consider not being sole or senior author]

**Affiliations:** [OWNER TO CONFIRM]

**ORCID:** [OWNER TO CONFIRM]

**Correspondence:** [OWNER TO CONFIRM: name and e-mail address to publish]

**Running head:** Registry pseudo-IPD for survival data

**Keywords:** Survival Analysis; ClinicalTrials.gov; Kaplan-Meier Estimate; Individual Participant Data; Meta-Analysis as Topic; Software Validation

## Abstract

**Background:** Tools that rebuild pseudo-individual patient data (pseudo-IPD) from published Kaplan-Meier curves start from a digitised figure. ClinicalTrials.gov, through its relational mirror AACT, holds structured summary results, including survival estimates at posted time points, arm sizes, sometimes a total event count and sometimes a hazard ratio (HR). We describe `registry-ipd`, open software that rebuilds two-arm time-to-event pseudo-IPD from such registry fields alone, and we ask which estimands it recovers and how well, using only evidence that can be checked.

**Methods:** The software rebuilds event and censoring times that reproduce the posted survival values (Guyot-type inversion, an anchor-exact variant, and a quadratic program that uses the posted event count) and adds multiple-imputation intervals for the unidentified censoring level. We re-ran its checks, and added new ones, on three kinds of evidence: (1) 51 open patient-level datasets (29 with at least 100 patients per arm), from which registry-style summaries were generated and the truth is known; (2) 595 real registry records harvested earlier from the 2026-06-01 AACT snapshot and saved in the repository, scored against registry-posted HRs and against two trivial baselines; (3) a new seeded simulation (12 settings, 100 replicates each) written independently of the repository's own benchmarks.

**Results:** Of 76,067 trials with posted results, none has a structured number-at-risk row and 288 to 514 post a survival curve with at least three time points (stored census; not re-run, the snapshot is not on this machine). In the 595 harvested records the median number of posted time points was 4 and 22% posted a total event count in every arm. On true patient-level data (29 datasets, at least 100 per arm, 8 posted points), the curve-only HR had a median fold error of 1.15 (17 of 29 within 20%); with the true event count it was 1.04 (28 of 29). With 4 posted points the curve-only error rose to 1.32 (9 of 29). In simulation the curve-only error grew with censoring (median fold 1.03 to 1.05 at 40% censored, 1.10 to 1.12 at 74%) and the event-count variant stayed between 1.02 and 1.09; all 960 simulated 95% intervals (480 per variant) covered the true HR, at median widths of 2.2 to 5.1 fold. Re-scoring against registry-posted HRs revealed a defect in the repository's own scoring scripts: in 21 of 57 trials both arms are labelled experimental, and the script compared one arm with itself, giving HR = 1.000. The repository's "47 of 57 inside the registry 95% interval" therefore includes 21 non-tests; among the 34 trials with resolvable arm roles the reconstruction was inside the registry interval in 28 (82%; 95% CI 66 to 92), against 16 of 34 (47%) for predicting HR = 1 and 21 of 32 (66%) for a cumulative-hazard ratio at the last posted time. The same defect affected 6 of the 20 "high-confidence published HR" comparisons.

**Conclusions:** Registry-native reconstruction is feasible and, on true data with a posted event count, close for the HR, but it applies to well under 1% of trials with results, its benefit over trivial baselines on real registry records is modest and rests on 34 trials, and the interval it reports is wide. All real-data figures are in-sample, because the method and mapping rules were tuned on the same datasets and trials used to score them, so they are optimistic. No validation here uses real registry records with true patient-level data for the same trial; that test, and a repaired scoring pipeline, are the external work still needed.

## Introduction

Time-to-event outcomes are summarised in trial reports by Kaplan-Meier curves [1] and Cox hazard ratios [2]. Meta-analysts who need more than a hazard ratio, for instance restricted mean survival time, non-proportional hazards or a pooled curve, often rebuild pseudo-individual patient data from published curves. The standard method reads the curve from the figure and inverts the Kaplan-Meier equations using the numbers at risk printed under it [3]. It is implemented in widely used software [4,5], extended to curve-fitting for economic models [6], and has recent automated versions that read the figure with vision models [7,8]. Whenever the digitising step is needed, the pixel reading, the access to the plot and the hand-copied risk table limit accuracy. Practical alternatives that avoid curves use the hazard ratio and its interval directly [9].

ClinicalTrials.gov, the United States registry, requires sponsors of many trials to post summary results [10], and these results are available as a relational mirror [11]. Posted results differ from journal reports in content and sometimes in the analysis they describe [12,13]. For some trials the posted outcome measure is a survival probability at several time points in each arm, with arm sizes. That is the same information a digitised curve gives, but read from text fields instead of pixels.

**Prior work.** We searched PubMed on 9 December 2026 with three queries combining ClinicalTrials.gov, Kaplan-Meier, reconstruction, pseudo-individual patient data and registry-reported hazard ratios (`results/pubmed_search_log.md`). The first returned 6 records, which we read: none rebuilt survival data from registry-posted results (they searched the registry for trials, cited a registration number, or digitised published figures); the other three queries returned no records. An earlier project note recorded a broader, agent-assisted search with the same conclusion; it was not re-run and we do not rely on it. The closest work we found elsewhere is the quadratic-programming reconstruction of Titman, which takes numbers at risk and censoring times from published tables rather than from a registry [14]. The automated pipelines are figure-based [7,8]. We therefore say only that we did not find a method that rebuilds survival pseudo-IPD from registry-posted structured results; PubMed alone does not search software repositories or most preprints, so this is a statement about what we searched and not a proof of priority. [OWNER TO CONFIRM: overlap with any other work of the author on registry or Kaplan-Meier pseudo-IPD, which was flagged and not checked here.]

**Aim.** The software `registry-ipd` was built by the author and ships, according to the author's notes (not checked here), in 43 other repositories of the author. Its documents contain a long list of favourable validation results. This article (i) states exactly what the method does and cannot do with registry summary data, (ii) re-runs what can be re-run on this machine, (iii) looks for circular or flattering validation, and (iv) states what a fair validation shows and what external validation is still missing.

## Methods

### Design and reporting

This is a methods-and-software article with a re-analysis and simulation validation. No protocol was registered. The new analyses (variants of posted-point number, a baseline comparison, a re-scoring and a simulation) were chosen after the repository's results were known; the simulation was designed before it was run but is not pre-registered. No published guideline covers software that rebuilds pseudo-IPD. We used the ADEMP structure for simulation studies [15] for the simulation and describe the other analyses in the same terms; Appendix 1 states the fit and its gaps.

### Software and scope

The engine (`src/engine.js`, commit 19d0426 of `registry-ipd`, 1,235 lines, SHA-256 d40f96aa...; a copy is in `code/`) takes a trial object: per arm, the number randomised, survival probability at posted times, optionally number at risk, a total number of events and a median, and optionally a registry HR with its interval. It returns, per arm, a table of (time, event or censored) records. It handles time-to-event outcomes only; it has no function for binary or continuous summaries, which we confirmed by searching the source. Reconstruction is tiered:

- **Tier A** (survival at three or more posted times and arm size). With a posted total event count the default is a quadratic program in the manner of Titman [14]: on the cumulative-hazard scale the posted curve fixes the per-interval hazards, the number at risk follows a recursion that is linear in the unknown censoring counts, the event count is a linear constraint, and the remaining freedom is resolved by the minimum-norm non-negative solution. Without an event count, two reconstructions are run (Guyot-type inversion with constant censoring within intervals [3], and an anchor-exact variant that takes events from the curve and censors at interval ends), and the one with the smaller 1-Wasserstein distance to the posted points is kept.
- **Tier B** (median, HR and size; no curve): exponential per arm with a seeded bootstrap envelope.
- **Tier C**: refused.

Optional layers are multiple-imputation intervals over the unidentified censoring level (`reconstructEnsemble`), calibration of the experimental arm's events so that the reconstructed Cox HR equals a posted HR, competing-risks cumulative incidence, and a fractional-polynomial time-varying HR. We evaluated only the default Tier A point estimates and the multiple-imputation interval.

**What the output is.** The output is pseudo-IPD: one data set that is consistent with the posted summaries. The posted curve fixes, up to rounding, the events in each interval; it does not fix how many patients were censored when, because censoring does not change the Kaplan-Meier value at the posted points in a way the posted values can reveal in general. The Cox HR from pseudo-IPD depends on that unidentified censoring, which is why the event count matters. The output contains no covariates, no subgroups, no patient order or identity, and the reconstructed HR is an unadjusted Cox HR of the reconstructed data, not the analysis the sponsor ran (which may be stratified, adjusted, or based on a different population).

### Evidence used (what is on this machine)

**Table M1.** Evidence used for this article and its status.

| Evidence | Location | Status here |
|---|---|---|
| AACT snapshot (2026-06-01, zip) | would be `C:\Users\<user>\AACT\...zip` | **Absent** (the folder holds only a download log); census and harvest cannot be re-run |
| Census of the snapshot | `realipd/census_full_aact.json`, `coverage_report.json` | Stored output; read, not re-run |
| 595 harvested registry records | `cohort/*.json` | Present; engine re-run on them |
| 51 open patient-level datasets (R `survival`, `KMsurv`, `asaur`, cBioPortal TCGA and other cohorts) | `realipd/*.csv` | Present; engine re-run |
| PubMed abstracts used for published HRs | `realipd/cohort_pubmed_validation.json` | Stored; 10 of 20 abstracts re-fetched |

The scripts of this article only read the repository (an unmodified checkout at commit 19d0426); they write to `results/` of this article. The repository's own result files were compared with our re-runs.

### Analyses

**A. True patient-level data.** For each of 52 two-group comparisons configured in the repository (51 analysable; one has too few rows), we computed the true Cox HR from the full patient-level data (the realised HR, not a population parameter), generated a registry-style summary (survival probabilities at K evenly spaced times up to 0.95 of the longest follow-up, rounded to 4 decimals, the group sizes and the true total events), reconstructed from the summary alone with and without the event count, and compared the reconstructed Cox HR with the truth. The error is the fold error exp(|log HR_reconstructed - log HR_true|). The repository's setting is K = 8. We added K = 3, 4, 5, 6 and 12, K = 5 with survival rounded to 2 decimals, and a posted event count 10% too low or too high. We checked that the true HR passed in the trial object is not used by the reconstruction (102 paired runs with and without it were identical). Subsets: all analysable; at least 100 per group (the repository's "adequately sized" rule, which we report next to the full set); without and with the cBioPortal cohorts; and the 11 comparisons that we judged to be randomised from the dataset descriptions [OWNER TO VERIFY this classification]. Intervals for medians are bootstrap over datasets (2,000 resamples, seed 20261209).

**B. Real registry records.** We ran the engine on the 595 harvested records and described them (tier, arms, posted points, posted event counts). We then re-scored the repository's "validation-grade" set (a trial posting both a curve and an HR) as the repository's `gallery_expanded.js` does: the reconstructed Cox HR (experimental arm against comparator) against the registry-posted HR and its interval. We added two baselines that need no reconstruction: predicting HR = 1, and the ratio of the cumulative hazards, log S in the experimental arm over log S in the comparator, at the last time point posted in both arms. We resolved arm pairing explicitly: a trial is "determinable" if one arm is labelled experimental and the other comparator. For other trials, the scripts pair arm 2 against arm 1 (the engine's own default), and the reference arm of the posted HR cannot be known.

**C. Published hazard ratios.** The repository compares reconstructions with the HR extracted from the abstract of the trial's PubMed record. We re-fetched 10 of the 20 abstracts and checked that the extracted value appears next to an HR phrase, and re-scored all 20 with explicit arm pairing.

**D. Simulation.** Two-arm trials of 150 patients per arm; Weibull event times (shape 1 or 1.5; control median 24 months); treatment effect either proportional (HR 0.65) or delayed (HR 1 before month 6 and 0.55 after); administrative censoring at 36 months plus exponential dropout at 0, 0.02 or 0.06 per month (realised censoring 0.40, 0.56 and 0.74). Truth is the realised Cox HR of the simulated data. Registry summaries as in A with K = 4 or 8, with or without the true event count. Estimands: bias (median log error) and median fold error of the HR; for the multiple-imputation interval (K = 8, M = 100 imputations), coverage of the realised HR and width. Replicates: 100 (point estimates) and 40 (intervals) per setting, seeds fixed. The generator was written for this article and does not reuse the repository's benchmark code; it does share the design of evenly spaced summaries with the repository's, and so is not independent of that choice.

### Statistics

Proportions have Wilson 95% intervals. Medians of fold errors have bootstrap intervals over datasets or trials. With so few units the intervals are wide and we do not use significance tests.

### Software

Node.js 24 (engine and re-runs), Python 3.13 (summaries, figures, references; matplotlib, python-docx). Scripts are in `code/` in run order; `CHECKS.md` maps every number to a file and command.

## Results

### Coverage of the registry (stored census, not re-run)

Of 76,067 trials with posted results in the 2026-06-01 snapshot, none had a structured number-at-risk row. A curve with at least three parseable time points was posted by 288 trials under strict detection and 514 under a broader one; 3,263 more had a median and HR but no curve (Tier B); 112 posted both a curve and an HR (77 under strict detection) (Figure 1). In the 595 harvested records, the median number of posted points (minimum over arms) was 4; 261 of 595 (44%) had five or more; 130 (22%) posted a total event count in every arm; 573 reconstructed as Tier A and 22 failed as Tier C. Of the 595, 183 are single-arm, 260 two-arm and 152 have three or more arms.

### True patient-level data

The re-run of the repository's gold-standard script reproduced its stored output for all 51 analysable configurations (maximum difference in log error 0.0005, which is rounding). In the 29 datasets with at least 100 patients per group, with eight posted points, the curve-only HR had a median fold error of 1.15 (bootstrap 95% interval 1.07 to 1.28); 17 of 29 were within 20% and the direction was right in 24 of 29. With the true event count the median was 1.04 (1.02 to 1.05), 28 of 29 within 20%, direction 29 of 29 (Table 1). Over all 51 datasets, including small ones, the figures were 1.18 (26 of 51 within 20%) and 1.05 (47 of 51).

**Table 1.** Fold error of the reconstructed HR against the true patient-level HR (true-IPD comparisons with at least 100 per group, n = 29 unless stated).

| Setting | Curve only: median fold (95% CI) | Within 20% | With true event count: median fold (95% CI) | Within 20% |
|---|---|---|---|---|
| K = 8 (repository setting) | 1.15 (1.07 to 1.28) | 17/29 | 1.04 (1.02 to 1.05) | 28/29 |
| K = 3 | 1.40 (1.32 to 1.61) | 3/29 | 1.05 (1.03 to 1.08) | 25/29 |
| K = 4 | 1.32 (1.26 to 1.43) | 9/29 | 1.06 (1.03 to 1.08) | 27/29 |
| K = 5 | 1.29 (1.10 to 1.38) | 14/29 | 1.03 (1.02 to 1.04) | 28/29 |
| K = 6 | 1.17 (1.12 to 1.32) | 15/29 | 1.03 (1.02 to 1.05) | 28/29 |
| K = 12 | 1.10 (1.07 to 1.25) | 19/29 | 1.04 (1.03 to 1.06) | 29/29 |
| K = 5, survival rounded to 2 decimals | 1.30 (1.11 to 1.40) | 14/29 | 1.03 (1.03 to 1.05) | 28/29 |
| K = 8, event count 10% too low | 1.15 (1.07 to 1.28) | 17/29 | 1.03 (1.01 to 1.05) | 28/29 |
| K = 8, event count 10% too high | 1.15 (1.07 to 1.28) | 17/29 | 1.04 (1.02 to 1.05) | 28/29 |
| K = 8, 17 non-cBioPortal datasets | 1.12 (1.06 to 1.18) | 13/17 | 1.04 (1.02 to 1.05) | 16/17 |
| K = 8, 12 cBioPortal cohorts | 1.44 (1.02 to 1.61) | 4/12 | 1.03 (1.01 to 1.05) | 12/12 |
| K = 8, 5 randomised comparisons | 1.12 (1.07 to 1.18) | 5/5 | 1.03 (1.02 to 1.07) | 5/5 |

The curve-only error rose steadily as posted points fell (1.10 at 12 points, 1.15 at 8, 1.32 at 4 and 1.40 at 3; Figure 2B); we did not see a clear plateau at 5 to 6 points. The event-count variant was almost insensitive to K and to a 10% error in the posted count. The curve-only error was large for the heavily censored cohorts from cBioPortal (median 1.44) and small otherwise (1.12). Only 5 of the 29 comparisons, and 11 of 51, are randomised comparisons by our reading; most of the "gold standard" is observational cohorts compared on stage, grade or sex.

![Dot plot: for each of 29 datasets with at least 100 patients per group, the fold error of the reconstructed HR at K = 8, curve only (orange) and with the true event count (blue), joined by lines, with a dotted line at 1.2; and a line plot of median fold error against the number of posted points K for both variants.](figures/figure2_true_ipd.png)

**Figure 2.** True patient-level check. A: per-dataset fold error, curve only and with the true event count. B: median fold error by number of posted points.

### Real registry records scored against registry-posted hazard ratios

The re-run of `gallery_expanded.js` reproduced the repository's file for the 57 scored trials (maximum difference in reconstructed HR 0.0005). The repository reports 47 of 57 inside the registry's 95% interval (we find 46 without its rounding of the reconstructed HR to 3 decimals; one value sits on a limit). The scoring has a defect. In 36 of the 84 two-arm Tier A trials of the validation-grade set, the two arms do not carry one experimental and one comparator label; in 21 of the 57 scored trials both arms are labelled experimental. The script looks up the experimental arm, falls back to arm 2, looks up the comparator, and falls back to arm 1; with two experimental arms both lookups return arm 1 and the "HR" is arm 1 against itself, exactly 1.000. Twenty-one of the 57 scored values, and one more that is a genuine flat pair, equal 1 (Table 2).

**Table 2.** Reconstructed HR against registry-posted HR, 57 validation-grade trials.

| Scoring | Trials | Median fold (95% CI) | Within 20% | Inside registry 95% interval (Wilson 95% CI) |
|---|---|---|---|---|
| Repository as published | 57 | 1.15 | 35/57 | 47/57 (46/57 unrounded) |
| of which arm compared with itself (HR = 1) | 21 | 1.15 | 13/21 | 17/21 |
| Arm roles resolvable, reconstruction | 34 | 1.13 (1.06 to 1.25) | 21/34 | 28/34, 82% (66 to 92) |
| Arm roles resolvable, cumulative-hazard ratio | 32* | 1.17 (1.10 to 1.30) | 18/32 | 21/32, 66% (48 to 80) |
| Arm roles resolvable, predict HR = 1 | 34 | 1.42 (1.12 to 1.87) | 12/34 | 16/34, 47% (31 to 63) |
| Roles not resolvable (arm 2 against arm 1) | 23 | 1.34 (1.16 to 1.53) | 10/23 | 12/23, 52% (33 to 71) |

*Two trials have a survival of 1.0 at the last common time and no cumulative hazard ratio.

For the 34 trials with resolvable roles the reconstruction beat both baselines on median error, and on inclusion in the registry interval against predicting HR = 1 (28 against 16 of 34; in the paired comparison the reconstruction was inside the interval and HR = 1 was not in 14 trials, the reverse in 2, exact McNemar p = 0.004, a post hoc test on 34 trials) with overlapping but separated intervals against the cumulative-hazard ratio (28 of 34 against 21 of 32). Among the 18 of these 34 that posted an event count, the reconstruction was inside the interval in 13 (median fold 1.13); among the 16 that did not, in 15 (1.13). For the 23 trials with unresolvable roles the reference arm of the posted HR is unknown and the result is no better than predicting HR = 1 (1.34 against 1.19), which shows that orientation, not curve shape, dominates there. The registry's own intervals are wide: the median ratio of upper to lower limit was 1.98 among the 34, so inclusion is a weak test; even with both roles labelled, orientation of the posted HR is not guaranteed (the reconstructed and posted HR lie on opposite sides of 1 in 5 of the 34, and in one, NCT01740427, 1.47 against 0.58, the inverse of the reconstruction fits much better), and the median absolute z-score of the reconstruction against the posted HR on the 34 was 0.50 (Figure 3).

![Scatter of log reconstructed HR against log registry-posted HR for 57 trials with a line of identity (34 trials with known arm roles as circles, 23 with undetermined roles as crosses), and bars of the proportion inside the registry 95% interval for the reconstruction (28 of 34), the cumulative-hazard ratio (21 of 32) and predicting HR = 1 (16 of 34), with Wilson intervals.](figures/figure3_registry_hr.png)

**Figure 3.** Real registry records. A: reconstructed against posted HR. B: inclusion in the posted 95% interval among trials with resolvable arm roles.

### Published hazard ratios

For 10 of the 20 "high-confidence" comparisons the HR value stored by the repository appears next to an HR phrase in the PubMed abstract (10 of 10); one of these records (PMID 25907621) is a commentary reproducing the abstract of a trial in which the proportional-hazards assumption was reported as violated, so a single HR is a weak target there. The other 10 abstracts were not re-checked. Six of the 20 comparisons (30%) used a reconstructed HR of exactly 1.000 because of the arm-pairing defect, and their published HRs (0.84 to 1.22) lie near 1, so the agreement was automatic. For the 12 with resolvable roles the median fold error was 1.09 (9 within 20%), against 1.24 (6 within 20%) for predicting HR = 1. The repository's "17 of 20 inside the published 95% interval" includes the six non-tests; we could not recompute interval inclusion for all 20 because the published intervals are not stored. For the six unresolvable trials, pairing arm 2 against arm 1 gives HRs that are the inverse of the published value in two cases (1.21 against 0.84 and 1.16 against 0.87) and unrelated in others, again an orientation problem.

### Simulation

Over all settings (Table 3), the curve-only HR had a median fold error of 1.06 at K = 4 and 1.04 at K = 8, and the error grew with censoring: 1.05 (K = 4) and 1.03 (K = 8) at 40% censored, and 1.10 to 1.12 at 74%, where 72% to 82% of estimates stayed within 20%. With the true event count the median was 1.02 to 1.03 at low and medium censoring and 1.06 to 1.09 at 74%, within 20% in 85% to 96% of estimates. Bias was small: the median log error of the event-count variant was between -0.003 and 0.045. Under the delayed-effect scenario at high censoring the curve-only estimate was biased downwards (median log error -0.06 to -0.08) and the event-count variant upwards (0.04).

**Table 3.** Simulation, median fold error of the reconstructed HR (share within 20%), by scenario and censoring; each row pools two Weibull shapes (200 replicates).

| Scenario, dropout rate (realised censoring) | K = 4 curve only | K = 4 event count | K = 8 curve only | K = 8 event count |
|---|---|---|---|---|
| Proportional, 0 (0.40) | 1.05 (100%) | 1.02 (100%) | 1.03 (100%) | 1.02 (100%) |
| Proportional, 0.02 (0.57) | 1.05 (100%) | 1.03 (100%) | 1.03 (100%) | 1.03 (100%) |
| Proportional, 0.06 (0.74) | 1.10 (81%) | 1.07 (85%) | 1.10 (82%) | 1.06 (95%) |
| Delayed effect, 0 (0.41) | 1.05 (100%) | 1.02 (100%) | 1.03 (100%) | 1.02 (100%) |
| Delayed effect, 0.02 (0.56) | 1.04 (100%) | 1.03 (100%) | 1.03 (100%) | 1.03 (100%) |
| Delayed effect, 0.06 (0.74) | 1.11 (75%) | 1.09 (90%) | 1.12 (72%) | 1.07 (96%) |

The multiple-imputation 95% interval covered the true HR in all 480 simulated trials of each variant (curve only; with the event count), in every setting. The median interval width (upper over lower limit) was 2.4 without the event count in all settings and 2.2 to 5.1 with it (Figure 4). For scale, the usual Wald interval for a Cox HR with 78 to 180 events (the range of the simulated trials) is about 1.9 to 2.4 fold wide (exp(7.84/sqrt(events))), yet the target here is the realised HR, which the point estimates recover within 1.1 fold in most trials. The curve-only width is the same in every setting, which indicates that it is set by the imputation range and not by the data. The coverage is therefore conservative by construction, and 100% coverage with such widths is weak evidence of calibration. The repository's true-data coverage re-ran to the same 28 of 29 (97%) with a median width of 2.46 (its draft states 2.3).

![Two panels: median fold error of the reconstructed HR against simulated fraction censored (0.40, 0.56, 0.74) for K = 4 and K = 8, curve only and with the event count; and median width of the 95% interval by censoring, noting that all 480 intervals covered.](figures/figure4_simulation.png)

**Figure 4.** Simulation. A: error against censoring. B: interval width; all 960 intervals covered the true HR.

### Coverage figure

![Horizontal bars on a log scale: 76,067 trials with posted results; 0 with structured number at risk; 288 posting a survival curve (strict detection); 514 (broad); 112 with curve and registry HR; 57 scored 2-arm Tier A with HR; 34 with arm roles determinable.](figures/figure1_coverage.png)

**Figure 1.** From registry to scored trials. The first five bars are stored census values, not re-run. The last two bars are re-run.

### Other stored claims

The repository's pooled-HR check (14 TCGA stage cohorts, true 2.50 against reconstructed 2.64, tau-squared 0.15 against 0.20) re-ran to identical values. It is one case study of 14 prognostic comparisons across cancers, not trials, with the event-count variant on heavily censored data. We did not re-run, and do not use, the repository's Tier B validation, competing-risks validation, head-to-head with simulated digitisation, or its figure-fusion results.

## Discussion

**What the method does.** Given a posted survival curve and arm sizes, the software returns records that reproduce the posted survival values and the posted event count. On patient-level data with the true event count it recovered the HR to a median fold of 1.04, and the result was stable to 10% error in the count and to the number of posted points. Without the count, the unidentified censoring leaves a larger and K-dependent error (1.15 at 8 points, 1.32 at 4). This is what theory predicts, and our simulation shows it grows with censoring.

**What it cannot do.** It does not reconstruct binary or continuous summaries; it does not recover covariates, subgroups or patient identity; it does not reproduce the sponsor's analysis (stratified, adjusted or on another population); it does not identify the true pattern of censoring; and its HR is not the registry HR unless that HR is imposed by calibration, which is imposition and not recovery. For 23 of 57 validation-grade trials it cannot tell which arm is the reference.

**Applicability.** The stored census puts the applicable population at under 1% of trials with posted results, and the median harvested record posts four time points. At four points, our true-data check gives a curve-only median fold error of 1.32 and only 9 of 29 within 20%. The number of trials is fixed by what sponsors post. The repository's argument that registries should post more survival points and an event count is supported by our results; it is also an argument for care in using the current output.

**Circularity and flattering validation: what we found.** (1) The scoring defect described above removed the validity of 21 of 57 registry comparisons and 6 of 20 published-HR comparisons. We found it because the reconstructed HR was exactly 1.000 in too many rows. It does not affect the engine's reconstruction of curves, but the engine's interval routine uses the same default pairing, so for trials with two experimental labels the HR direction in exports and intervals depends on an arbitrary arm order. (2) The "gold standard" comparisons were also used to choose the method. The event-count default, the best-of selection and the parameters were compared on the same 29 to 52 datasets (the `method_zoo`, `titman_qp`, `advanced_estimators`, `nar_fusion` and `censoring_stratified` scripts all load the same gold-standard configuration), so there is no hold-out; every open dataset on this machine was already in use. (3) The summaries fed to the engine are generated from the truth: evenly spaced, 4-decimal, and with the exact event count. Real postings have four points, coarser values and an event count in one in five records. (4) The true-data headline is dominated by observational cohorts compared on stage and grade, and the heavily censored cohorts are where the event count helps most. (5) The registry-side result used the registry HR as truth, and registry HRs and published HRs themselves differ [12]; the repository states they agree within 25% in about 80% of cases. (6) Harvesting and mapping rules were developed while looking at agreement with registry HRs; the repository's own notes say that apparent method failures traced to mapping and that fixing the mapping unlocked the gains. This is development on the evaluation set. The consequence is optimism: every accuracy figure in this article that comes from the 29 to 52 gold-standard datasets or from the 57 registry trials is an in-sample figure, an upper bound on what a new trial would show, and none should be quoted as expected performance. (7) The 33 "headline checks" pass, but they compare committed summaries with committed rows and committed documents; they test consistency of the repository, not the accuracy of the method, and did not detect (1). A fair validation therefore shows: close HR recovery on true data when the event count is known; materially worse recovery without it; modest superiority over trivial baselines on 34 real registry trials; and no usable evidence yet on real registry curves against true patient-level data of the same trial.

**Intervals.** The multiple-imputation interval has near-constant width without an event count and covered every simulated truth; it is safe but not sharp. We do not claim calibration.

## Limitations

- **No real paired validation.** We have no trial for which both the registry record and true patient-level data are available. The true-data check simulates the registry summary from the truth; the registry check uses a posted HR (a different analysis) as truth.
- **Stored, not re-run.** The census, the harvest of the 595 records and the PubMed extraction were done earlier by the author's scripts against an AACT snapshot that is absent from this machine. We re-ran the engine on the saved records; we re-fetched 10 of 20 abstracts.
- **Small units.** The registry check rests on 34 trials with resolvable roles; the true-data subsets are 5 to 29 datasets. Intervals are wide.
- **Arm roles.** The 57 scored trials were selected by the repository for having a curve and an HR; 23 have no resolvable reference arm and were not usefully scored.
- **Classification.** Which datasets are randomised was judged by us from descriptions.
- **Simulation.** Two Weibull shapes, one sample size, one effect size and a single summary design; truth is the realised HR; intervals use 40 replicates per setting.
- **Not evaluated.** Tier B, competing risks, time-varying HR, calibration to a posted HR, figure fusion, and the repository's pooled-synthesis modules.
- **Same author and same AI system.** The author wrote the software; the re-analysis, the baselines and the simulation were written by the same AI system that drafted this article. No human has checked them.
- **Software state.** The scoring defect is in the repository's validation scripts; whether and how it is repaired is for the owner. The engine copy shipped in 43 repositories was not changed or tested by us.

## What external validation is still needed

1. A set of trials, pre-specified before looking, for which AACT posts a survival curve and for which true patient-level data or an author-supplied reconstruction exist (for example through a data-sharing platform), with the registry summary used as posted and not simulated.
2. A frozen version of the harvesting and scoring pipeline, with the arm-pairing defect fixed, run on a fresh AACT snapshot; the 595 saved records predate any freeze.
3. A hold-out of trials not used to select the method or the mapping rules.
4. For trials that post a curve and an HR, a comparison with figure-based reconstruction of the same trial's published curve, with true patient-level data where available.
5. Independent replication by someone other than the author and the AI system used here.

## Conclusions

Registry-posted survival summaries can be turned into pseudo-IPD with open software, and on patient-level data with a posted event count the resulting HR is close to the truth. Without an event count, with the four points a typical record posts, and on real registry records, the evidence is much weaker than the repository's documents state, partly because of a scoring defect that this article documents. The method is best described as an experimental reconstruction tool for the few hundred registry trials that post a curve, with a validation that remains simulated or surrogate.

## Abbreviations

AACT, Aggregate Analysis of ClinicalTrials.gov; HR, hazard ratio; IPD, individual participant (patient) data; K, number of posted survival time points; ADEMP, aims, data-generating mechanisms, estimands, methods, performance measures.

## Declarations

**Author contributions (CRediT):** [OWNER TO CONFIRM: roles actually performed by each named author; the AI system is not an author]. Suggested for the owner to accept or change: Mahmood Ahmad: conceptualization, software (original `registry-ipd` engine), supervision, writing (review and editing).

**Funding:** [OWNER TO CONFIRM: funding, or "No specific funding was received."]

**Competing interests:** The author developed `registry-ipd` and is the author of the other projects named here [OWNER TO CONFIRM]. The author is an editor of the journal to which this paper is submitted [OWNER TO CONFIRM]; the paper must be handled by an independent editor, with outside peer review, and the author must take no part in editorial decisions about it. [OWNER TO CONFIRM: any other interests.]

**Ethics approval and consent:** The study used aggregate registry records and publicly available de-identified datasets from R packages and the open cBioPortal API. Ethics committee approval was not sought [OWNER TO CONFIRM].

**Consent for publication:** Not applicable.

**Data availability:** Result files (per-dataset errors, per-trial scores, simulation output, reference checks) are in `results/`. The 595 registry records are ClinicalTrials.gov public data held in the `registry-ipd` repository and the open patient-level datasets are held in its `realipd/` folder. [OWNER TO CONFIRM: repository, DOI and licence for the supplementary files; licence terms of the R-package datasets and of the cBioPortal-derived cohorts before redistribution.]

**Code availability:** Analysis scripts are in `code/` (01 to 10); the engine copy used is `code/engine_snapshot_19d0426.js`. The software is at the `registry-ipd` repository, MIT licence per its `package.json`. [OWNER TO CONFIRM: public repository and archived DOI.]

**Use of AI:** An AI agent (Claude, through Claude Code) did the drafting and computation for this article under the author's direction: it re-ran the repository's checks, wrote the scripts in `code/`, ran the baselines, the true-data variants and the simulation, found the scoring defect, fetched and compared PubMed and CrossRef records, and drafted the text. Earlier results in the repository were produced by earlier AI sessions on the same project. No human peer review has taken place. AI is not an author. [OWNER TO CONFIRM wording, and that the author has checked the content and takes responsibility for it.]

**Acknowledgements:** [OWNER TO CONFIRM, or "None."]

## Supplementary material

- CHECKS.md: every number in this article, with the file and command that produced it.
- CHECKLIST.md: reporting checklist and its honest fit.
- results/: all output files named in CHECKS.md, including `pubmed_search_log.md`.
- code/: scripts 01 to 10, `engine_snapshot_19d0426.js`.

## References

1. Kaplan EL, Meier P. Nonparametric estimation from incomplete observations. J Am Stat Assoc. 1958;53:457-481. doi:10.1080/01621459.1958.10501452.
2. Cox DR. Regression models and life-tables. J R Stat Soc Series B Stat Methodol. 1972;34:187-202. doi:10.1111/j.2517-6161.1972.tb00899.x.
3. Guyot P, Ades AE, Ouwens MJNM, Welton NJ. Enhanced secondary analysis of survival data: reconstructing the data from published Kaplan-Meier survival curves. BMC Med Res Methodol. 2012;12:9. doi:10.1186/1471-2288-12-9.
4. Liu N, Zhou Y, Lee JJ. IPDfromKM: reconstruct individual patient data from published Kaplan-Meier survival curves. BMC Med Res Methodol. 2021;21:111. doi:10.1186/s12874-021-01308-8.
5. Wei Y, Royston P. Reconstructing time-to-event data from published Kaplan-Meier curves. Stata J. 2017;17:786-802. doi:10.1177/1536867X1801700402.
6. Hoyle MW, Henley W. Improved curve fits to summary survival data: application to economic evaluation of health technologies. BMC Med Res Methodol. 2011;11:139. doi:10.1186/1471-2288-11-139.
7. Lang L, Zhao Y, Gao Q, Xu Y (names as listed on arXiv). RESOLVE-IPD: high-fidelity individual patient data reconstruction and uncertainty-aware analysis. arXiv:2511.01785. 2025. (Preprint; not peer reviewed.)
8. Zhao Y, Sun H, Ding Y, Xu Y (names as listed on arXiv). KM-GPT: an automated pipeline for reconstructing individual patient data from Kaplan-Meier plots. arXiv:2509.18141. 2025. (Preprint; not peer reviewed.)
9. Tierney JF, Stewart LA, Ghersi D, Burdett S, Sydes MR. Practical methods for incorporating summary time-to-event data into meta-analysis. Trials. 2007;8:16. doi:10.1186/1745-6215-8-16.
10. Zarin DA, Tse T, Williams RJ, Califf RM, Ide NC. The ClinicalTrials.gov results database: update and key issues. N Engl J Med. 2011;364:852-860. doi:10.1056/NEJMsa1012065.
11. Tasneem A, Aberle L, Ananth H, et al. The Database for Aggregate Analysis of ClinicalTrials.gov (AACT) and subsequent regrouping by clinical specialty. PLoS One. 2012;7:e33677. doi:10.1371/journal.pone.0033677.
12. Hartung DM, Zarin DA, Guise JM, McDonagh M, Paynter R, Helfand M. Reporting discrepancies between the ClinicalTrials.gov results database and peer-reviewed publications. Ann Intern Med. 2014;160:477-483. doi:10.7326/M13-0480.
13. Riveros C, Dechartres A, Perrodeau E, Haneef R, Boutron I, Ravaud P. Timing and completeness of trial results posted at ClinicalTrials.gov and published in journals. PLoS Med. 2013;10:e1001566. doi:10.1371/journal.pmed.1001566.
14. Titman AC. Using quadratic programming to reconstruct data from published survival and competing risks analyses. Stat Med. 2026;45:e70474. doi:10.1002/sim.70474.
15. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Stat Med. 2019;38:2074-2102. doi:10.1002/sim.8086.

## Appendix 1. Reporting guidance and its fit

No published reporting guideline covers software that reconstructs pseudo-IPD from registry summaries. ADEMP [15] fits the simulation study; TRIPOD and STARD do not apply (no prediction model, no diagnostic accuracy). The table states the elements used.

**Table A1.** Reporting elements used, and where each is reported.

| Element (ADEMP and general) | Reported in | Met? |
|---|---|---|
| Aims | Introduction; Methods: Analyses | Yes |
| Data-generating mechanisms (simulation) | Methods D | Yes; one sample size and effect size only |
| Estimands (HR fold error, bias, coverage, width) | Methods | Yes |
| Methods compared (curve only, event count, two baselines) | Methods | Yes |
| Performance measures with uncertainty | Results; Table 1 to 3 | Partly: Monte Carlo error not reported for simulation cells |
| Seeds, code, software versions | Methods; CHECKS.md | Partly: package versions not recorded |
| Data sources and access | Methods: Evidence | Partly: AACT snapshot absent; harvest not re-run |
| Pre-specification | Methods: Design | No |
| Independent replication | Limitations | No |
