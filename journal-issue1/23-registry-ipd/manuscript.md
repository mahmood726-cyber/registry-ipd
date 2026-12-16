# Can hazard ratios be reconstructed from ClinicalTrials.gov survival summaries? A validation study of one open tool written by the author

**Article type:** Research (validation of software; simulation and re-analysis).

**Author:** [OWNER TO CONFIRM: full author list and order; as a journal editor the author should consider not being sole or senior author]

**Affiliations:** [OWNER TO CONFIRM]

**ORCID:** [OWNER TO CONFIRM]

**Correspondence:** [OWNER TO CONFIRM: name and e-mail address to publish]

**Running head:** Hazard ratios from registry survival summaries

**Keywords:** Survival Analysis; ClinicalTrials.gov; Kaplan-Meier Estimate; Individual Participant Data; Meta-Analysis as Topic; Software Validation

## Abstract

**Background:** ClinicalTrials.gov posts, for some trials, survival estimates at a few time points in each arm, which could be turned into reconstructed patient-level data without digitising figures. We tested whether `registry-ipd`, an open tool written by the author, recovers hazard ratios (HR) from such summaries.

**Methods:** We used (1) 50 open patient-level datasets, for generating registry-style summaries with known truth; (2) 595 registry records harvested by the author, checked live on 12 December 2026; and (3) a seeded simulation. All analyses were post hoc.

**Results:** On true data (28 datasets, at least 100 per arm; same posted times in both arms), without the number of events the median fold error of the HR was 1.29 with four time points and 1.22 with eight, and the direction of effect was reversed (HR on the other side of 1) in 2 and 1 datasets, all with a true HR near 1. A two-line calculation from the last posted survival values gave 1.27, with 5 reversals. Given the true number of events, error was 1.05 and 1.04 with no reversal. The harvest was unreliable: a live outcome measure reproduced the stored curve in 459 records, 211 had a curve that rose over time, and the stored event counts came from participant-flow withdrawals. A posted HR for the same endpoint let 33 records be scored, 31 with a 95% interval: the reconstruction and the two-line calculation each fell inside it in 27, and HR = 1 in 17. A posted event count was linked in 1 of 200 two-arm records by our first rule and 3 by a broader second. In simulation, default intervals covered the true HR in all 1,200 runs but were 2.2 to 5.9 fold wide; holding the event count fixed gave intervals about 1.2 fold wide that covered 54% to 100%.

**Conclusions:** This tool is not ready to supply HRs for meta-analysis. Its harvested input is faulty and rarely yields a usable event count; without one, at the few time points records typically post, its median error on true data was about the same as a two-line calculation's.

## Introduction

Time-to-event outcomes are summarised by Kaplan-Meier curves [1] and Cox hazard ratios [2]. Meta-analysts who need more than an HR often rebuild pseudo-IPD from published curves, by inverting the Kaplan-Meier equations with the numbers at risk [3]; this is implemented in widely used software [4,5], extended to curve fitting [6] and partly automated with vision models [7,8]. All of these start from a figure. Guyot and colleagues found that the HR from such a reconstruction is reasonably accurate only if at least the numbers at risk or the total number of events are reported [3]. Where only the HR is needed, other methods estimate it from reported statistics, including survival probabilities at stated times [9,10].

ClinicalTrials.gov requires many sponsors to post summary results [11], available as a relational mirror [12]. These can differ from journal reports [13,14]. Some posted outcomes give survival probabilities at several times in each arm, with arm sizes, which is the information a digitised curve gives. `registry-ipd`, written by the author, rebuilds two-arm pseudo-IPD from these fields.

**Prior work.** We searched PubMed on 9 December 2026 (queries and counts are in the data files) and found no method that rebuilds survival data from registry-posted results. The closest method we know is quadratic-programming reconstruction from published tables [15]. PubMed alone does not cover software repositories or most preprints, and the queries were weak, so we make no priority claim. [OWNER TO CONFIRM: overlap with other work by the author on registry or Kaplan-Meier pseudo-IPD.]

**Aim.** To find which HR estimates the software recovers, on what input, and how much of the input it was tested on is sound.

## Methods

### Design

Validation of existing software by re-analysis and simulation. No protocol was registered. Every analysis was chosen after earlier results with the software were known; all are post hoc. There was no independent or human verification.

### Software

One version of the `registry-ipd` engine was used throughout (commit f91657d; a copy is deposited with the scripts, and the SHA-256 of that file begins 5eb3349d). It takes, per arm, the number randomised, survival at posted times and optionally a total event count. With a count it solves a quadratic program in the manner of Titman [15]; without one it runs a Guyot-type inversion [3] and an anchor-exact variant and keeps the closer fit. An ensemble routine gives multiple-imputation intervals over the unknown censoring; by default it uses a supplied event count only loosely, and with the option `pinEvents` it holds the count to within 5%. Below, "curve only" means without an event count, and "pinned" means with the count held in this way.

The output is one data set consistent with the posted summaries. The posted curve does not determine when patients were censored, and the Cox HR depends on that. It has no covariates and does not reproduce a stratified or adjusted analysis.

### True patient-level data

For 50 two-group comparisons distributed with the software (of 52 configured, one was an exact copy of another and one had too few rows), we computed the Cox HR from the full data, generated survival probabilities for both arms at the same K evenly spaced times, up to 0.95 of the longest observed time in the arm with the shorter follow-up (rounded to 4 decimals), arm sizes and the event count, and reconstructed with and without the count. Error is the fold error, exp(|log HR reconstructed - log HR true|). The main set is the 28 comparisons with at least 100 per arm. Most are observational cohorts compared on stage, grade or sex; 4 of the 28 are randomised by the AI system's reading of the dataset descriptions, 12 are cBioPortal cohorts and 12 are other comparisons. One of the sets (laser treatment for diabetic retinopathy) compares the two eyes of each patient as if they were independent arms. Besides fold error we counted reversals: a reconstructed HR on the other side of 1 from the true HR. The software's method and parameters had been chosen on these same datasets, so the results are in-sample. As a baseline needing no reconstruction (the two-line calculation), we divided the log survival of one arm by that of the other at the last time posted in both, a standard way of estimating an HR from survival probabilities [10].

*Correction to earlier drafts.* Earlier drafts gave each arm its own time grid, up to 0.95 of that arm's own longest time. That is not the shape of the registry input: the two arms shared all posted times in 243 of 260 two-arm records (31 of the 33 scored; in the other two the two-line calculation still used a time posted in both). It also meant that the two-line calculation compared survival at different times, although the text said otherwise. A shared grid is now the main analysis; the other constructions are reported as sensitivity analyses. The choice was made after the earlier results were known.

### Real registry records

The 595 records had been harvested by the author's scripts from the 1 June 2026 snapshot of the registry mirror. These files are not in the public software repository; every field the analysis reads is deposited with the scripts. On 12 December 2026 we fetched all 595 records from the ClinicalTrials.gov API (version 2) and saved the arm, outcome and participant-flow modules.

*Curve check.* A stored curve was counted as reproduced if every post-baseline value of every arm appeared in one live outcome measure for the same group, as a proportion or percentage, or as one minus either. This test is lenient: it does not check which row each value came from.

*Stored event counts.* The harvesting step summed withdrawal reasons containing words such as death or progression in participant flow into an event count. We searched the rows of the reproduced outcome measure for a number of events or deaths, and applied a screen to the stored counts: fewer than half the events implied by the first posted survival value in any arm, or more events than patients. No stored count was used in any real-record result.

*Linking by endpoint.* Registry records often post survival probabilities, event counts and HRs in separate outcome measures. We linked them to each reproduced two-arm curve by a written rule (deposited): the other measure had to name the same endpoint in its title (overall survival, progression-free, disease- or recurrence-free, event-free or invasive disease-free survival, otherwise identical wording), with the same type of assessor, identical group titles and the same number of participants in each group. A count had to be a single total of deaths or events per group from a measure other than an adverse-event report. An HR from the curve's own measure was preferred, then one from a measure with an identical time-frame text, then any other. The rule is post hoc: it was written after records missed by a stricter same-measure match had been pointed out and after errors under that match were known. There is no version-control record of when it was written; that it preceded the comparisons made under it rests on the account of the AI system that wrote it. A second version, made after the results of the first were known, also reads a two-row table of events and censored participants that adds up to the group size. It changes counts only, and both versions are reported.

*Reference arm.* A group was a comparator if its title named placebo, control, standard of care, usual care or observation, or its best-matching registered arm was typed as a placebo, active, sham or no-intervention comparator. A record was scored only if exactly one of the two groups qualified. The HR was read as the other arm against it. The registry does not state HR direction as a structured field, so this is an assumption. The AI system read the 33 analysis texts of the scored records: 8 state a direction, all as the rule assumed, and 25 state none. We also compared the time labels of the matched rows with the stored times.

*Comparisons.* We compared the reconstruction made without event counts with HR = 1 and with the two-line calculation (the cumulative-hazard ratio). We report the share inside the posted two-sided 95% interval (Wilson), median fold error, and paired differences (bootstrap, 2,000 resamples). The posted HR is another estimate, often adjusted, not the truth.

### Simulation

Two-arm trials of 150 per arm; Weibull event times (shape 1 or 1.5; control median 24 months); proportional effect (HR 0.65) or delayed effect (HR 1 before month 6, then 0.55); censoring at 36 months plus exponential dropout at 0, 0.02 or 0.06 per month (about 40%, 56% and 74% censored). Truth is the Cox HR realised in each simulated sample. Point estimates used 100 replicates per cell and K = 4 or 8. Intervals used 100 replicates per cell, K = 8 and 100 imputations, in three settings: curve only, event count with default use, and event count pinned. Both arms reached the 36-month censoring time in all 1,200 simulated trials, so their time grids were identical (checked by script) and the correction above does not change the simulation. Coverage is assessed against the realised HR of the same sample: the intervals describe uncertainty from reconstruction only, not sampling uncertainty, so they are not confidence intervals for a treatment effect and cannot be used as meta-analysis weights. Monte Carlo standard errors are given for coverage. Seeds are fixed. After seeing the interval widths, we examined their cause with a diagnostic copy of the engine that makes one choice per imputation for both arms; the software itself was not changed.

### Software versions and reporting

ADEMP [16] guided the simulation report. Node.js 24.16.0; Python 3.13.13 with matplotlib 3.10.9 and python-docx 1.2.0.

## Results

### What the harvested records contain

Figure 1 gives the flow. Of 595 records, 459 had their stored curve reproduced by a live outcome measure and 136 did not. In 211 records at least one stored curve rose over time (189 by more than one percentage point; 113 of the 211 were among the reproduced). In 70, the matching outcome measure reports counts, not survival probabilities. Taken together, 296 records had at least one of these three signs: not reproduced, a rising curve, or a match to a count. A record without them is not thereby verified.

![Bar chart of record numbers at each step: 595 harvested records, 459 with a curve reproduced live, 200 also two-arm, 47 with a hazard ratio for the same endpoint, 33 with a resolved reference arm, 31 with a 95% interval.](figures/figure1_flow.png)

**Figure 1.** From harvested records to scored records, checked against live ClinicalTrials.gov records on 12 December 2026.

A total event count in every arm was stored for 130 records (22%); 129 of them had curve points in every arm and were screened. None of the 129 had a count of events as a row of the reproduced outcome measure by our search of row titles; among all 459 reproduced records one did (NCT00159861, deaths by year in a single-arm measure). The stored numbers are derived from participant flow. In 46 of the 129, at least one arm failed the screen. In one record (NCT01740427), an overall-survival curve carried counts of 10 and 3 events for 444 and 222 patients with about 70% and 65% survival at three years; 10 and 3 are the participant-flow death rows. The screen does not prove error in each of the 46, and passing it does not make a count an outcome event count.

### Real records scored against a posted HR for the same endpoint

Of 200 reproduced two-arm records, 23 had an HR analysis in the same outcome measure as the curve. Linking by endpoint found an HR in 47, 24 of them in a different measure, and the reference-arm rule resolved 33 of the 47. Of these, 26 concern overall, progression-free, disease-free or invasive disease-free survival and 7 other time-to-event endpoints, such as resolution of diarrhoea, manic relapse and disability progression. Each of their curves matched the live rows in row order and none rose. The time labels agreed with the stored times in 32 records; in one (NCT00686959) the harvest had stored 144, 288 and 432 months for years 1, 2 and 3.

Under the first version of the rule an event count was linked for only 1 of the 200 records; under the second, for 3 (NCT01942135, NCT02120417 and NCT05085002), 2 of them scored. For both scored records the harvest had stored wrong counts (2 and 1 instead of 201 and 109; 5 and 1 instead of 39 and 38). With the posted counts the reconstructed HR was 0.79 instead of 0.82 (posted 0.81, 95% CI 0.64 to 1.03) and 0.89 instead of 0.92 (posted 0.93, no 95% interval), so in both the counts moved the estimate away from the posted HR. Two records support no conclusion about accuracy with counts. Nor is 3 the number of records for which the registry holds a count somewhere: the rules reject differently worded titles (NCT00989235 posts a count of relapses beside its relapse curve), ignore deaths reported inside safety measures, and a trial may post counts for an endpoint other than that of the harvested curve (NCT00636168 posts recurrence-or-death counts; its harvested curve is overall survival).

Table 1 and Figure 2 give the results without event counts.

**Table 1.** Estimates without event counts against the posted HR for the same endpoint.

| Estimate | Median fold error, n = 33 (95% CI) | Within 20% | Inside posted 95% interval, n = 31 (Wilson 95% CI) |
|---|---|---|---|
| Reconstruction | 1.08 (1.02 to 1.12) | 27/33 | 27/31 (71% to 95%) |
| Cumulative-hazard ratio | 1.08 (1.04 to 1.13) | 26/33 | 27/31 (71% to 95%) |
| HR = 1 | 1.31 (1.19 to 1.59) | 11/33 | 17/31 (38% to 71%) |

Against the cumulative-hazard ratio, the reconstruction alone was inside the interval in 1 record and the ratio alone in 1 (difference 0.00, 95% CI -0.10 to 0.10); the reconstruction was closer to the posted HR in 20 and further in 13. Against HR = 1 the difference in inclusion was 0.32 (0.16 to 0.48), with 10 records on one side and none on the other. The posted intervals were wide (median ratio of upper to lower limit 1.95), so inclusion is a weak test. The reconstructed and posted HR lay on opposite sides of 1 in 1 record. Median fold error was 1.12 in the 15 records with the HR in the curve's own measure, 1.03 in the 18 linked from another measure, and 1.11 in the 20 whose two measures had identical time-frame text. In those 20 (19 with a 95% interval), the reconstruction fell inside the interval in 16, the two-line calculation in 15 and HR = 1 in 11, with median fold errors of 1.11, 1.12 and 1.46.

![Two panels: scatter of log reconstructed against log posted hazard ratio for 33 records with a line of identity; bars of the share inside the posted 95% interval, 27 of 31 for reconstruction, 27 of 31 for the cumulative-hazard ratio and 17 of 31 for a hazard ratio of one.](figures/figure2_registry_hr.png)

**Figure 2.** Real records, without event counts. A: reconstructed against posted HR. B: share inside the posted 95% interval.

### True patient-level data

With four posted points, the number typical of the harvested files, the HR reconstructed without the event count had a median fold error of 1.29 (bootstrap 95% interval 1.11 to 1.33), 13 of 28 were within 20%, and 2 of 28 reversed the direction of effect; the 90th percentile fold error was 1.50. Eight points gave 1.22 (13 of 28 within 20%, 1 reversal; Figure 3). At no number of points were there more than two reversals, and they were confined to two datasets with true HRs of 1.03 and 1.05, where a change of side means little. With the exact event count there was no reversal and errors were much smaller (Table 2). On real records a count was linked in very few cases, so the count columns describe a best case that the harvest did not supply.

**Table 2.** Error against the true patient-level HR, 28 datasets with at least 100 per arm (in-sample). "Reversed" is the number whose reconstructed HR lay on the other side of 1.

| Setting | Without event count: median fold error (95% CI) | Within 20% | Reversed | With true event count: median fold error (95% CI) | Within 20% | Reversed |
|---|---|---|---|---|---|---|
| K = 3 | 1.30 (1.10 to 1.35) | 13/28 | 2/28 | 1.05 (1.02 to 1.08) | 26/28 | 0/28 |
| K = 4 | 1.29 (1.11 to 1.33) | 13/28 | 2/28 | 1.05 (1.03 to 1.06) | 27/28 | 0/28 |
| K = 6 | 1.26 (1.09 to 1.30) | 13/28 | 2/28 | 1.03 (1.02 to 1.05) | 27/28 | 0/28 |
| K = 8 | 1.22 (1.10 to 1.28) | 13/28 | 1/28 | 1.04 (1.03 to 1.05) | 28/28 | 0/28 |
| K = 12 | 1.17 (1.08 to 1.27) | 15/28 | 2/28 | 1.03 (1.01 to 1.05) | 28/28 | 0/28 |

The two-line calculation uses only the last posted values, which are the same at every K. With three or four time points its median error was slightly lower than that of the reconstruction, although the reconstruction was closer to the true HR in 16 and 17 of 28 datasets and reversed fewer of them. With eight and twelve points the reconstruction was better (Table 3).

**Table 3.** Reconstruction without the event count against the two-line calculation, same 28 datasets and posted points. "Closer" counts the datasets in which one estimate was nearer the true HR than the other (reconstruction : two-line).

| Setting | Reconstruction: median fold error | Within 20% | Reversed | Two-line calculation: median fold error | Within 20% | Reversed | Closer |
|---|---|---|---|---|---|---|---|
| K = 3 | 1.30 | 13/28 | 2/28 | 1.27 | 13/28 | 5/28 | 16 : 12 |
| K = 4 | 1.29 | 13/28 | 2/28 | 1.27 | 13/28 | 5/28 | 17 : 11 |
| K = 6 | 1.26 | 13/28 | 2/28 | 1.27 | 13/28 | 5/28 | 19 : 9 |
| K = 8 | 1.22 | 13/28 | 1/28 | 1.27 | 13/28 | 5/28 | 22 : 6 |
| K = 12 | 1.17 | 15/28 | 2/28 | 1.27 | 13/28 | 5/28 | 23 : 5 |

The time grid mattered. With a shared grid taken to the longer arm's follow-up, the reconstruction without the count gave 1.24 and 1.18 at four and eight points, with 4 and 2 reversals; the two-line calculation gave 1.25 and 1.25, with 6 and 6 reversals (defined in 27 of 28). With a separate grid for each arm, as in earlier drafts, the reconstruction gave 1.32 and 1.16 at four and eight points, with 8 and 5 reversals, and the two-line calculation 1.35 and 1.23, with 8 and 8 reversals. With the true count the median was 1.03 to 1.05 under all three constructions, with at most 1 reversal.

Error without the count differed by data source, and the overall median mixes them. At eight points the median was 1.03 in the 4 randomised sets, 1.29 in the 12 cBioPortal cohorts and 1.12 in the 12 others (at four points 1.05, 1.34 and 1.14).

Over all 50 datasets the median without the count was 1.22 at K = 4 and 1.14 at K = 8; 4 and 3 of 50 were reversed (all with a true HR between 0.99 and 1.05), against 2 and 2 with the true count.

![Dot plot of fold error for 28 datasets with and without the true event count, and median fold error against the number of posted time points.](figures/figure3_true_ipd.png)

**Figure 3.** True-data check. A: per dataset at eight points. B: median by number of points.

### Simulation

Without the event count, median fold error ranged from 1.03 to 1.05 at about 40% censoring and from 1.10 to 1.12 at about 74%; with the event count it was 1.02 to 1.09 (Table 4). The estimate without the count reversed the direction of effect in 24 of 1,200 runs at both four and eight points, and the estimate with the count in 12 and 8.

**Table 4.** Median fold error of the HR (share within 20%); each row pools two Weibull shapes, 200 replicates (Monte Carlo standard error of a share at most 3.5 percentage points).

| Effect, censored fraction | K = 4 curve only | K = 4 with count | K = 8 curve only | K = 8 with count |
|---|---|---|---|---|
| Proportional, 0.40 | 1.05 (100%) | 1.02 (100%) | 1.03 (100%) | 1.02 (100%) |
| Proportional, 0.57 | 1.05 (100%) | 1.03 (100%) | 1.03 (100%) | 1.03 (100%) |
| Proportional, 0.74 | 1.10 (81%) | 1.07 (85%) | 1.10 (82%) | 1.06 (95%) |
| Delayed, 0.41 | 1.05 (100%) | 1.02 (100%) | 1.03 (100%) | 1.02 (100%) |
| Delayed, 0.56 | 1.04 (100%) | 1.03 (100%) | 1.03 (100%) | 1.03 (100%) |
| Delayed, 0.74 | 1.11 (75%) | 1.09 (90%) | 1.12 (72%) | 1.07 (96%) |

The interval results depend on how the event count is used (Table 5, Figure 4). The curve-only and default intervals covered the true HR in every one of 1,200 runs each. Their widths, 2.4 fold curve-only and 2.2 to 5.9 fold by cell with the count, are far too wide for most uses, and 100% coverage is not calibration. The curve-only width hardly changed with censoring, which suggests it is set by the imputation range. With a supplied count, the default width did not fall steadily with information: its mean was widest at the heaviest censoring and was greater than the curve-only width at two of three censoring levels. In the engine, each arm of each imputation independently takes either a value near the supplied count or a value between 55% and 100% of the curve-only event count, so one arm can be near the count while the other is far from it. At the heaviest censoring the true count was below that band in most runs (74% to 100% by cell). In the diagnostic copy that makes one choice for both arms, the median width was 2.3 fold in all 12 cells and all runs were covered. We regard the per-arm choice as a design defect of the software.

Pinning the count gave intervals about 1.2 fold wide that covered all runs without dropout but fell to 54% to 64% in cells with the heaviest dropout. The pinned interval is therefore badly over-confident under dropout, even with an exact count.

**Table 5.** Coverage of the realised HR (Monte Carlo standard error) and mean of cell median widths; 200 replicates per row.

| Effect, censored fraction | Curve only | Count, default | Count, pinned |
|---|---|---|---|
| Proportional, 0.40 | 100% (0); 2.40 | 100% (0); 3.48 | 100% (0); 1.16 |
| Proportional, 0.57 | 100% (0); 2.40 | 100% (0); 2.25 | 76% (3.0); 1.16 |
| Proportional, 0.74 | 100% (0); 2.40 | 100% (0); 4.95 | 56% (3.5); 1.17 |
| Delayed, 0.41 | 100% (0); 2.41 | 100% (0); 3.50 | 100% (0); 1.17 |
| Delayed, 0.56 | 100% (0); 2.41 | 100% (0); 2.24 | 82% (2.7); 1.16 |
| Delayed, 0.74 | 100% (0); 2.40 | 100% (0); 4.60 | 59% (3.5); 1.17 |

![Two panels against simulated censored fraction: coverage, which stays at 100% for curve-only and default intervals and falls below 60% for pinned intervals; and median interval width (mean of cell medians).](figures/figure4_simulation.png)

**Figure 4.** Simulation intervals, K = 8. A: coverage. B: mean of cell median widths.

## Discussion

On clean input generated from patient data, the engine recovers the HR well when it is given the exact event count and only moderately without it. This agrees with the earlier finding for reconstruction from published curves [3]. Without the count the typical error at four time points was about 1.3 fold, too large for an HR that is to enter a pooled result. Changes of direction on a shared grid were few and confined to true HRs near 1; the higher numbers in earlier drafts came from the separate grids. On the registry, the harvesting step produced many curves that are not survival curves and event counts that are not outcome events. Posted HRs are less scarce than a same-measure search suggests, because they often sit in a sibling measure, but the counts that the reconstruction needs were linked in very few records. With three or four time points on true data, and on the records that could be scored, the two-line calculation did about as well as the reconstruction; the reconstruction was clearly better on true data only with more time points than these records typically post.

Accuracy figures against registry and published HRs that were distributed with the software came from scripts that could compare an arm with itself; they have not been regenerated. Its true-data figures used a separate time grid for each arm (see Methods). [OWNER TO CONFIRM: repair and correction of the software's documents.]

The findings concern one tool and one harvest. They do not show that registry reconstruction is impossible. A sound pipeline would need to read each outcome's parameter type, unit and row labels, take event counts and HRs only from measures of the same endpoint, and be frozen before testing.

## Limitations

- No trial had both a registry record and true patient-level data, so no estimate here is a validation on real input.
- The real-record comparison has 31 or 33 records, selected by the availability of an HR, and its reference is another estimate, sometimes from a longer follow-up than the curve.
- Both versions of the linking rule are post hoc, the second made after results; no version-control record dates them. They read titles rather than endpoint definitions, and the links have not been checked by a human.
- The curve check is lenient and the signs of harvesting faults are screens, not record-by-record adjudication. The event-row search used row titles.
- The reference-arm rule infers HR direction.
- The harvest was not rebuilt; the snapshot it came from was not available.
- True-data results are in-sample, mostly observational cohorts, and sensitive to how the posted time grid is built; the main construction was chosen after an earlier, unsuitable one.
- The simulation has one sample size and one effect size, and no baseline without reconstruction.
- The software's author is the paper's author, the analyses and draft were produced by an AI system, and no human has checked them.

## What would be needed next

A rebuilt harvest with the faults above fixed; a frozen scoring pipeline applied to records not used in development; comparison with figure-based reconstruction and, where obtainable, with true patient-level data; and replication by someone independent of the author and the AI system.

## Conclusions

`registry-ipd` should not at present be used to supply HRs for meta-analysis. Its arithmetic behaves reasonably on clean summaries when the event count is known and much less well without it, but its harvested registry input is unreliable, a posted event count could be linked to very few of its records, and its intervals are either very wide or, when the count is pinned, over-confident.

## Abbreviations

API, application programming interface; HR, hazard ratio; IPD, individual participant data; K, number of posted time points; ADEMP, aims, data-generating mechanisms, estimands, methods, performance measures.

## Declarations

**Author contributions (CRediT):** [OWNER TO CONFIRM: roles actually performed by each named author; the AI system is not an author.]

**Funding:** [OWNER TO CONFIRM]

**Competing interests:** The author developed `registry-ipd` [OWNER TO CONFIRM]. [OWNER TO CONFIRM: whether the author edits the journal of submission; if so an independent editor and outside peer review are required, with no role for the author in decisions. Any other interests.]

**Ethics approval and consent:** Aggregate registry records and public de-identified datasets only; approval was not sought [OWNER TO CONFIRM].

**Consent for publication:** Not applicable.

**Data availability:** The result files, every field of the harvested records that the analysis reads and the fetched registry modules (dated 12 December 2026) and both versions of the endpoint-linking rule are supplied with the study files, so the real-record results can be re-run from them. The true-data scripts cannot run from the study files alone: they need the public software repository, which holds the patient-level datasets. [OWNER TO CONFIRM: deposit, DOI, licence, and redistribution terms of the datasets.]

**Code availability:** The analysis scripts and the engine copy (commit f91657d of the software) are supplied with the study files. The software is public at github.com/mahmood726-cyber/registry-ipd under an MIT licence stated in its package file. [OWNER TO CONFIRM: archived release and DOI.]

**Use of AI:** An AI system (Claude, Anthropic, through Claude Code) wrote the analysis scripts, ran the analyses, fetched the registry records and drafted and revised the text, under the author's direction. An earlier draft was reviewed by an AI panel, which is not peer review; its points were checked against code and data before changes were made. Earlier material in the software repository was also produced with AI assistance. No human has checked the analyses or the text. AI is not an author. [OWNER TO CONFIRM wording and responsibility for the content.]

**Acknowledgements:** [OWNER TO CONFIRM, or "None."]

## References

1. Kaplan EL, Meier P. Nonparametric estimation from incomplete observations. J Am Stat Assoc. 1958;53:457-481. doi:10.1080/01621459.1958.10501452.
2. Cox DR. Regression models and life-tables. J R Stat Soc Series B Stat Methodol. 1972;34:187-202. doi:10.1111/j.2517-6161.1972.tb00899.x.
3. Guyot P, Ades AE, Ouwens MJNM, Welton NJ. Enhanced secondary analysis of survival data: reconstructing the data from published Kaplan-Meier survival curves. BMC Med Res Methodol. 2012;12:9. doi:10.1186/1471-2288-12-9.
4. Liu N, Zhou Y, Lee JJ. IPDfromKM: reconstruct individual patient data from published Kaplan-Meier survival curves. BMC Med Res Methodol. 2021;21:111. doi:10.1186/s12874-021-01308-8.
5. Wei Y, Royston P. Reconstructing time-to-event data from published Kaplan-Meier curves. Stata J. 2017;17:786-802. doi:10.1177/1536867X1801700402.
6. Hoyle MW, Henley W. Improved curve fits to summary survival data: application to economic evaluation of health technologies. BMC Med Res Methodol. 2011;11:139. doi:10.1186/1471-2288-11-139.
7. Lang L, Zhao Y, Gao Q, Xu Y. RESOLVE-IPD: high-fidelity individual patient data reconstruction and uncertainty-aware analysis. arXiv:2511.01785. 2025. (Preprint; not peer reviewed.)
8. Zhao Y, Sun H, Ding Y, Xu Y. KM-GPT: an automated pipeline for reconstructing individual patient data from Kaplan-Meier plots. arXiv:2509.18141. 2025. (Preprint; not peer reviewed.)
9. Tierney JF, Stewart LA, Ghersi D, Burdett S, Sydes MR. Practical methods for incorporating summary time-to-event data into meta-analysis. Trials. 2007;8:16. doi:10.1186/1745-6215-8-16.
10. Parmar MK, Torri V, Stewart L. Extracting summary statistics to perform meta-analyses of the published literature for survival endpoints. Stat Med. 1998;17:2815-2834. doi:10.1002/(SICI)1097-0258(19981230)17:24<2815::AID-SIM110>3.0.CO;2-8.
11. Zarin DA, Tse T, Williams RJ, Califf RM, Ide NC. The ClinicalTrials.gov results database: update and key issues. N Engl J Med. 2011;364:852-860. doi:10.1056/NEJMsa1012065.
12. Tasneem A, Aberle L, Ananth H, et al. The Database for Aggregate Analysis of ClinicalTrials.gov (AACT) and subsequent regrouping by clinical specialty. PLoS One. 2012;7:e33677. doi:10.1371/journal.pone.0033677.
13. Hartung DM, Zarin DA, Guise JM, McDonagh M, Paynter R, Helfand M. Reporting discrepancies between the ClinicalTrials.gov results database and peer-reviewed publications. Ann Intern Med. 2014;160:477-483. doi:10.7326/M13-0480.
14. Riveros C, Dechartres A, Perrodeau E, Haneef R, Boutron I, Ravaud P. Timing and completeness of trial results posted at ClinicalTrials.gov and published in journals. PLoS Med. 2013;10:e1001566. doi:10.1371/journal.pmed.1001566.
15. Titman AC. Using quadratic programming to reconstruct data from published survival and competing risks analyses. Stat Med. 2026;45:e70474. doi:10.1002/sim.70474.
16. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Stat Med. 2019;38:2074-2102. doi:10.1002/sim.8086.
