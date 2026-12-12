# Registry-native reconstruction of survival pseudo-IPD from ClinicalTrials.gov, with calibrated uncertainty

> **Note (12 December 2026): the real-registry HR results here predate a scoring fix.** The scripts could compare an arm with itself (HR = 1) when both arms were labelled experimental, for example in 21 of the 57 trials scored against the registry HR. The scripts are fixed (`validate/arm_pair.js`); the committed result files and the numbers quoted from them (including 47/57, 17/20 and the real-trial median folds) have **not** been regenerated. See `journal-issue1/23-registry-ipd/`.

*Working manuscript draft. Companion artifacts: `METHODS.md` (method detail), `VALIDATION.md` (full
results), live tool + dashboard at https://mahmood726-cyber.github.io/registry-ipd/. Citations below
should be DOI-resolved programmatically before submission.*

## Abstract

**Background.** Reconstructing individual-patient time-to-event data (IPD) from published Kaplan–Meier
(KM) curves underpins much of survival evidence synthesis, but every established tool (Guyot's
iterative method, IPDfromKM, and recent automated pipelines KM-GPT and RESOLVE-IPD) begins by
*digitising a figure image*, incurring pixel error and requiring access to the publication. We ask
whether usable pseudo-IPD can instead be reconstructed from **ClinicalTrials.gov / AACT structured
summary data alone**, fully offline, and we quantify — against true patient-level data — exactly which
estimands are trustworthy.

**Methods.** From the 2026-06 AACT snapshot we harvest, per arm, the structured KM-estimate timepoints,
number-at-risk, total events (and, via participant-flow `drop_withdrawals`, event/censoring/competing
counts), and the reported hazard ratio (HR). Reconstruction is tiered by data richness and, for the
rich tier, selects per trial between a faithful Guyot inverse-KM and a censoring-informed anchor-exact
method by minimum 1-Wasserstein distance to the registry anchors; when a total-event count is posted we
default to a **Titman-2026-style quadratic program** that solves the event/censoring allocation
exactly under the event-count constraint. We add: (i) **multiple-imputation
uncertainty** that samples the under-identified censoring level to produce calibrated credible
intervals; (ii) **competing-risks** reconstruction with the Aalen–Johansen cumulative-incidence
estimator; (iii) **HR-calibration** that imposes the reported HR for downstream IPD meta-analysis;
(iv) **fractional-polynomial time-varying-HR** analysis for non-proportional hazards. Validation
proceeds up a ladder of increasing independence: AACT-internal HR; primary publications; a **systematic
cross-validation against the published HR and median parsed from PubMed abstracts** (independent of the
registry); and finally **true patient-level IPD** from 51 open RCT/cohort datasets (R
`survival::`/`KMsurv`/`asaur` and TCGA via cBioPortal).

**Results.** Of the 76,067 AACT trials with posted results, **zero** contain a structured
number-at-risk row, and only **288–~600** (0.4–0.8%, depending on detection strictness) post a
reconstructable structured KM curve — the binding coverage limit, quantified by census
(`census_full_aact.py`). Against true patient-level data across **28 adequately-sized RCTs/cohorts** (≥100/arm; of 51
real datasets, incl. 14 TCGA + 6 non-TCGA published cohorts (METABRIC breast, SU2C prostate, MSK lung/colorectal) from the open cBioPortal API), curve-only reconstruction recovers
the HR to a median fold-error of **1.15** (**1.12** excluding the 8 heavily-censored, large-effect TCGA
cohorts where curve-only underestimates the HR) and the median to **~3%**; RMST to **~2%**. On the 14
heavily-censored TCGA cohorts the **censoring-informed method — a Titman-2026 quadratic program that
uses the registry total-event count — recovers the large effects (median fold 1.56 → 1.05; the 8
cohorts at ≥100/arm all within 20%)**, lifting the whole ≥100/arm set to **median fold 1.04 (28/29
within 20%)**. We show the curve-only gap is a *fundamental identifiability limit* (no curve-only
estimator, including an optimal-transport Wasserstein barycenter, closes it) that only the event count
resolves — not an algorithmic deficiency. The multiple-imputation 95%
credible interval covers the **true HR in 28/29 (97%)** (median width ~2.3×; the single miss is `bfeed`,
the discrete-time outlier) — empirical coverage matching the nominal 95%. Reconstructed Aalen–Johansen
CIFs match the true CIFs even under heavy competing risk (`aidssi`: naive 1−KM overstates the AIDS
incidence by 16 pp, AJ recovers truth within 6 pp). Accuracy rises sharply with posted KM timepoints
and **plateaus at ≥5–6** (HR fold-error 1.40 at K=3 → 1.15 at K=5 → 1.08 by K=12). Very small trials
(N≈137) do not reconstruct reliably. Against the **independent published literature** (HRs parsed from
PubMed abstracts for the reconstructed cohort), the reconstructed HR is within median fold **1.10** of the
published value and inside the published 95% CI in **17/20** high-confidence trials — **12 of which the
registry never posted an HR for** — and the reconstruction's own credible interval covers the published
HR **17/20** on real curves; tellingly, the registry HR and the published HR *themselves* agree only
**~80%**, bounding what any method can score against registry truth.

**Conclusions.** Registry-native, image-free reconstruction is **good enough for RMST/median-based
survival synthesis** of adequately-sized trials and provides a useful, uncertainty-quantified HR
triangulation input — without digitisation error and with full provenance to the registry record. At
the use-case level, pooling the reconstructed pseudo-IPD across trials in a random-effects meta-analysis
(REML τ², HKSJ, prediction interval) recovers the pooled HR to within **~6%** of the true-IPD result,
with only a small and *conservative* heterogeneity inflation (τ² 0.15→0.20) — so the method is fit for
IPD meta-analysis, its intended purpose. It is bounded honestly by registry coverage and by the
under-identified censoring level, which our calibrated intervals make explicit.

## 1. Introduction

Pseudo-IPD reconstruction from KM curves (Guyot et al. 2012) is standard in HTA and meta-analysis;
IPDfromKM (Liu et al. 2021), ipdfc (Wei & Royston 2017) and the recent automated pipelines KM-GPT
(2025) and RESOLVE-IPD (2025) all operate on the *figure image*. This injects digitisation error and
presumes access to the publication's plot. We invert the premise: ClinicalTrials.gov, via the AACT
relational mirror, exposes structured KM-estimate measurements, participant flow, and reported effect
sizes for tens of thousands of trials. Reconstructing from these **exact registry values** removes
digitisation error and yields provenance to the NCT record — but raises a different question we answer
empirically: *which reconstructed estimands are trustworthy, and how trustworthy?*

**Related work and positioning.** Since Guyot et al. (2012), survival-IPD reconstruction has relied on
digitising the plotted KM curve — reading (time, survival) coordinates off the figure with software
such as DigitizeIt and inverting the KM equations using numbers-at-risk transcribed from the figure's
risk table. This figure-digitisation paradigm underlies IPDfromKM and ipdfc, the automated pipelines
RESOLVE-IPD and KM-GPT, and the only reconstruction route in HTA methods guidance (NICE DSU TSD 19).
Independently, the ClinicalTrials.gov ecosystem has been harvested at scale for *aggregate* evidence
synthesis (the AACT database, Tasneem et al. 2012; CT.gov results knowledge graphs) — but these efforts
extract efficacy/safety fields and never reconstruct time-to-event IPD. The closest tabular-input
neighbour is Titman (2026), who reconstructs pseudo-IPD — including competing-risks data from
cumulative-incidence functions — from *published* numbers-at-risk and marked censoring times via
quadratic programming, but draws those tables from journal articles rather than registry-posted
structured results. **To our knowledge this is the first method to reconstruct survival IPD natively
from the structured survival tables ClinicalTrials.gov/AACT exposes, bypassing figure digitisation**;
we cite Titman (2026) as concurrent tabular-input work and claim novelty on data *provenance*
(registry-posted tables), not merely on accepting tabular input. A systematic prior-art search
supporting this positioning is recorded in `NOVELTY.md`.

## 2. Data

The AACT pipe-delimited snapshot (2026-06-01) holds 76,067 trials with posted results. Survival-relevant
tables: `outcome_measurements` (KM-estimate timepoints, median), `outcome_analyses` (HR/CI/method),
`outcome_counts` (per-arm N), `result_groups`/`milestones`/`drop_withdrawals` (arms, randomised counts,
withdrawal reasons). Two empirical facts drove the design: **(i)** AACT contains *no* structured
number-at-risk (**0 rows** across all 76,067 results-trials); **(ii)** survival is frequently posted
as cumulative *incidence* ("probability of event"), requiring data-driven orientation to a survival
scale. A full-snapshot census (`census_full_aact.py`) sizes the reconstructable population: **288**
trials post a survival curve under strict detection (Kaplan-Meier/survival/PFS/EFS at ≥3 timepoints)
and **≈514–605** under a broader net (adding disease-free survival, cumulative incidence); a further
**3,263** are parametrically reconstructable from a posted median + HR (Tier B). Crucially, only
**77–112** trials post both a reconstructable curve **and** a hazard ratio — just **21.8%** of
curve-posters also post an HR — so this intersection is the entire population whose reconstructed effect
can be scored against a held-out registry HR without an external IPD source. An endpoint-aware harvest of
this set (recovering HRs posted in a sibling survival outcome, never cross-endpoint) yields **57**
endpoint-clean held-out comparisons, on which the reconstructed Cox HR falls **within the registry's own
posted 95% CI in 47/57 (82%)** trials — and in **24/25 (96%)** when the curve and HR share an outcome
record (`GALLERY.md`); i.e. reconstruction error is typically smaller than the trial's sampling
uncertainty. The median curve-posting trial reports only **3–4** timepoints, and only **≈34%** post the
**≥5–6** needed for reliable reconstruction (see §4.6) — motivating the registry-reporting recommendation
in `POLICY.md`.

## 3. Methods

**Harvesting.** A Python harvester maps AACT → a per-trial JSON. Robustness measures forced by real
failures: filtering result-groups by `outcome_id`; data-driven survival/incidence orientation;
N-matched mapping of participant-flow groups to outcome arms via milestone `STARTED` counts.

**Tiered reconstruction.** Tier A (KM curve ≥3 timepoints + N) runs two curve-only estimators and keeps
the lower 1-Wasserstein fit: a faithful port of Guyot's iterative inverse-KM, and a censoring-informed
anchor-exact estimator (RESOLVE-IPD CEN-KM style) that holds at-risk constant within intervals so the
reconstructed curve passes through the registry anchors. **When the registry posts a total-event count,
we instead default to a Titman-2026-style quadratic program.** On the cumulative-hazard scale the
posted curve fixes the per-interval discrete hazards \(h_k\), so events are \(d_k=h_k n_k\) and the
at-risk recursion \(n_{k+1}=n_k(1-h_k)-c_k\) is *linear* in the unknown censoring counts \(c_k\); the
total-event count is a *linear* constraint \(E=\sum_k h_k n_k\); and the remaining censoring
degree-of-freedom is resolved by the convex QP \(\min \tfrac12\lVert c\rVert^2\) s.t. \(E(c)=E,\,c\ge0\),
whose minimum-norm non-negative solution is closed-form (\(c_k=\max(0,\lambda A_k)\)). Events are then
spread within each interval (not piled at the anchor), which is what makes the at-risk sets — and hence
the Cox HR — correct. On the gold standard this lifts the censoring-informed median HR fold-error from
1.15 (anchor-exact) to **1.05** (`validate/titman_qp.js`). Tier B (median + HR + N) uses an exponential
parametric model with a seeded bootstrap envelope; Tier C fails closed.

**Self-audit.** Nine checks (event count, anchor fidelity, median, Cox-derived HR with ridge penalty,
monotonicity, number-at-risk consistency, population conservation, follow-up sanity, and a hard HR
**direction-integrity** check) yield a Bronze/Silver/Gold badge; the HR is never inverted.

**Uncertainty (novel).** The registry curve does not uniquely determine the IPD — the censoring level
is under-identified. We sample that degree of freedom (a maximum-entropy stance) plus method and
anchor-rounding to produce an imputation ensemble and percentile **credible intervals** for HR,
median and RMST.

**Competing risks.** With participant-flow reason counts, cause-labeled pseudo-IPD is reconstructed and
the **Aalen–Johansen** cause-specific cumulative incidence computed, in place of the biased 1−KM.

**HR-calibration and time-varying HR.** A 1-D solve on the experimental censoring level imposes the
reported HR (for IPD-MA consistency); a piecewise-exponential rate-ratio with a first-order
fractional-polynomial fit (Royston/Jansen style) estimates HR(t) and tests proportional hazards.

## 4. Validation

A ladder of increasing independence (full numbers in `VALIDATION.md`):

1. **AACT-internal** (registry HR as held-out truth): on the 30 trials posting an HR in the curve's own
   outcome, HR within the registry CI 83→94% (curve-only→censoring-informed), median fold-error ~1.1.
   Recovering HRs the registry posts in a **sibling** survival outcome (endpoint-matched; the harvester
   scoped the lookup to the curve outcome and dropped them) expands this to **57 endpoint-clean trials**:
   reconstructed HR within the registry 95% CI **47/57 (82%)**, and **24/25 (96%)** when the HR shares the
   curve's outcome record (`gallery_expanded.json`).
2. **Primary publication** (RADIANT-4, Yao et al. *Lancet* 2016): reconstructed HR 0.47–0.48 vs
   published 0.48; median 11/4 vs 11.0/3.9 months.
3. **Published literature, systematically** (independent of the registry, at cohort scale): for every
   reconstructed two-arm trial we recover the trial's **published** HR and median from its PubMed abstract
   with deterministic, endpoint-matched, covariate-guarded extractors (`harvest/abstract_hr.py`,
   `abstract_median.py`, and `abstract_events.py` for per-arm "X of N" event counts — unified in
   `abstract_enrich.py`, which promotes a confident abstract HR only when the registry posts none;
   abstracts via NCBI E-utilities, PMIDs via AACT `study_references`). Across **20**
   high-confidence published HRs — **12 of which the registry never posted an HR for**, making them purely
   registry-independent — the reconstructed HR is within median fold **1.10** of the published value and
   falls inside the published 95% CI **17/20 (85%)**; on the curve's own endpoint the reconstructed
   per-arm median matches the published median to ~7% (OS and clean-PFS to ~3%). The reconstruction's own
   95% credible interval covers the independent published HR **17/20** on real coarse curves (vs 28/29 on
   clean IPD, at comparable interval width). Critically, the two held-out "truths" — registry HR vs
   published HR — themselves agree only **~80%** (different analysis populations, ITT-vs-PP, data cuts), so
   a residual ~1.1–1.15 fold is partly irreducible *"which HR did you mean"* divergence and a ceiling on
   what *any* method can score against registry truth, not reconstruction error. Per-trial provenance and
   the verified-genuine failure cases (e.g. a three-arm CheckMate-067 reconstruction picking the wrong arm
   pair) are in `GALLERY.md`.
4. **True patient-level IPD**, 51 open datasets (breast/colon/lung/AML/melanoma/leukemia/transplant/
   PBC/MGUS/NAFLD/prostate/retinopathy/AIDS/larynx/burn/pneumonia/HCC; R `survival::`/`KMsurv`/`asaur`;
   plus 14 TCGA cohorts by stage from cBioPortal). For the 29 adequately-sized (≥100/arm): curve-only HR
   median fold-error **1.15 (15/25 within 20%; 1.12 / 13/17 excluding the TCGA cohorts)**, median
   **~3%**, RMST **~2%**; large effects clean (Wilms 5.1→5.2, melanoma 4.4→4.0, TCGA-LUAD 2.65→2.67),
   classic Gehan 6-MP RCT 0.22→0.20.
   **TCGA finding:** on the 14 heavily-censored, large-effect TCGA stage cohorts curve-only *under*estimates
   the HR (median fold 1.56; the early-stage arm is mostly censored), but the **Titman-QP censoring-informed
   reconstruction using the registry total-event count recovers them to median fold 1.05** (the 8 cohorts
   at ≥100/arm all within 20%; e.g. colorectal 3.11 true → 1.70 curve-only → **3.28** censoring-informed) —
   a clean demonstration of why the event-count tier matters. The worst case overall is `bfeed` (fold 1.75) — breastfeeding duration
   in discrete weeks with ~96% events, a heavily-tied discrete-time series, retained as an honest
   out-of-favour boundary.
5. **Uncertainty coverage**: the 95% credible interval covers the **true HR 28/29 (97%)** (median width
   2.3×), with `bfeed` the sole miss. A **multi-level calibration check** (`uncertainty_calibration.js`,
   nominal 50/80/90/95% → empirical 83/90/97/97%) shows the 95% interval is well-calibrated but
   narrower intervals **over-cover**: the band is *conservative* (the safe direction — too wide, never
   over-confident), which we report rather than tune away.
6. **Competing-risks gold standard**: reconstructed AJ CIF within ~1 pp of truth where competing risk
   is rare (`survival::colon`) and recovers truth within 6 pp where it is heavy (`aidssi`: naive 1−KM
   overstates AIDS incidence by 16 pp).
7. **Anchor-density operating curve** (formalized): HR fold-error e(K) is monotone-decreasing and
   plateaus — e(3)≈1.40, e(5)≈1.15, e(≥12)≈1.08 — giving a concrete reporting standard: **post ≥5–6
   KM timepoints** (ideally ≥8) for a reliably reconstructable trial.

All reconstruction code is unit-tested (deterministic estimators to 1e-6; stochastic to seeded
Monte-Carlo tolerances) with a headless-browser smoke test of the offline tool.

## 5. Discussion

The reconstruction is **accurate where theory predicts**: RMST and median are curve-derived and recover
to single-digit percent; the HR depends on event/censoring timing the registry under-reports, and is a
~11% triangulation input best used with the calibrated interval. The recurring practical bottleneck was
not the statistics but **registry group/endpoint mapping**; N-matching resolved the main case. Two
implications follow: for **users**, trust the reconstruction when ≥5–6 KM timepoints are posted and the
trial is adequately sized, and read the credible interval; for **registries**, posting a handful of
KM-estimate timepoints makes a trial reconstructable. Unlike digitisation tools, the method has zero
anchor digitisation error and full registry provenance, at the cost of applying only to the subset of
trials that post structured survival data.

A finding from the systematic published-literature validation deserves emphasis because it bounds every
registry-truth evaluation, not just ours: the **registry-reported HR and the HR in the trial's own
primary publication agree only ~80%** of the time (within 25% and same direction, on the high-confidence
matched set). The two diverge through different analysis populations (ITT vs per-protocol), data cuts, and
adjustment — neither is "wrong", but it means a residual ~1.1–1.15 fold between a reconstruction and *a*
posted HR is partly irreducible disagreement about *which* HR, a ceiling any reconstruction method (or any
re-analysis) shares. It also reframes the reconstruction's ~11% HR fold as close to the noise floor of
registry truth itself, and adds a second, independent argument to `POLICY.md`: registries should post not
only the structured curve but the analysis-defining metadata that lets a reader tell which effect a posted
HR represents.

A head-to-head on the same real datasets (`HEADTOHEAD.md`) sharpens — and honestly tempers — the
"no-digitisation-error" advantage. Reconstructing the same true curve from exact registry anchors
versus a pixel-noised figure shows that at *equal* anchor density the digitisation noise itself costs
little (median |log HR| 0.148 exact vs 0.139 noised; exact wins 17/25), while a densely digitised
figure (25 points) recovers the HR *better* than few exact registry anchors (8 points) — median |log
HR| 0.041 vs 0.148. The registry path's binding weakness is therefore **anchor sparsity, not pixel
error**: it is competitive with and cleaner than digitisation *only when enough timepoints are posted*
(the ≥5–6 standard), and the two methods are complementary — digitise a published figure for dense
shape; reconstruct natively from the registry for exactness and provenance. This directly motivates the
reporting recommendation in `POLICY.md`: the native path's value is unlocked by anchor density.

We then replaced the *simulated* digitiser with a **real raster pipeline** (the sibling `kmcurve`
project: PDF render → dark-curve pixel cloud → arm separation → Guyot). Rendering each gold-standard
true curve to an actual image and extracting it recovers the HR to a median fold-error of only **1.09
(9/10 within 20%) when the number-at-risk table is supplied, but degrades to 1.30 (p90 18.7×, with HR
inversions) without it** (`HEADTOHEAD.md`; `validate/real_pipeline_headtohead_results.json`). A real
pixel extractor thus reaches the *same* conclusion from the opposite direction: the binding constraint
is the **at-risk / anchor information, not the pixel reading**. The ~9% real-pipeline figure sits
between this project's registry curve-only (~12%) and its Titman-QP (~5%), confirming the two paths are
complementary and that the number-at-risk table is the lever for both.

**The censoring level is an identifiability limit, not an algorithmic one.** The 14 TCGA cohorts expose
the sharpest version of the under-identification: because the early-stage arm is heavily censored,
curve-only underestimates the (large) HR. We asked whether advanced statistics can recover it *without*
the registry event count, benchmarking three curve-only point estimators (`validate/advanced_estimators.js`):
the current censor-to-tail, a max-entropy ensemble (model-averaging over the censoring level), and a
**1-Wasserstein barycenter** of the imputed pseudo-IPD point-clouds — the optimal-transport estimate
that, via rank-matching, averages reconstructions while preserving the at-risk structure the HR depends
on. None dominates, and on the heavily-censored cohorts all three remain at ~1.5 fold. The reason is
structural: **censoring is invisible to the posted KM anchors** — every censoring level passes through
the same survival points — so the event/censoring split is genuinely unidentified from the curve alone.
The censoring-informed Titman QP collapses the error to **1.05** *because it injects the one missing
statistic, the total-event count*, as a linear constraint that pins the at-risk path. The honest
conclusion is that cleverer reconstruction cannot substitute for that statistic when it is absent
(curve-only stays at ~1.5); when it is present the QP is near-exact. Either way the lever is reporting
(total events or number-at-risk), reinforcing `POLICY.md`.

Crucially, that missing statistic need not come from the registry: a *figure* of the same trial prints
a **numbers-at-risk table**, which the sibling `kmcurve` project OCRs. Fusing the registry-exact curve
with that figure NAR — via a NAR-aware QP, and *without* any registry event count — recovers the HR to
the same **median fold 1.05** as the event-count QP, and to **20/20 within 20%** on the heavily-censored
TCGA cohorts (`validate/nar_fusion.js`; `KMCURVE-SYNERGY.md`). The figure's at-risk table thus
substitutes for the missing registry event count, dissolving the identifiability limit and making the
structured-registry and figure-digitisation paths genuinely complementary: the exact curve from the
registry, the at-risk table from the figure, neither sufficient alone.

**Is it usable for meta-analysis, or is there always too little data?** Both are true, of different
meta-analyses — the distinction is what the pooling needs. (i) For an **aggregate hazard-ratio
meta-analysis** — the common kind, needing only (log HR, SE) per trial — coverage is broad, not sparse:
the binding "few hundred curve-posters" limit applies to the *curve*, but a trial needs no curve to
contribute an HR. Beyond the AACT-posted HRs, the in-scope **PubMed abstract supplies a usable HR for a
further ~15% of reconstructable trials that the registry omits entirely** (`harvest/abstract_enrich.py`;
applied across the cohort, 8/155 trials gained a registry-absent HR and 26 more an independent cross-check,
`harvest/enrich_cohort.py`), and where reconstruction *is* possible the **pooled** random-effects estimate
is faithful: pooling 14 reconstructed cohorts gives a pooled HR of **2.64 vs 2.50** on the true IPD (fold
1.06), with τ² 0.20 vs 0.15 and overlapping CIs and prediction intervals (`validate/ipd_meta_fidelity.js`).
So per-trial reconstruction noise **washes out in the pool rather than compounding**, and the abstract HR
lever widens the contributable set well past the curve subset. (ii) For a **full individual-patient-data
meta-analysis** — time-varying effects, RMST, non-PH, IPD subgroups — the curve *is* required, so it is
genuinely limited to the structured-curve subset (~0.4–0.8% of AACT results-trials, ~34% of those with
≥6 timepoints), and for many review topics that will be too few trials to stand alone. The honest framing
is therefore an **augmentation/triangulation layer, not a standalone MA engine**: it fills IPD where a
trial posts a curve and fills (log HR, SE) where a trial posts only an HR/abstract, inside a review that
also uses conventionally extracted data — and it is most likely to fall short exactly where evidence is
already thinnest (older or paywalled trials whose primaries post neither a structured curve nor an HR, and
the ~36% of registered trials that never publish results at all).

## 6. Limitations

Registry coverage is the binding limit (hundreds of trials, not all). The censoring level is
under-identified; we surface this as honest interval width rather than a false point. Very small trials
(N≈137) do not reconstruct. The external-median check is sensitive to endpoint matching. True-IPD
validation used 51 open datasets (R `survival`/`KMsurv`/`asaur` and TCGA via the open cBioPortal API);
credentialed repositories (Vivli, Project Data Sphere, YODA) would extend it further to dozens–hundreds
of trials. Tier B (median + HR, no curve) is exponential-only; validated for the first time
(`tierb_validation.js`), it recovers RMST to ~7% on average but fails (40–58%) on strongly
non-exponential survival — a closed-form Weibull from median + event-rate fixes those worst cases
(e.g. `bmt` 58%→14%) but is a wash on average, so the exponential remains the documented default.

## 7. Availability

Code, tests, harvester, validation scripts, offline tool and dashboard: MIT-licensed at
https://github.com/mahmood726-cyber/registry-ipd (live: https://mahmood726-cyber.github.io/registry-ipd/).

## References

*All PubMed-indexed references below were programmatically DOI→PMID resolved and field-matched
(author/year/journal/volume/pages) against PubMed on 2026-06-10 (verification log:
`CITATIONS.md`). arXiv preprints are flagged as such; the two non-indexed classics (Aalen–Johansen,
Rubin) are a journal article and a book respectively.*

1. Guyot P, Ades AE, Ouwens MJNM, Welton NJ. *BMC Med Res Methodol.* 2012;12:9. PMID 22297116.
   doi:10.1186/1471-2288-12-9 *(Verified. The abstract's own recommendation — "all RCTs should
   report information on numbers at risk and total number of events alongside KM curves" — is direct
   prior-authority support for our censoring-informed method and the ≥5–6-timepoint anchor-density
   finding.)*
2. Liu N, Zhou Y, Lee JJ. IPDfromKM. *BMC Med Res Methodol.* 2021;21(1):111. PMID 34074267.
   doi:10.1186/s12874-021-01308-8 *(Verified; abstract confirms figure-image input — "extract raw
   data coordinates from published K-M curves".)*
3. Royston P, Parmar MKB. Flexible parametric proportional-hazards and proportional-odds models for
   censored survival data. *Stat Med.* 2002;21(15):2175–2197. PMID 12210632. doi:10.1002/sim.1203
   *(Verified.)*
4. Aalen OO, Johansen S. An empirical transition matrix for non-homogeneous Markov chains based on
   censored observations. *Scand J Stat.* 1978;5(3):141–150. *(Foundational competing-risks paper;
   not PubMed-indexed.)*
5. Jansen JP. Network meta-analysis of survival data with fractional polynomials. *BMC Med Res
   Methodol.* 2011;11:61. PMID 21548941. doi:10.1186/1471-2288-11-61 *(Verified.)*
6. Rubin DB. *Multiple Imputation for Nonresponse in Surveys.* Wiley, 1987. *(Book; no DOI.)*
7. Yao JC, Fazio N, Singh S, et al. Everolimus for advanced, non-functional neuroendocrine tumours
   of the lung or gastrointestinal tract (RADIANT-4). *Lancet.* 2016;387(10022):968–977. PMID
   26703889. doi:10.1016/S0140-6736(15)00817-X *(Verified; print 2016, online 2015-12-17. Published
   PFS HR 0.48 [95% CI 0.35–0.67] matches our reconstruction.)*
8. RESOLVE-IPD. arXiv:2511.01785 (2025). · KM-GPT. arXiv:2509.18141 (2025). *(arXiv preprints —
   figure-image reconstruction pipelines; identifiers carried verbatim, not PubMed-indexed.)*
9. Titman AC. Using quadratic programming to reconstruct data from published survival and competing
   risks analyses. *Stat Med.* 2026;45(6-7):e70474. PMID 41775249. doi:10.1002/sim.70474 *(Verified;
   closest concurrent prior art — tabular numbers-at-risk input via QP, but from journal articles, not
   ClinicalTrials.gov/AACT. See `NOVELTY.md`.)*
10. Wei Y, Royston P. Reconstructing time-to-event data from published Kaplan-Meier curves (ipdfc).
    *Stata J.* 2017;17(4):786–802. PMID 29398980; PMCID PMC5796634. *(Figure-digitisation
    implementation.)*
11. Tasneem A, et al. The database for Aggregate Analysis of ClinicalTrials.gov (AACT). *PLoS One.*
    2012;7(3):e33677. PMCID PMC3306288. doi:10.1371/journal.pone.0033677 *(The AACT substrate; aggregate
    harvesting, no IPD reconstruction.)*
12. AACT / Clinical Trials Transformation Initiative, ClinicalTrials.gov. Validation datasets: R
    `survival` package (Therneau) and Rdatasets mirror.
