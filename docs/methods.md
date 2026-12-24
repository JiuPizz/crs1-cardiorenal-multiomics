# Computation and run order

The tests illustrate calls on synthetic frames. The following sequence describes how the supplied functions relate to the study. A clinical implementation needs separately authorised input preparation.

## 1. Source views and clocks

In a disposable DuckDB workspace bind the approved database-specific schemas. Read the numbered SQL in order for the cardiac phenotype or proxy, index stay, exclusion criteria, historical fields and longitudinal windows. Keep the original query line order. The pre-screening routines reuse specific blocks of the cohort queries. The upstream historical outcome fields alone do not define the final study endpoint.

The trajectory inputs use six 12-hour windows covering [0,72) hours. For eICU balance, collapse repeated totals at the same offset using the maximum for each direction, apply the cell-level fallback in the window SQL, then sum over offsets. Keep these totals distinct from the urine allocation used for physiological staging.

Use staging.py, checks02.py, screening.py and cohort.py on the prepared projections. Physiological staging uses (0,72] hours. At the landmark require survival, continued stay in the index ICU and no earlier qualifying KRT record. The primary population D requires both channels assessable and peak physiological stage 3. The three mutually exclusive pathways are urine output alone, creatinine alone and both. Peak status need not persist at the landmark.

The outcome is the first qualifying record in the index ICU during (72,672] hours. Death and live ICU exit compete. Retain the original priority at ties, the one-hour tolerance for classifying an ICU death and the minimum analysis interval of 0.05 hours after eligibility has been determined. In MIMIC the pre-entry procedure list contains 225436 whereas the definitive follow-up list excludes it. The historical eICU predicates before and after entry differ. Access, cessation and cancellation can generate ambiguous records.

## 2. Trajectory functions

The primary comparison retains the historical three-class labels. A worker column named r1 carries the historical label after classification concordance checks. The separately numbered 05B-R1-1 reconstruction is distinct from the unavailable original full-precision fit.

The panel functions accept six fields for a temporary stay key, window index, serum creatinine, urine output, net fluid balance and mean arterial pressure. See tests/extended.R for an artificial panel. Use preprocessing parameters learned in development when transforming an external panel. The scale for window time is its index divided by six. All-missing panels have no assignment.

For reconstruction review, panel.R contains transformation, class-order and posterior functions. search.R provides the historical multlcmm search kernel. The original search used seed 20261125, 15 starts, 30 preliminary iterations per start and up to 250 final iterations. The function expects a preprocessed development panel, a tier descriptor, outcome names, the search configuration, worker configuration and thread count. It may assign working objects to the R global environment and use a parallel cluster. Only call it inside an isolated approved analysis process. The progress hook is inert. No production orchestrator, training frame, fitted state or version-specific selection receipt is included. Re-fitting can produce different labels.

blind.py implements the four-marker scorer given a separate frozen state. single_marker.R evaluates the creatinine-only model with caller-provided preprocessing, likelihood and permutation parameters. These states are absent. Keep the endpoint fields outside any scoring interface. Establish alignment and class checks before linking outcomes.

## 3. Risks, weights and joint resampling

Load risk.R into a fresh environment before each estimator, as in tests/test_methods.R. X01 and sensitivity.R expect the following ordered columns.

| Name | Definition |
|---|---|
| cluster | Person in MIMIC, hospital in eICU |
| path | 1 urine only, 2 creatinine only, 3 both, 0 outside D on a union frame |
| r1 | 1 stable, 2 recovering, 3 worsening |
| A72_st | 0 censored, 1 qualifying record, 2 competing event |
| A72_tm | Hours since the landmark, through 600 |

Estimate cause-1 cumulative incidence with Aalen–Johansen. An independent recursion checks agreement. The risk equals the crude fraction only when no earlier censoring intervenes. Require at least 20 eligible observations, all three pathways represented and at least two observations per pathway in each contrasted class. Retain supported zero-event strata and zero-event hospitals. Track invalid draws with their reasons.

C is the worsening minus stable risk in percentage points. S averages the within-pathway differences under a common reference distribution. The primary distribution includes recovering stays. Compute T as C minus S before rounding. Repeat the within-database, stable and worsening weight calculations within each draw. Hold the pooled distribution fixed using the summed database pathway margins.

* X01 uses absolute.R. Resample the aligned union of historical H and alternative ascertainment V and apply the H membership flag within draws. The ordered outputs are observed and standardised stable risk, observed and standardised worsening risk, C, S and T. The historical analysis used 5,000 draws with offsets 6100000 for MIMIC and 6200000 for eICU plus the draw index.
* X02 uses paired.R. Append a unique temporary key i and the single-marker class one. Restrict to jointly classifiable observations in D with joint set to TRUE. Use the same draw for both assignments and recompute common weights. The final contrast is T for creatinine alone minus T for four markers. The offsets are 9100000 and 9200000, respectively. The historical analysis used 5,000 draws. Use paired_band for the outward disclosure convention.
* Use type-7 percentile limits of paired estimates. Never subtract separate confidence limits. The tests intentionally use short synthetic runs.
* The Z sensitivity replaces the 12-hour near-zero proxy with zero total allocated urine in a complete window, preserving the 24-hour low-output criterion. Recompute eligibility, weights and pathways. F and G retain the cohort while revising event recognition. R and U also revisit pre-entry screening. G and U retain mixed device and modality terms without a veto. Recent assessment uses creatinine in [48,72] and complete urine windows ending in [60,72], with an explicit unassessable category.

## 4. Prediction and capacity

The direct Fine–Gray specifications in prediction.R are dynamic predictors alone (P), plus pathway (R), plus class (Q), and plus both (T). T here labels a model. Keep development medians, feature ordering and missingness handling consistent. The development eligibility frame differs from the external dual-channel stage 3 evaluation subset. Compare competing-risk concordance, Brier score, calibration and review yield using shared hospital draws. The direct comparison used 1,000 hospital resamples. The wider overlapping comparison used 5,000. Keep the direct and wider review capacities separate.

Pass unrounded scores in 5P, 5Q, 7P, 7Q order to capacity.R. Use the rounded quarter-sample budget, independent secondary ranks at ties and the original event gap for the four cutoffs. The historical prediction worker references an undefined final AUROC fallback if its secondary concordance computation fails. This extract stops explicitly at that exceptional branch. It does not silently switch estimands. Historical sample-size and numerical anchor assertions were removed from the portable prediction interface. The original disclosure logic is retained. No clinical gain or decision threshold follows from the software tests.
