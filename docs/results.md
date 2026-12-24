# Map from manuscript outputs to methods

Files below are under src unless another directory is shown. These are functional excerpts. Historical linkage, eligibility projections and fitted states are prerequisites for clinical estimates. Software for editorial production and the original figure data are excluded.

| Output | Computation | What remains outside the release |
|---|---|---|
| Figure 1 and cohort flow | Database-specific sql queries, screening.py, cohort.py, staging.py | Exact prepared source views, historical joins and screening flow |
| Table 1 and Figure 2 | descriptive.py and six-window SQL | Matched primary frame, approved summaries and plotting |
| Table 2 and Figure 3 | risk.R, absolute.R for X01 and sensitivity.R | Original labels, aligned union frame, pooled margins and ordering |
| Table 3 and Figure 4 | prediction.R and capacity.R | Original model inputs, development states and score vectors |
| Table S1 | risk.R and observation.R | Actual pathway and class support |
| Table S2 and Figure S1 | Wider upstream classification and window SQL | Wider historical aggregate panel and rendering |
| Table S3 | screening.py, staging.py and checks02.py | Original screening views |
| Tables S4–S5 | observation.R and risk.R | Earlier 1,000-draw summaries and observation index |
| Tables S6 and S14 | Four-model comparison in prediction.R | Historical development and evaluation frames |
| Table S7 | Paired review in capacity.R | Wider sample, four frozen score vectors and gap data |
| Table S8 | Separate historical 48-hour tasks | Different prediction times, model states and evaluation pipeline |
| Table S9 | checks02.py and descriptive.py | Historical measurement coverage and baseline linkage |
| Tables S10–S11 and Figure S2 | paired_hv.R, screen06.R, risk.R and sensitivity.R | Exact timing and weight variants, union and pre-screen projections |
| Tables S12–S13 | sensitivity.py, staging.py and cohort.py | Actual recent assessments and protected first outcomes |
| Table S15 | Historical benchmark, selected metrics and capacity.R | Earlier broader comparison and original scoring pipeline |
| Table S16 and Figure S3 | screening.py, sensitivity.py and screen06.R | Re-entry projections, site qualification and blind assignment |
| Table S17 | paired.R for X02, single_marker.R, blind.py and risk.R | Common-sample assignments and both model states |
| Graphical summary | Same risk and review analyses | No additional estimator, graphics or inputs distributed |

The reconstruction utilities in panel.R and search.R support methodological review. They do not supply the earlier fit. A faithful re-analysis would require the actual approved derived data, full historical orchestration, classifier states and original environment. The current release does not claim end-to-end clinical reproduction.
