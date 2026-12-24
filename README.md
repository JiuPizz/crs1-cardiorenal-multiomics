# Stage 3 acute kidney injury criteria, renal trajectories and subsequent kidney replacement therapy records in two ICU cohorts

**Manuscript V7.8 · Analysis code v3.0-Critical-Care**

This release provides selected computational methods for the Critical Care research manuscript. The question is whether the difference in subsequent kidney replacement therapy (KRT) records between worsening and stable trajectories changes when both groups are assigned a common distribution of the criteria for acute kidney injury stage 3.

The software includes upstream SQL, staging and eligibility functions, selected trajectory and prediction routines, competing-risk estimators, paired comparisons and fully synthetic tests. An algorithm-defined record may not represent actual delivery of treatment. The standardised comparison is descriptive. It does not estimate the causal effect of altering a patient's trajectory.

## Run the synthetic example

From the root of an extracted source archive, use the [tested dependencies](docs/environment.md). Start each R command in a new process.

```sh
Rscript --vanilla tests/example.R
python3 -I -B tests/test_methods.py
Rscript --vanilla tests/test_methods.R
python3 -I -B tests/extended.py
Rscript --vanilla tests/extended.R
```

The example constructs different pathway mixtures with identical risks within each pathway. Its crude difference is 10 percentage points and its standardised difference is zero by design. These artificial values are independent of the study estimates. The other commands check the estimator identities, event definitions, implementation of both resampling designs, scoring, four synthetic Fine–Gray fits, masking and related functions. Test runs use short resampling sequences. They do not replay the clinical analysis.

## Scope and limits

* The [methods guide](docs/methods.md) gives the run order, input contracts and outcome conventions. The [results map](docs/results.md) distinguishes computation from display and indicates missing dependencies.
* Clinical reproduction requires separate access to MIMIC-IV v3.1 and eICU-CRD v2.0 and approved local preparation. See [access conditions](docs/access.md). There is no clinical-data loader or automatic data retrieval.
* The original full-precision four-marker fit was unavailable. A separate reconstruction was used for checks. Some preprocessing, search and inference functions are included. The fitted classifiers, frozen reconstruction parameters, historical labels and prediction model objects are excluded. Exact individual predictions cannot be obtained from this archive alone.
* Tables, figures, patient data, hospital-level material and confidential study work products are excluded. The tests provide implementation checks, not independent clinical validation.
* Version v3.0-Critical-Care is a standalone source tree for manuscript V7.8. The earlier v2.4-eClinicalMedicine tag and the main branch retain the historical implementation. The software version is separate from the manuscript version.

## Citation and reuse

Cite the repository owner, JiuPizz, the title above, software version v3.0-Critical-Care, the GitHub release and the exact revision used. Authorship of the manuscript is a separate matter. The [rights statement](docs/rights.md) identifies the scope of the retained upstream licence. This software is for methodological research. It has no clinical deployment approval.
