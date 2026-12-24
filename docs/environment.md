# Tested environment and entry points

| Component | Version | Role |
|---|---|---|
| CPython | 3.12.16 | In-memory preparation and synthetic checks |
| NumPy, pandas, DuckDB | 2.5.5, 3.1.1, 2.0.1 | Direct Python requirements |
| R | 4.5.3 | Risk, resampling and model routines |
| survival, cmprsk | 3.8.12, 2.2.12 | Concordance and Fine–Gray models |
| mvtnorm | 1.4.1 | Conditional Gaussian likelihoods |
| dplyr | 1.2.1 | Panel preprocessing |
| lcmm, marqLevAlg | 2.2.2, 2.0.8 | Historical reconstruction dependencies |

Use a clean Python environment, install the direct requirements from requirements.txt using an approved package source, and use an R library with the packages listed above. Base R is sufficient for tests/example.R. The extended test uses the modelling dependencies. These versions document one working environment. They do not lock the operating system, compiled dependencies or BLAS. No command in the test suite installs software.

Follow the five commands in the README in order. Success produces the numerical demonstration and PASS messages. A nonzero exit from those commands indicates failure. The Python suite parses six SQL files and runs the ambiguity predicates on an in-memory synthetic table with external access disabled. Parsing does not validate a clinical source schema. The extended R suite exercises artificial data fits and panel transformations. It loads the trajectory search routine without fitting a latent class model.

As a separate negative check, run `python3 -I -B scripts/validate_contract.py`. The expected exit status is 2 with an explicit missing-input message. The module exposes an in-memory validator for site preparation. It never locates data on disk. The validator covers the final estimator schema and does not establish eligibility, authorisation or disclosure safety.

Load R modules into separate environments as shown in the tests. Shared worker names include run, paired and B. Use the original sorted cluster coding, row order, RNG settings and time precision when checking numerical agreement in an authorised analysis. Use disposable DuckDB schemas for the SQL definitions. Some queries replace derived tables.
