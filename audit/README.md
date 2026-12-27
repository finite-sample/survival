# Which observations does survival score?

A patient can contribute several rows. A frequency row can represent several patients. A row number inside a stratum identifies a different record from the same number in the full table. Each operation needs to say which of those units it uses.

This is a targeted audit. The [fork baseline](https://github.com/finite-sample/survival/tree/1de4ea1399f55cfc10b6b4c39448f5ee27460d3a) and [upstream snapshot](https://github.com/therneau/survival/tree/591ae6761a2cc9252d3030fd074678cbb76ac4e2) both report 3.8-15. The [integration snapshot](https://github.com/finite-sample/survival/tree/ac94e2a568444f47030580be8815386d8519c706) combines fork PRs 13–20 for testing. These proposals are unmerged. Review 14 before 15, 16 and 17, which are based on it. The other four target the fork default branch independently.

## Issue ledger

| ID | Operation | Evidence on the baseline | Proposed change |
|---|---|---|---|
| A01 | Cox diagnostic, frequency weights | Collapsing 137 weekly veteran records to 74 frequency cells leaves the Breslow fit unchanged. The proportional hazards p-value changes from .07901 to .03026. The default time transform ignores counts. Integer weights also produce a native type error. | [13](https://github.com/finite-sample/survival/pull/13) passes weights through the transform and converts storage once. Review the interpretation for sampling weights separately. |
| A02 | Brier score, subset | The colon trial has two endpoints per patient. The mortality subset pairs 929 outcomes with the first 929 of 1,858 predictions. Under default Efron ties this changes scaled one-year error reduction from +3.71% to −4.29%. | [14](https://github.com/finite-sample/survival/pull/14) matches the fitted rows to the raw inputs. |
| A03 | Brier score, external validation | An unrelated variable named newdata changes the 60-day lung error from .04809 to .08941. Training subset expressions can also leak into validation. | [14](https://github.com/finite-sample/survival/pull/14) passes the validation frame by value and removes the training subset. |
| A04 | Brier score, shape | A single patient or one curve per stratum can return a vector that the scoring loop indexes as a matrix. | [14](https://github.com/finite-sample/survival/pull/14) checks dimensions and compares a batch to four individual curves. |
| A05 | Brier score, split follow-up | Splitting 228 lung patients from day 90 onward creates 1,558 rows. Future intervals count as extra people on day 60. | [15](https://github.com/finite-sample/survival/pull/15) scores a terminal record once per ID for common-start, fixed-covariate histories. Reject changing histories until the prediction target is specified. |
| A06 | Brier score, censoring | On eight distinct times the score moves from .103689 at 2.25 to .104439 at 2.75. Nobody enters, dies or leaves between those dates. A shift of half the minimum gap moved censoring from 2 to 2.5. | [16](https://github.com/finite-sample/survival/pull/16) orders censorings after same-time events without crossing later evaluation dates. |
| A07 | Brier score, expansion | Three requested times produce full curves at 2,182 distinct follow-up times for each of 2,982 Rotterdam patients. Exponentiating a large baseline hazard before scaling can also yield zero survival. | [17](https://github.com/finite-sample/survival/pull/17) expands only selected hazards for simple training fits. General prediction still needs work. |
| A08 | Fine–Gray weights | With two identical strata weighted 1 and 2, the first expanded pair in both receives 1 and 2/3. The second should receive 2 and 4/3. Local row indices select global weights. | [18](https://github.com/finite-sample/survival/pull/18) selects weights within strata first. |
| A09 | Fine–Gray delayed entry | Interleaving subject records changes patient 3 from two intervals weighted 1 and 4/3 to one weighted 1. First-row indices are computed after sorting and applied before sorting. | [19](https://github.com/finite-sample/survival/pull/19) uses sorted times. |
| A10 | Concordance, multiple predictors | On mgus2 two stratified scores in one formula trigger a dimension error. The equivalent fitted models work. Flattening counts loses the predictor dimension. | [20](https://github.com/finite-sample/survival/pull/20) sums corresponding rows and compares counts, concordance and two variance outputs. |

Each proposal includes a regression test under [tests](https://github.com/finite-sample/survival/tree/ac94e2a568444f47030580be8815386d8519c706/tests). For A01 the weekly example was selected after a [screen](archive/screen.R) across five outcomes and four time scales. The p-values illustrate the diagnostic only. Replication equivalence is tested with Breslow ties. The diagnostic documentation does not specify weighting for its time transform.

## Cross-language check

The Brier score is mean squared error between an event indicator and its predicted probability. Censoring means some outcomes are unknown. The first table uses dates before any relevant censoring. Both programs fit their own models using Breslow ties. The colon comparison shares the design matrix to hold factor coding fixed. The Python reference scores the original patients once. This is a check of the target quantity, not a test of Python support for split data.

| Evaluation | R baseline | Python | R with proposals |
|---|---:|---:|---:|
| Lung, one row per patient | .066317 | .066317 | .066317 |
| Same patients, split after scoring | .014543 | .066317 | .066317 |
| Held-out lung patients | .089413 | .048091 | .048091 |
| Colon, subset argument | .080207 | .074061 | .074061 |
| Colon, filtered input | .074061 | .074061 | .074061 |

[Baseline rows](baseline-patients.csv) and [patched rows](patched-patients.csv) use the same inputs. The Efron numbers in A02 are a separate R calculation. See [the direct risk-set calculations](archive/checks.R) and [their output](archive/dev.csv).

The second check compares [Kaplan–Meier estimates](https://lifelines.readthedocs.io/en/latest/fitters/univariate/KaplanMeierFitter.html), [Cox coefficients](https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.linear_model.CoxPHSurvivalAnalysis.html) and [time-specific errors](https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.metrics.brier_score.html). The first two agree. One death and one censoring occur at day 92. R weights that death using the censoring distribution just before the censoring, while scikit-survival uses the value just after. Direct sums reproduce both conventions. At day 92.75 this explains .104461 versus .104478. At 92.25 R instead reports .104428. A06 explains that additional difference. See [baseline](baseline.csv) and [patched](patched.csv). The direct and after columns use the same fitted Python probabilities and differ only in that weight. The agrees column compares R with its own convention.

## Other findings and open work

| Observation | Evidence and status |
|---|---|
| Explicit survreg predictions drop an offset | Median 197.03 versus 394.06 days. Already covered by [1](https://github.com/finite-sample/survival/pull/1). |
| Weibull interval residuals | Absolute deviance 2.8852 versus .00427 for (10,10.1]. The saturated interval likelihood and center need separate correction. [Row comparisons](archive/upstream-intervals.csv). |
| Cox risk with offsets | Requesting a standard error changes a risk from 1.2762 to .9707. The reference shifts by a common factor, preserving rankings. |
| General Cox curve underflow | In a deliberately extreme example survival at 450 is 0 versus .500832. [Known upstream issue 326](https://github.com/therneau/survival/issues/326). A07 only covers one scoring path. |
| Exponential null fit | On extreme synthetic durations the full model converges but the internal null model reaches its limit. Likelihood-ratio statistic 1193.98 versus 298.12 from group means. [Reproducer](archive/exponential.R) and [trace](archive/trace-null.R). |
| Earlier fork work | [Term uncertainty](https://github.com/finite-sample/survival/pull/2), [transition counts](https://github.com/finite-sample/survival/pull/3), [strata interactions](https://github.com/finite-sample/survival/pull/4), [contrast reuse](https://github.com/finite-sample/survival/pull/5), [multistate prediction](https://github.com/finite-sample/survival/pull/6) and [ANOVA](https://github.com/finite-sample/survival/pull/7) are separate proposals. Reconcile 5 with changes already in the upstream snapshot. |
| Earlier audit leads to recheck | Risk standard errors on the response scale, robust survival confidence limits for different curve estimators, and Peto lower limits. Earlier evidence predates this baseline. |

[Earlier R checks](archive/audit.R) and [results](archive/upstream.csv) cover the first four rows. The archive scripts diagnose particular historical behaviors and may stop after those behaviors change.

## Coverage

The previous branch work on shared plotting data, inactive code, duplicated helpers and source generation is tracked in fork PRs 8 through 12. It is outside the numerical comparisons. The current tests exercise a few named functions and data sets. They do not estimate error prevalence. The comparison uses lifelines for the Kaplan–Meier curve and scikit-survival for the Cox fit and Brier score. It does not assess a full Python equivalent of every R routine.

## Review boundaries

The cohort fix still needs unchanged, accessible training data and reliable row names. Test repeated subset indices and changed data bindings before expanding the contract. External validation currently rejects incomplete model frames. Training weights and IDs still need compatible variables in validation data. The speed change skips offsets, strata, special terms, interactions, validation and start-stop responses. Dynamic prediction needs a choice of information available at prediction time. Neither cross-language agreement nor a passing package suite establishes correctness outside the tested cases.

## Performance and design

On this Mac with R 4.6.0, a [profile](profile.R) of the original Rotterdam run attributed 71% of sampled time to summary.survfit, including means the caller never uses. An ordinary Cox model needs one baseline cumulative hazard H(t) and one fitted risk multiplier r per patient. Event probability is `-expm1(-H(t) * r)`. Selecting the requested dates first shrinks the expanded array from 6,506,724 cells to 8,946. This also avoids raising an already rounded survival probability to another power.

| Rotterdam records | Median seconds before | After | Ratio |
|---:|---:|---:|---:|
| 228 | .0215 | .0085 | 2.5× |
| 2,982 | 1.002 | .0265 | 37.8× |

[Six paired runs](times.csv) alternate execution order. Each call scores three dates with detail enabled. Both versions are loaded against the same fork baseline installation and compared to tolerance 1e−10 before timing. These are local end-to-end scoring times, excluding model fitting. Other jobs were running. Repeat on a quiet machine before treating these estimates as performance targets.

A first-principles prototype should start with one right-censored Cox model. Save the selected row indices, subject IDs, interval boundaries, stratum, weight meaning, factor coding and offsets at fit time. Give validation data its own row map. Require a declared output unit and horizon before calculating errors. Tests should permute rows, split future follow-up, expand frequency counts and compare pooled versus separate strata. Every unsupported combination needs an explicit failure.

Keep a small base R reference implementation. Compare it with risk-set sums and Python under matched assumptions. Profile before moving any new loop into ahead-of-time compiled code. The existing package already compiles C routines. An R interface with a narrow native kernel is worth testing only where a measured bottleneck remains. Require agreement on coefficients, predictions, uncertainty and error handling before benchmarking.

## Reproduce

From a checkout of this audit branch, with R, its recommended packages and a working R build toolchain, run the commands below. The replay installs the two revisions in separate temporary libraries and prints the output directory. It exits unsuccessfully on a patched discrepancy. The baseline intentionally records discrepancies.

```sh
git fetch --depth=1 https://github.com/finite-sample/survival.git master audit/integration
uv run --python 3.12 --no-project --with-requirements audit/requirements.txt sh audit/replay.sh
```

If the branch tips have changed, fetch the two full commit IDs in [replay.sh](replay.sh). For the benchmark, set `out` to the printed replay directory. Use the baseline library there and the two versions of brier.R from PRs 14 and 17.

```sh
git fetch --depth=1 https://github.com/finite-sample/survival.git fix/brier-cohort perf/brier-horizons
git show c8f957817d3098a61875ec6e20249836df1b224a:R/brier.R > "$out/before.R"
git show 55e3b90f93aea76ca6b38fb092450b8f5ebd3c53:R/brier.R > "$out/after.R"
R_LIBS="$out/baseline/lib" Rscript --vanilla audit/benchmark.R "$out/before.R" "$out/after.R"
```

For the package checks, export the fork integration snapshot to a clean directory. For the upstream variant apply the diff between the fork baseline and integration snapshot to a clean export of 591ae67. Build each with `R CMD build --no-build-vignettes survival`, then run `R CMD check --no-manual --ignore-vignettes survival_3.8-15.tar.gz`. The audit directory is excluded from the R package.

## Check results

R 4.6.0 on macOS arm64 ran 126 test scripts on the combined fork and 127 on the upstream snapshot with the identical changes. All eight new scripts ran in both. No test failed. The fork has two documentation warnings and an example comparison note in aggregate.survfit. Upstream has one saved-output difference in coxsurv4, a warning about an unused strata contrast also present before these proposals. The checks skipped manuals and vignettes. Repository indexes were unavailable during dependency checks. See [check summary](checks.txt).

For Fine–Gray, the noweb source was regenerated using [noweb](https://github.com/cran/noweb/tree/4c9b79a51609e6626333612f03688d0fab2070bd) and compared byte for byte. The concordance generator is disabled in noweb/Makefile and regeneration changes unrelated code. PR 20 applies the same targeted edit to the R function and its older source. The diagnostic in PR 13 uses the maintained R file. Its old noweb target is also disabled.
