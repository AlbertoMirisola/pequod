# pequod 0.0.5.9000

## Model interface

- `lmres()` returns a subclass of `lm` with native formula terms. Use
  `coef(fit)`, `vcov(fit)`, and `model.matrix(fit)` directly in the fitted
  parameterization. A formula such as `y ~ x * z` yields the label `x:z`
  for ordinary, mean-centered, and residual-centered fits.
- The printed model and its summaries identify the selected centering.
  `centering(fit)` reports the variables, subtracted means, and residual
  centering flag. Predictions and design matrices on new observations reuse
  the training transformations. Pass predictors in their original units.
- `simpleSlope()` accepts ordinary linear models as well as fitted `lmres`
  objects and their probed interactions. Refit historical saved models to
  use native labels or predict on new data. Update coefficient lookups in
  scripts that used the historical `.XX.` labels.
- Optional methods for `broom::tidy()` and `broom::glance()` report the fitted
  estimates and model statistics. `emmeans::emmeans()` and `emmeans::emtrends()`
  evaluate their reference grids in the original predictor units.
- Choose continuous moderator levels in `simpleSlope()` with `mod1_sd` and
  `mod2_sd`, both defaulting to `c(-1, 1)`. A two-way interaction accepts
  one or more levels. A three-way interaction accepts one or two per
  moderator and compares all pairs of resulting slopes using the Dawson
  and Richter tests. The summary and `PlotSlope()` use these same levels.
  The `moderator_levels` matrix gives their values on the fitted scale.

## Bug fixes

- `simpleSlope()` now reports unknown names in `coded`. Earlier versions
  silently used the mean plus or minus one standard deviation when a name
  was misspelled, which could give slopes and plot lines at unintended values.
- `lmres()` now honors `na.action` and uses the same default as `lm()`
  when it is omitted. Earlier versions always omitted incomplete cases.
  All stages use the rows retained for the full model. With `na.exclude`,
  residuals, fitted values and training predictions have one entry per
  selected observation, including placeholders for excluded cases.
- The default `lmres()` method reports unsupported arguments before fitting.
  Earlier versions silently ignored extra arguments such as `offset =` or
  the misspelling `centred =`. Review affected calls and refit the model
  with the intended specification.
- Honor `weights` in `lmres()`. Previously the argument was silently
  ignored, so refit saved analyses that requested weights. The hierarchy
  and residual centering use weighted least squares. Predictor centering,
  standardized coefficients and continuous simple-slope levels use weighted
  means and sample standard deviations. Simple-slope tests and plots follow
  the weighted model. Subsetting preserves row-to-weight alignment.
- Respect `0 +` and `- 1` in `lmres()` throughout the hierarchy. Earlier
  versions could discard the first predictor and add an intercept, so refit
  saved analyses that requested a model without one. Standardized coefficients
  now include every fitted predictor. Summaries identify uncentered R-squared
  and omit the conventional VIF table for models without an intercept.
- Use the model's intercept convention for residual centering. For two-way
  and three-way interactions, `simpleSlope()` now uses the equivalent model
  in the original interaction columns for conditional effects and their
  uncertainty. This also corrects the predictions drawn by `PlotSlope()`
  for residual-centered fits with an intercept.
- Report an error for a formula containing `offset()`. Previously the
  hierarchical fits could silently drop that term.
- Fix the help examples for `summary.lmres()` so both the default and nested
  summaries run with `example("summary.lmres", package = "pequod")`.
- Honor `subset` in `lmres()` instead of silently ignoring it. Select rows
  before mean centering, residual centering, and all model fits, giving the
  same results as manually filtering `data` first. Evaluate selectors in
  `data` and then the formula environment; character formulas use the calling
  environment. Omitted or `NULL` subsets retain all rows; empty selections
  produce a clear error. Existing missing-value handling is unchanged.
- Handle negative Johnson-Neyman discriminants without generating square-root
  warnings. Confirmed absence of real bounds is represented by two `NA` limits
  and `jn_status = "no_real_roots"`; the summary explains that there is no
  significant region at the 0.05 level. Numerically uncertain cases receive
  `jn_status = "unavailable"` without a significance conclusion. Existing real
  bounds, simple slope tests, and three-way results are unchanged.
- Use `qt(0.975, Df)` instead of the fixed large-sample value 1.96 for the
  two-way Johnson-Neyman region of significance in `simpleSlope()`. The bounds
  now use the same t reference distribution as the simple slope tests and
  may change, especially with few residual degrees of freedom. Slopes,
  standard errors, test statistics, p-values, and three-way results are unchanged.
- Match `pred`, `mod1`, and `mod2` in `simpleSlope()` by exact main-effect
  names, and identify interactions by their exact components regardless of
  order. Similar names such as `x`, `x.extra`, and `xXextra` no longer cause
  ambiguous matches or silently select a different variable. Read `.XX.`
  literally and report clear errors for invalid names, repeated roles, or
  missing required terms. Statistical formulas are unchanged.
- Preserve p-value precision throughout `simpleSlope()` and its summaries.
  Compute two-sided t-test probabilities directly from the upper tail and
  retain ordinary and Bonferroni p-values without rounding in the summary
  objects. Format both probability columns of slope difference tables only
  when printing, avoiding premature zeros. Slopes, standard errors, t
  statistics, degrees of freedom, and rounding of other summary fields
  are unchanged.
- Draw each simple slope once in two-way `PlotSlope()` plots. Previously,
  duplicated plot data caused each segment and endpoint to be drawn twice.
  Statistical estimates and three-way plots are unchanged.
- Apply `limitx` and `limity` in `PlotSlope()` independently of `namex` and
  `namey`, for both two-way and three-way interactions. Explicit limits now
  also work with the default axis labels; automatic limits remain the default.
- Correct two covariance signs in the three-way slope difference tests in
  `simpleSlope()`, following Dawson and Richter (2006), Appendix, p. 926.
  The affected comparisons hold one moderator at its low value (cases c and d
  in the paper). Their t statistics and ordinary/Bonferroni p-values may change.
  The previous signs matched the inconsistent test-statistic column of Table 2;
  the corrected signs agree with the standard-error column and the Appendix.
- Match variable names in `centered` exactly, so that requests such as `"x"`
  cannot select a different column such as `"x2"` or `"x.extra"`. Unknown
  names now produce an error listing the missing variables. The mean-centering
  calculation is unchanged, and name selection no longer changes the global
  warning option.
- Preserve full-precision coefficient and overall-model p-values in
  `summary.lmres()`, including nested summaries. Compute overall-model
  p-values from unrounded F statistics, and format p-values only when printing
  so that small values are not prematurely rounded to zero. Model fitting and
  the rounding of other summary columns are unchanged.

## Development setup

- Start the development series at version 0.0.5.9000 on `develop`.
- Preserve the stable 0.0-5 version at the `v0.0-5` tag and GitHub release.
- Document separate installation paths for stable, development, and historical
  versions, and the maintainer's approval process for releases.
- Remove generated metadata from the historical source distribution and add
  the GitHub project and issue URLs.
- No changes to statistical functions or their help pages in this setup.
