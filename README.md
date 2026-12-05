# pequod

> **Development version (`develop`, 0.0.5.9000).** This branch is experimental.
> For the official version, use [`main`](https://github.com/AlbertoMirisola/pequod/tree/main).
> See the [development workflow](.github/CONTRIBUTING.md) before making changes.

**Moderated regression, simple slopes analysis, and interaction plots in R.**

`pequod` is an R package for fitting and interpreting moderated linear regression
models. It supports mean centering and residual centering, with tools to probe
and visualize two-way and three-way interactions.

## Features

- Fit moderated regression models with `lmres()`, using mean centering or
  residual centering.
- Inspect model fit, regression coefficients, standardized coefficients, and
  collinearity diagnostics with `summary()`.
- Probe interactions with `simpleSlope()`: simple slopes, regions of significance
  for two-way interactions, and slope difference tests for three-way interactions.
- Visualize simple slopes with `PlotSlope()`, which returns a `ggplot2` plot.

## Installation

The default branch, `main`, contains the stable version of this moderated
regression package. Install it from this GitHub repository using the commands
below.

Install the package from GitHub using
[`devtools`](https://devtools.r-lib.org/reference/remote-reexports.html):

```r
# Install devtools once, if needed
install.packages("devtools")

# Install pequod from GitHub
devtools::install_github("AlbertoMirisola/pequod")
```

Alternatively, use
[`remotes`](https://remotes.r-lib.org/reference/install_github.html), which has
fewer dependencies:

```r
install.packages("remotes")
remotes::install_github("AlbertoMirisola/pequod")
```

Both methods install the package's required dependencies, including `ggplot2`
and `car`, if they are missing. After installation, load the package in R:

```r
library(pequod)
```

### Development version

New work takes place on the [`develop` branch](https://github.com/AlbertoMirisola/pequod/tree/develop).
It is experimental and may change before release. To try it explicitly:

```r
devtools::install_github("AlbertoMirisola/pequod", ref = "develop")
```

Use a separate R library or project environment when testing development
versions: installing another version of `pequod` in the same library replaces
the installed version.

### Historical stable version

Version `0.0-5` is preserved in the
[`v0.0-5` release](https://github.com/AlbertoMirisola/pequod/releases/tag/v0.0-5).
To install this specific version even after future releases:

```r
devtools::install_github("AlbertoMirisola/pequod", ref = "v0.0-5")
```

The development version will become official only after validation and the
maintainer's explicit approval. Published release tags will be kept unchanged.

## Quick start

This example uses `mtcars`, a dataset included with R, to examine whether the
association between vehicle weight (`wt`) and fuel economy (`mpg`) varies with
horsepower (`hp`).

```r
library(pequod)

# Fit a two-way interaction, mean-centering both predictors
model <- lmres(
  mpg ~ wt * hp,
  data = mtcars,
  centered = c("wt", "hp")
)
summary(model)

# Estimate the slope of wt at low and high levels of hp
slopes <- simpleSlope(model, pred = "wt", mod1 = "hp")
summary(slopes)

# Plot the interaction
PlotSlope(slopes)
```

For continuous moderators, the simple slopes are evaluated at one standard
deviation below and above the moderator's mean. The `centered` argument selects
the variables to mean-center before fitting the model.

### Residual centering

To fit the same interaction using residual centering, set
`residual_centering = TRUE`:

```r
model_residual <- lmres(
  mpg ~ wt * hp,
  data = mtcars,
  centered = c("wt", "hp"),
  residual_centering = TRUE
)
print(model_residual)
centering(model_residual)
coef(model_residual)["wt:hp"]
predict(model_residual, data.frame(wt = 3, hp = 120), interval = "confidence")
```

A fitted `lmres` inherits from `lm`. The usual formula `wt * hp` produces
the interaction name `wt:hp` under every centering choice. `coef()`, `vcov()`
and `model.matrix()` all use the fitted columns. With residual centering the
`wt:hp` column is the residualized product. Supply new observations in their
original units to `predict()`. It applies the means and projections from the
fit. `centering()` returns the subtracted means and the residual-centering flag.

### Three-way interactions

Add a third variable to the interaction and specify the second moderator with
`mod2` when computing simple slopes:

```r
model_three_way <- lmres(
  mpg ~ wt * hp * qsec,
  data = mtcars,
  centered = c("wt", "hp", "qsec")
)
slopes_three_way <- simpleSlope(
  model_three_way,
  pred = "wt",
  mod1 = "hp",
  mod2 = "qsec"
)
summary(slopes_three_way)
PlotSlope(slopes_three_way)
```

## Documentation and support

For function arguments and additional examples, open the help pages in R:

```r
?lmres
?simpleSlope
?PlotSlope
```

Report bugs or suggest improvements through
[GitHub Issues](https://github.com/AlbertoMirisola/pequod/issues).

## Authors and license

Developed by **Alberto Mirisola** and **Luciano Seta**.

Licensed under the **GNU General Public License, version 2 (GPL-2)**.
