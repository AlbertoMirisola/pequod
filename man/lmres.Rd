\name{lmres}
\alias{lmres}
\alias{lmres.default}
\alias{print.lmres}
\title{
Moderated linear regression with optional centering}
\description{
Fit moderated linear regression with both residual centering and mean centering methods. 
}
\usage{
lmres(formula, data, residual_centering, centered, subset = NULL,
    weights = NULL, na.action, ...)
\method{lmres}{default}(formula, data, residual_centering=FALSE,
    centered = "none", subset = NULL, weights = NULL, na.action, ...)

}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{formula}{
An object of class "formula", or a character string that can be converted to
one: a symbolic description of the model to be fitted.
}
  \item{data}{
a data frame
}
\item{centered}{
A character vector of exact column names in \code{data} identifying the
variables to mean-center. Names are matched literally, not by partial
matches or regular expressions. An error is raised if a requested name is
absent from \code{data}. The default \code{"none"} disables mean centering.
}
 \item{residual_centering}{
A logical value. Set \code{TRUE} to residualize interaction columns.
}
  \item{subset}{
An optional vector selecting observations, such as a logical condition or
numeric row indices. It is evaluated first in \code{data}, then in the
environment of \code{formula} (the calling environment for a character
formula). Selection occurs before mean centering, residual centering, and
model fitting. Omitted or \code{NULL} uses all rows. A selection containing
no rows raises an error.
}
  \item{weights}{
An optional numeric vector with one weight per row of the original
\code{data}. A column name or expression is evaluated in \code{data}
and then in the formula environment, before applying \code{subset}.
\code{NULL} gives ordinary least squares. Nonmissing weights must be
finite and nonnegative in the selected sample, with at least one
positive weight among complete cases.
}
  \item{na.action}{
How to handle missing values in the model variables or weights after
subsetting. Accepts the same policy as \code{\link[stats]{lm}}, for example
\code{na.omit}, \code{na.exclude}, or \code{na.fail}. When omitted, the
model frame uses R's usual default (normally \code{getOption("na.action")}).
With \code{na.omit}, extractors return results for the retained rows.
With \code{na.exclude}, \code{residuals(fit)}, \code{fitted(fit)}, and
\code{predict(fit)} restore \code{NA} at excluded positions within the
subset. With \code{na.fail}, an incomplete model row raises an error.
Explicit \code{NULL} or \code{na.pass} passes missing values through to
the fit, which requires usable values for estimation.
}
  \item{\dots}{
Additional arguments for other methods. The default method raises an error
for every argument passed through \code{...}, including \code{offset =}.
The error lists the names supplied and identifies unnamed extras by position.
}
}
\details{
An intercept is included by default. Write \code{y ~ 0 + x * z} or
\code{y ~ x * z - 1} to omit it from every stage of the hierarchy.
Mean centering is optional. When fitting through the origin, subtracting
predictor means moves the origin and can change fitted values.

With residual centering, each interaction column is regressed on its
available lower-order components using the same intercept convention as
the requested model. Its residuals replace the original interaction column.
For example, the residuals for \code{x:z} in \code{y ~ 0 + x * z} come
from \code{lm(I(x * z) ~ 0 + x + z)}. These residuals are orthogonal
to the included components, but need not have mean zero. Each stage spans
the same model as its counterpart using the original interaction columns.

For each fitted predictor column, the standardized coefficient is
\eqn{b_j\,s_j/s_y}{b[j] * sd(column[j]) / sd(y)}. Here \eqn{s_j} is
the sample standard deviation of that stage's column, including when it
contains residuals. The reported intercept, when present, has no standardized
coefficient.

Refit analyses saved with earlier package versions if the formula omitted
the intercept, as the fitted models could have lost a predictor and acquired
an intercept. Formulas containing \code{offset()} are unsupported.

When \code{subset} is supplied, the result is equivalent to passing the
selected rows of \code{data} to \code{lmres()}. Each mean uses the available
values of its variable within those rows. The full model's \code{na.action}
then determines the sample shared by all stages and residual-centering
regressions. Predictions on \code{newdata} use the row order and missing
values of those new observations.

With \code{na.exclude}, prediction intervals for the training observations
are calculated on the fitted rows, then aligned with the selected sample.
Numeric prediction weights or variances supplied to \code{predict()} may
follow either the order of the fitted rows or the full subset.

When \code{weights} is supplied, all stages minimize the weighted sum of
squared residuals as in \code{stats::lm()}. The same weights are used
when residualizing interaction columns. Missing weights follow \code{na.action}.
A zero weight contributes neither to estimation nor to descriptive moments.
For mean centering, each requested column uses its own nonmissing values
in the selected sample, before incomplete model rows are omitted. Beta
coefficients and simple-slope levels use the fitted sample.

For normalized positive weights \eqn{p_i = w_i / \sum_j w_j}, the weighted
sample variance is \eqn{\sum_i p_i (x_i - \bar{x}_w)^2 / (1 - \sum_i p_i^2)}.
This is the convention used by \code{stats::cov.wt(method = "unbiased")}.
Uniform positive weights give the usual sample standard deviation.
Model-based standard errors and residual degrees of freedom follow
\code{stats::lm()} for precision weights.
}
\value{
The result inherits from both \code{"lmres"} and \code{"lm"}. The final
model can be passed directly to \code{coef()}, \code{vcov()},
\code{model.matrix()}, \code{predict()}, and \code{confint()}.
The first three describe the same fitted parameterization. For example,
\code{x * z} expands to main effects and an interaction named \code{x:z}.
With residual centering, the \code{x:z} column contains the residualized
product. For its contribution to a conditional slope, use \code{simpleSlope()}.

Supply new predictor values in their original units to
\code{predict(fit, newdata)} or \code{model.matrix(fit, data = newdata)}.
Both reuse the training means, contrasts, and residual projections.
\code{centering(fit)} reports the centering choices and subtracted means.
Refit historical saved models to obtain native term names and predictions
on new data. In scripts accessing coefficients by name, replace historical
labels such as \code{x.XX.z} with the corresponding name in \code{names(coef(fit))}.
 
An object of class "lmres" is a list containing at least the following components:

\item{regr.order}{the numeric order of the fitted linear model}
\item{formula.StepI}{the formula of the first order regression}
\item{formula.StepII}{(only where relevant) the formula of the second order regression}
\item{formula.Stepfin}{the formula of the x (max(x)=3) order regression}
\item{beta.StepI}{a named vector of standardized coefficients for the first order regression} 
\item{beta.StepII}{(only where relevant) a named vector of standardized coefficients for the second order regression} 
\item{beta.Stepfin}{a named vector of standardized coefficients for the x (max(x)=3)  order regression}
\item{StepI}{a lm object for the first order regression }
\item{StepII}{(only where relevant) a lm object for the second order regression }
\item{Stepfin}{a lm object for the x (max(x)=3)  order regression}
\item{F_change}{is a list containing F change statistics }

}
\references{
Little, T. D., Bovaird, J. A., & Widaman, K. F. (2006). On the Merits of Orthogonalizing Powered and Product Terms: Implications for Modeling Interactions Among Latent Variables. Structural Equation Modeling, 13(4), 497-519.

Cohen, J., Cohen, P.,West, S. G.,&Aiken, L. S. (2003). Applied multiple regression/correlation analysis for the behavioral sciences (3rd ed.). Mahwah, NJ: Lawrence Erlbaum Associates, Inc.
}
\author{
Alberto Mirisola and Luciano Seta 
}


%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{
\code{\link{centering}}, \code{\link{summary.lmres}}, \code{\link{simpleSlope}}
}
\examples{
## Fit on a centered scale, then predict at an original-scale observation
fit <- lmres(mpg ~ wt * hp, data = mtcars, centered = c("wt", "hp"),
             residual_centering = TRUE)
centering(fit)
coef(fit)["wt:hp"]
head(model.matrix(fit))
predict(fit, newdata = data.frame(wt = 3, hp = 120), interval = "confidence")

## Select manual-transmission cars before centering and fitting
model_subset <- lmres(mpg ~ wt * hp, data = mtcars, subset = am == 1,
                      centered = c("wt", "hp"))
nobs(model_subset)

## Keep residuals aligned with the selected cars
cars <- mtcars
cars$hp[3] <- NA
fit_na <- lmres(mpg ~ wt * hp, data = cars, subset = cyl == 4,
                na.action = na.exclude)
cbind(hp = cars$hp[cars$cyl == 4], residual = residuals(fit_na))

## Fit a two-way interaction through the origin
through_origin <- lmres(mpg ~ 0 + wt * hp + qsec, data = mtcars,
                        residual_centering = TRUE)
summary(through_origin, type = "nested")

## Give manual-transmission cars four times the weight of the other cars
weighted <- lmres(mpg ~ wt * hp, data = mtcars,
                  weights = ifelse(am == 1, 4, 1))
coef(weighted)
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
