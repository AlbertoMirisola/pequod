\name{summary.lmres}
\alias{summary.lmres}
\alias{print.summary.lmres}

\title{
summary  for lmres object
}
\description{
return simple and nested summaries
}
\usage{
\method{summary}{lmres}(object, type = "default", ...)

}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{object}{a lmres object
}
  \item{type}{
"default" generate a lm output, "nested" generate a hierarchical regression output
}
 \item{\dots}{
Reserved for additional arguments to methods.
}
}

\value{
The default summary inherits from \code{summary.lm}. It includes the
moderation coefficient table with standardized coefficients, plus the
usual linear-model statistics such as \code{sigma} and \code{r.squared}.
Both default and nested summaries include a \code{centering} component
and print the selected centering methods.

P-values are computed at full precision and formatted when printed.
Coefficient p-values, and overall-model p-values in nested summaries, are
retained at full precision in the returned summary. Overall-model p-values
are computed from unrounded F statistics.

For weighted fits the coefficient table, model statistics and comparisons
use weighted least squares. The residual summary describes raw residuals
among cases with positive weight. Its mean is weighted; its quantiles
describe those observed cases.

For a model without an intercept, \code{R_squared} uses zero as the
reference for the response, as in \code{summary.lm()}. The nested summary
uses this definition at every stage, including for changes in R-squared.
The conventional VIF and tolerance table is omitted for these models
(\code{collinearity} is \code{NULL}). It is also omitted when there
are fewer than two terms or the design is rank deficient. Multi-column factor terms
are described by generalized variance inflation factors (GVIFs).

}

\author{
Alberto Mirisola and Luciano Seta 
}

%% ~Make other sections like Warning with \section{Warning }{....} ~


\examples{

library(car)
data(Ginzberg)
model1<-lmres(adjdep~adjsimp*adjfatal, centered=c("adjsimp", "adjfatal"),
data=Ginzberg)

summary(model1)
summary(model1, type="nested")

}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
