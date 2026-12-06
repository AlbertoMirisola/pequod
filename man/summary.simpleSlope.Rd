\name{summary.simpleSlope}
\alias{summary.simpleSlope}
\alias{print.summary.simpleSlope}

\title{
summary  for simpleSlope object
}
\description{
Summarize conditional slopes, predicted endpoints and tests at the moderator
levels selected in \code{\link{simpleSlope}}.
}
\usage{
\method{summary}{simpleSlope}(object,...)

}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{object}{An object returned by \code{\link{simpleSlope}}.}
  \item{\dots}{Additional arguments to the summary method.}
  
}

\value{
An object of class \code{"summary.simpleSlope"}. Its \code{Points} and
\code{simple_slope} matrices use the same levels and row order as the plot.
The \code{moderator_levels} matrix contains the actual moderator values on
the fitted model scale for each row.

P-values, including both ordinary and Bonferroni p-values for slope difference
tests, are retained without rounding. Estimated endpoints, slopes, standard
errors and t statistics are rounded to four decimal places. The printed
summary formats p-values using the usual R display threshold. Significance
stars in the slope difference table refer to the Bonferroni-adjusted p-values.

For three-way interactions, \code{delta_slope} contains one Dawson and Richter
test per pair of distinct rows. It contains six tests for four slopes, one test
for two slopes, and zero rows for a single slope.

For two-way results carrying \code{jn_status}, the summary retains this status.
With \code{"no_real_roots"}, printing explains that there are no real
Johnson-Neyman bounds and no significant region at the 0.05 level. With
\code{"unavailable"}, printing reports that the bounds could not be determined
reliably, without a significance conclusion. The \code{conf95} matrix retains
two \code{NA} limits. Older objects without this status retain the usual display;
missing limits alone are not interpreted as evidence of nonsignificance.

}

\author{
Alberto Mirisola and Luciano Seta 
}


%% ~Make other sections like Warning with \section{Warning }{....} ~


\examples{

model <- lmres(mpg ~ wt * hp * qsec, data = mtcars)
slopes <- simpleSlope(model, pred = "wt", mod1 = "hp", mod2 = "qsec",
                      mod1_sd = c(-1, 0), mod2_sd = 0)
summary(slopes)
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
