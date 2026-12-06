\name{simpleSlope}
\alias{simpleSlope}
\alias{simpleSlope.default}
\alias{print.simpleSlope}
\title{
Simple slopes analysis for Moderated regression}
\description{
Simple slope analysis according to Cohen, Cohen, West, & Aiken (2003); Bauer & Curran, (2005); and Dawson and Richter (2006) approaches. 
}
\usage{
simpleSlope(object, pred, mod1, mod2, coded, ...)
\method{simpleSlope}{default}(object, pred, mod1, mod2="none",coded = "none", ...)

}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{object}{
A fitted \code{lmres} model or a univariate \code{lm} model with the required interactions.
}
  \item{pred}{
the exact name of the predictor variable, supplied as a single string.
}
\item{mod1}{
the exact name of the first moderator variable, supplied as a single string.
}
 \item{mod2}{
the exact name of the second moderator variable, supplied as a single string.
The default \code{"none"} requests a two-way interaction analysis.
}
 \item{coded}{
A character vector of exact, case-sensitive main-effect names. For a coded
factor contrast, use the fitted column name (for example, \code{"groupC1"}).
Listed predictors or moderators are probed at their observed minimum and
maximum. Other main effects in the same model can be included in a list
reused across probes. Unknown names cause an error. The default
\code{"none"} requests the usual mean plus or minus one standard deviation.
}
  \item{\dots}{
Reserved for additional arguments to methods.
}
}
\details{
	Simple slope analysis for moderated regression. If two way interaction is analyzed, the function computes simple slope analysis and region of significance( Bauer & Curran, 2005). 
	If three way interaction is analyzed, the function compute simple slope analysis and difference slope test (Dawson and Richter, 2006).

The predictor and moderators must refer to distinct main effects in the fitted
model. Names are matched exactly and case-sensitively, without partial matching
or regular expressions. The required two-way interaction, or all three two-way
interactions and the three-way interaction, must be present. The order of the
variables within an interaction does not affect matching. Missing variables
or required interactions produce an error identifying the requested name or
term. New fits identify interactions from the formula terms and their design
columns. Predictor names can themselves contain punctuation, including
\code{.XX.} or a literal colon.

Both two-way and three-way analyses support models fitted without an
intercept. Predicted points use the intercept specified by the model and
set the other, unprobed predictor columns to zero on the fitted scale.
For residual-centered interactions, slopes, predicted points and their
tests use the equivalent model in the original interaction columns, on the
mean-centered scale if requested. Tests use the fitted model's residual
degrees of freedom. If linear dependencies prevent estimation of the
requested conditional regression surface, probing reports an error.

When \code{lmres()} was fitted with weights, continuous predictor and
moderator levels are the fitted sample's weighted mean plus or minus one
weighted sample standard deviation (see \code{\link{lmres}}). Coded
variables use the observed minimum and maximum among positive-weight
cases. Slope tests and significance bounds use the covariance matrix
and residual degrees of freedom of the weighted fit.

For slope difference tests with one moderator held at its low value (cases c
and d in Dawson and Richter, 2006), the covariance terms follow the general
standard-error derivation in the Appendix, p. 926: \eqn{+2 W_L s_{47}} and
\eqn{+2 Z_L s_{57}}. These correct the inconsistent minus signs in the
test-statistic column of Table 2, p. 920. Here \eqn{W_L} and \eqn{Z_L} are the
actual low moderator values, including their signs.

Two-sided t-test p-values are computed directly from the upper tail of the
t distribution to preserve the precision of small probabilities. Ordinary
and Bonferroni p-values are retained without rounding in the returned object
and its summary.

For two-way interactions, the Johnson-Neyman bounds use the critical value
\code{qt(0.975, Df)}, with the same degrees of freedom as the simple slope
tests, rather than the fixed large-sample approximation 1.96. At finite
boundaries, the two-sided test of the conditional slope has p-value 0.05.
The bounds are expressed on the moderator scale used in the fitted model,
which is the centered scale when the moderator was mean-centered.

When a clearly negative discriminant confirms that no real Johnson-Neyman
bounds exist and the quadratic coefficient is positive, \code{conf95} contains
two \code{NA_real_} values and \code{jn_status} is \code{"no_real_roots"}.
The conditional slope is then not significant at the 0.05 level for any
moderator value under the test used. Negative discriminants too close to zero
relative to floating-point precision, or with an incompatible quadratic
coefficient, instead yield \code{jn_status = "unavailable"} and two \code{NA}
limits; no significance conclusion is drawn. Nonnegative discriminants retain
the existing calculation. Slopes and their tests remain available in either case.
}
\value{
simpleSlope returns an object of class "simpleSlope". 
 
An object of class "simpleSlope" is a list containing at least the following components:

\item{nomY}{the name of dependent variable}
\item{orde}{it's 2 for two way interaction, it's 3 for three way interaction }
\item{points}{ Estimated points of dependent variable as a function of levels of moderators and predictor}
\item{simple_slope}{a matrix summarizing simple slopes results}
\item{delta_slope}{(only for three way interaction)a matrix summarizing difference slope tests } 
\item{Df}{degree of freedom} 
\item{conf95}{(only for two-way interactions) the lower and upper moderator
values delimiting the Johnson-Neyman region of significance at the 0.05 level,
or two \code{NA} values in the cases described above.}
\item{jn_status}{Optional, for two-way interactions with a negative discriminant:
\code{"no_real_roots"} for confirmed absence of real bounds, or
\code{"unavailable"} when the bounds cannot be classified reliably.
This component is absent for the usual real-bound calculation.}


}
\references{
-Bauer, D. J., & Curran, P. J. (2005). Probing Interactions in Fixed and Multilevel Regression: Inferential and Graphical Techniques. Multivariate Behavioral Research, 40(3), 373-400.
-Cohen, J., Cohen, P.,West, S. G.,& Aiken, L. S. (2003). Applied multiple regression/correlation analyses
for the behavioral sciences (3rd ed.). Mahwah, NJ: Lawerence Erlbaum Associates, Inc.
- Dawson, J. F., and Richter, A. W. (2006) Probing Three-Way Interactions in Moderated Multiple Regression: Development and Application of a Slope Difference Test. Journal of Applied Psychology, 91(4), 917-926. \doi{10.1037/0021-9010.91.4.917}
}
\author{
Alberto Mirisola and Luciano Seta 
}


%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{
\dQuote{summary.simpleSlope}
}
\examples{
	
	## simple slope for three way interaction
	
	library(car)
	data(Highway1)
	model3<-lmres(rate~len*trks*sigs1, centered=c("len","trks","sigs1"),data=Highway1)
    S_slopes<-simpleSlope(model3,pred="len",mod1="trks", mod2="sigs1")


## The function is currently defined as
function (object, pred, mod1, mod2, coded, ...) 
UseMethod("simpleSlope")
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
