\name{PlotSlope}
\alias{PlotSlope}
\title{
Simple slopes plot }
\description{
Simple slope plot for two and three way interactions. 
}
\usage{
PlotSlope(object, namemod = "default", namex = "default",
namey = "default", limitx = "default", limity = "default")
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{object}{
an object of class "simpleSlope". 
}
  \item{namemod}{
A character vector of legend labels, one for each row of
\code{object$simple_slope}, in row order. The default \code{"default"}
uses the labels from \code{\link{simpleSlope}}.
}
\item{namex}{
name of the predictor. If "default" is used, the predictor name  in the dataframe is printed.
}
 \item{namey}{
name of the dependent variable. If "default" is used, the dataframe name is printed.
}
 \item{limitx}{
a numeric vector of length two giving the lower and upper limits of the x axis,
independently of \code{namex}. The default uses automatic limits.
}
\item{limity}{
a numeric vector of length two giving the lower and upper limits of the y axis,
independently of \code{namey}. The default uses automatic limits.
}
}
\details{
Choose the moderator levels in \code{\link{simpleSlope}} using \code{mod1_sd}
and, for three-way interactions, \code{mod2_sd}. Each row of the resulting
\code{Points} matrix supplies the two endpoints of a line segment. The plot
therefore shows one line per moderator level for a two-way interaction and
one per combination of levels for a three-way interaction. The defaults give
two and four lines, respectively. More than six lines are distinguished by
colour. Weighted models use the same weighted levels as the slope tests.
}
\value{
PlotSlope returns an object of class "ggplot". 
 

}

\author{
Alberto Mirisola and Luciano Seta 
}



\examples{
## Five lines at the mean and at one and two SDs on either side
model2 <- lmres(mpg ~ wt * hp, data = mtcars)
five <- simpleSlope(model2, pred = "wt", mod1 = "hp",
                    mod1_sd = c(-2, -1, 0, 1, 2))
PlotSlope(five)
	
	## Default plot for three way interaction
	
	library(car)
	data(Highway1)
	model3<-lmres(rate~len*trks*sigs1, centered=c("len","trks","sigs1"),data=Highway1)
	S_slopes<-simpleSlope(model3,pred="len",mod1="trks", mod2="sigs1")
	Plot<-PlotSlope(S_slopes)
	
	## Personalized plot for three way interaction
	
	library(car)
	data(Highway1)
	model3<-lmres(rate~len*trks*sigs1, centered=c("len","trks","sigs1"),data=Highway1)
	S_slopes<-simpleSlope(model3,pred="len",mod1="trks", mod2="sigs1")
	Plot<-PlotSlope(S_slopes, namemod=c("Low truck volume (-1SD),
	Low number of signals per mile (-1 SD)","Low truck volume (-1SD),
	High number of signals per mile (+1 SD)","High truck volume (+1SD),
	Low number of signals per mile (-1 SD)","High truck volume (+1SD), 
	High number of signals per mile (+1 SD)"),
	namex="length of the Highway1\n segment in miles",
	namey="1973 accident rate \n per million vehicle miles",
	limitx=c(-9,9), limity=c(-2,9))


## Set axis limits while keeping the default axis labels
PlotSlope(S_slopes, limitx = c(-9, 9), limity = c(-2, 9))
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
