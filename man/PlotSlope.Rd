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
	a character verctor of the moderator points. If "default" is used, default setting is printed.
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
Each simple slope is represented by one line segment and a point at each
endpoint: two slopes for a two-way interaction and four slopes for a three-way
interaction.
The endpoints are the predictions returned by \code{simpleSlope()},
including for models fitted without an intercept or with residual centering.
For weighted models the endpoints use the weighted probe levels described
in \code{\link{simpleSlope}}.
}
\value{
PlotSlope returns an object of class "ggplot". 
 

}

\author{
Alberto Mirisola and Luciano Seta 
}



\examples{
	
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
