\name{centering}
\alias{centering}
\title{Inspect the centering used in a moderated regression}
\usage{centering(object)}
\arguments{
  \item{object}{A model fitted by \code{\link{lmres}}, or one of its fitted stages.}
}
\description{
Return the mean and residual centering choices saved at fit time.
}
\value{
A list with three components.
\item{mean_centered}{Character vector of column names selected for mean centering.
An empty vector indicates that no means were subtracted.}
\item{means}{Named numeric vector of the means subtracted from those columns,
using the training subset and weights.}
\item{residual_centering}{Logical value identifying whether residual centering
was requested for interaction terms.}
For historical saved models, information that was not recorded is returned as
\code{NA}. Refitting records the resolved choices and the training means.
}
\examples{
fit <- lmres(mpg ~ wt * hp, data = mtcars, centered = "wt",
             residual_centering = TRUE)
centering(fit)
centering(fit)$means["wt"]
}
