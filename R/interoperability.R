# The existing pequod summary includes a standardized coefficient column.
# Use the ordinary lm summary of the actual fitted basis for broom tables.
tidy.lmres <- function(x, ...) {
    final <- x$Stepfin
    class(final) <- "lm"
    broom::tidy(final, ...)
}

glance.lmres <- function(x, ...) {
    final <- x$Stepfin
    class(final) <- "lm"
    broom::glance(final, ...)
}

# Grid settings supplied by emmeans are on the input scale. Its contrasts
# must use exactly the design that predict() uses at those settings.
recover_data.lmres <- function(object, data = NULL, ...) {
    recipe <- object[["recipe"]]
    if (is.null(recipe)) stop("Please refit this saved model with lmres().", call. = FALSE)
    if (is.null(data)) data <- recipe$predictor_data
    emmeans::recover_data(object$call, stats::delete.response(stats::terms(object)),
                          na.action = NULL, data = data, pwts = stats::weights(object), ...)
}

emm_basis.lmres <- function(object, trms, xlev, grid, ...) {
    X <- model.matrix(object, data = grid)
    b <- coef(object)
    nbasis <- if (anyNA(b)) estimability::nonest.basis(object$qr) else estimability::all.estble
    list(X = X, bhat = as.numeric(b), nbasis = nbasis,
         V = emmeans::.my.vcov(object, ...),
         dffun = function(k, dfargs) dfargs$df,
         dfargs = list(df = stats::df.residual(object)), misc = list(),
         model.matrix = emmeans::.cmpMM(object$qr, assign = object$assign))
}

recover_data.lmres_stage <- recover_data.lmres
emm_basis.lmres_stage <- emm_basis.lmres
