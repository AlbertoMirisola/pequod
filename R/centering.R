# Return resolved information, including when the arguments to lmres() were
# expressions or variables that no longer exist in the caller's environment.
centering <- function(object) {
    if (!inherits(object, c("lmres", "lmres_stage"))) {
        stop("centering() requires a model fitted by lmres().", call. = FALSE)
    }
    recipe <- object[["recipe"]]
    if (!is.null(recipe)) {
        means <- recipe$means
        return(list(mean_centered = as.character(names(means)), means = means,
                    residual_centering = recipe$residual))
    }

    # Historical fits did not save resolved means. Do not evaluate a saved
    # call: its variables might now have different values.
    residual <- object[["residual_centering"]]
    if (is.null(residual)) {
        arg <- object$call[["residual_centering"]]
        residual <- if (is.null(arg)) FALSE else if (is.logical(arg)) arg else NA
    }
    list(mean_centered = NA_character_, means = NA_real_,
         residual_centering = residual)
}

print_centering <- function(info) {
    vars <- info$mean_centered
    cat("Mean-centered predictors: ",
        if (anyNA(vars)) "not recorded" else if (length(vars)) paste(vars, collapse = ", ") else "none",
        "\nResidual-centered interactions: ",
        if (is.na(info$residual_centering)) "not recorded" else if (info$residual_centering) "yes" else "no",
        "\n", sep = "")
}

# Earlier lmres objects stored their final fit only in Stepfin.
coef.lmres <- function(object, ...) {
    if (inherits(object, "lm")) return(NextMethod("coef"))
    coef(object$Stepfin, ...)
}

vcov.lmres <- function(object, ...) {
    if (inherits(object, "lm")) return(NextMethod("vcov"))
    vcov(object$Stepfin, ...)
}
