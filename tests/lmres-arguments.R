library(pequod)

expect_error_naming <- function(expr, arguments = character()) {
    error <- tryCatch(expr, error = identity)
    stopifnot(inherits(error, "error"))
    for (name in arguments) {
        stopifnot(grepl(name, conditionMessage(error), fixed = TRUE))
    }
}

f <- mpg ~ wt * hp
expect_error_naming(lmres(f, mtcars, offset = 0.1 * hp), "offset")
expect_error_naming(lmres(f, mtcars, offset = NULL), "offset")
expect_error_naming(lmres(f, mtcars, centred = "wt"), "centred")
expect_error_naming(lmres(mpg ~ wt * hp + offset(hp), mtcars), "offset")

# Forwarded, named and positional extras must be rejected before evaluation.
forward <- function(...) lmres(f, mtcars, ...)
forced <- FALSE
extra_value <- function() {
    forced <<- TRUE
    1
}
expect_error_naming(forward(contrasts = extra_value(), offset = extra_value()),
                    c("contrasts", "offset"))
expect_error_naming(lmres(f, mtcars, FALSE, "none", NULL, NULL, na.omit, extra_value()),
                    "unnamed #1")
expect_error_naming(lmres(f, mtcars, FALSE, "none", NULL, NULL, na.omit,
                          offset = extra_value(), extra_value()), c("offset", "unnamed #2"))
stopifnot(!forced)

# Compare the accepted arguments with the corresponding weighted regressions,
# including the fitted parameterization after mean and/or residual centering.
for (center in c("none", "wt")) {
    for (residual in c(FALSE, TRUE)) {
        fit <- lmres(f, mtcars, centered = center, residual_centering = residual,
                     subset = cyl != 8, weights = 1 + am)
        sample <- subset(mtcars, cyl != 8)
        if (center == "wt") {
            sample$wt <- sample$wt - weighted.mean(sample$wt, 1 + sample$am)
        }
        sample$product <- with(sample, wt * hp)
        if (residual) {
            sample$product <- resid(lm(product ~ wt + hp, sample, weights = 1 + am))
        }
        ref <- lm(mpg ~ wt + hp + product, sample, weights = 1 + am)
        stopifnot(identical(rownames(model.frame(fit)), rownames(model.frame(ref))),
                  isTRUE(all.equal(unname(coef(fit)), unname(coef(ref)))),
                  isTRUE(all.equal(fitted(fit), fitted(ref))))
    }
}
