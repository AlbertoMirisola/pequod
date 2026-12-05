library(pequod)

near <- function(x, expected) {
    stopifnot(isTRUE(all.equal(x, expected, tolerance = 1e-8)))
}

d <- transform(mtcars, y = mpg, x = wt, z = hp / 100, v = qsec / 10,
               u = drat, q = 1 + am)
rows <- c(15:2, 19:32)
d$y[3] <- d$z[4] <- d$q[5] <- d$u[6] <- NA_real_
d$q[9] <- 0
selected <- d[rows, ]
missing_rows <- !complete.cases(selected[c("y", "x", "z", "v", "u", "q")])
usable <- !is.na(selected$q) & selected$q > 0
mu <- weighted.mean(selected$x[usable], selected$q[usable])
ref_data <- transform(selected, x = x - mu)
# u only occurs in an interaction. Mark its missing row in the response so
# the independent lower-order lm fits use the same sample as the full fit.
ref_data$y[missing_rows] <- NA_real_

for (three in c(FALSE, TRUE)) {
    f <- if (three) y ~ x * z * v + z:u else y ~ x * z + z:u
    for (action in list(na.omit, na.exclude)) {
        for (residual in c(FALSE, TRUE)) {
            fit <- lmres(f, d, centered = "x", residual_centering = residual,
                         subset = rows, weights = q, na.action = action)
            near(unname(centering(fit)$means), mu)
            stages <- c(list(fit), fit[c("StepI", if (three) "StepII", "Stepfin")])
            for (stage in stages) {
                ref <- lm(formula(stage), ref_data, weights = q, na.action = action)
                stopifnot(identical(na.action(stage), na.action(ref)),
                          identical(rownames(model.frame(stage)), rownames(model.frame(ref))),
                          nobs(stage) == nobs(ref))
                near(weights(stage), weights(ref))
                near(residuals(stage), residuals(ref))
                near(fitted(stage), fitted(ref))
                near(predict(stage), predict(ref))
                near(predict(stage, se.fit = TRUE, interval = "confidence"),
                     predict(ref, se.fit = TRUE, interval = "confidence"))
            }
            if (identical(action, na.exclude)) {
                stopifnot(identical(names(residuals(fit)), rownames(selected)),
                          identical(unname(is.na(predict(fit))), missing_rows))
            }
            # Explicit new observations have their own order and missingness,
            # independent of omissions in the training data.
            grid <- selected[c(5, 1, 7), ]
            grid$z[2] <- NA_real_
            ref_grid <- transform(grid, x = x - mu)
            near(predict(fit, grid), predict(ref, ref_grid))
        }
    }
}

# Defaults and explicit overrides follow lm(), including a user who wants
# missing values to abort an analysis. Missing rows outside subset are safe.
local({
    old <- options(na.action = "na.exclude")
    on.exit(options(old))
    f <- y ~ x * z
    implicit <- lmres(f, d, subset = rows, weights = q)
    ref <- lm(f, d, subset = rows, weights = q)
    near(predict(implicit), predict(ref))
    stopifnot(identical(na.action(implicit), na.action(ref)))
    fail <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
    stopifnot(fail(lmres(f, d, subset = rows, weights = q, na.action = na.fail)))
    options(na.action = "na.fail")
    stopifnot(fail(lmres(f, d, subset = rows, weights = q)))
    override <- lmres(f, d, subset = rows, weights = q, na.action = "na.omit")
    near(residuals(override), residuals(lm(f, d, subset = rows, weights = q,
                                           na.action = "na.omit")))
    clean <- lmres(f, d, subset = rows[!missing_rows], weights = q)
    stopifnot(is.null(na.action(clean)))

    excluded <- lmres(f, d, centered = "x", residual_centering = TRUE,
                      subset = rows, weights = q, na.action = na.exclude)
    omitted <- update(excluded, na.action = na.omit)
    near(predict(update(excluded)), predict(excluded))
    for (field in c("coefficients", "residuals", "R_squared")) {
        near(summary(excluded)[[field]], summary(omitted)[[field]])
    }
    near(excluded$beta.Stepfin, omitted$beta.Stepfin)
    near(simpleSlope(excluded, "x", "z")$simple_slope,
         simpleSlope(omitted, "x", "z")$simple_slope)

    options(na.action = "na.omit")
    complete <- rows[!missing_rows]
    with_na <- c(complete, 4L)  # z is missing in row 4
    for (policy in list(NULL, na.pass)) {
        near(coef(lmres(f, d, subset = complete, na.action = policy)),
             coef(lm(f, d, subset = complete, na.action = policy)))
        stopifnot(fail(lm(f, d, subset = with_na, na.action = policy)),
                  fail(lmres(f, d, subset = with_na, na.action = policy)))
    }
})

# A custom action can select rows without attaching numeric omission indices.
# Keep the original-scale predictors in the order received by the fit.
reverse_complete <- function(frame) {
    frame[rev(which(complete.cases(frame))), , drop = FALSE]
}
custom <- lmres(y ~ x * z, d, weights = q, na.action = reverse_complete)
ref <- lm(y ~ x * z, d, weights = q, na.action = reverse_complete)
near(fitted(custom), fitted(ref))
stopifnot(identical(rownames(custom$recipe$predictor_data), rownames(model.frame(ref))))
