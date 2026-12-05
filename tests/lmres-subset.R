library(pequod)

assert_subset_fit <- function(actual, expected) {
    equal <- function(x, y) {
        stopifnot(isTRUE(all.equal(x, y, tolerance = 1e-10)))
    }
    equal(actual$regr.order, expected$regr.order)
    equal(actual$F_change, expected$F_change)
    for (name in intersect(c("StepI", "StepII", "Stepfin"), names(expected))) {
        fit <- actual[[name]]
        reference <- expected[[name]]
        equal(nobs(fit), nobs(reference))
        equal(df.residual(fit), df.residual(reference))
        equal(fit$rank, reference$rank)
        equal(rownames(fit$model), rownames(reference$model))
        equal(model.matrix(fit), model.matrix(reference))
        equal(model.response(model.frame(fit)),
              model.response(model.frame(reference)))
        equal(coef(fit), coef(reference))
        equal(vcov(fit), vcov(reference))
        equal(fitted(fit), fitted(reference))
        equal(residuals(fit), residuals(reference))
        equal(actual[[paste0("beta.", name)]],
              expected[[paste0("beta.", name)]])
    }
}

check_lmres_subset <- function() {
    old_options <- options(warn = 2)
    on.exit(options(old_options))

    selected <- mtcars[mtcars$am == 1, , drop = FALSE]
    formulas <- list(mpg ~ wt + hp + qsec, mpg ~ wt * hp,
                     mpg ~ wt * hp * qsec)
    for (formula in formulas) {
        variables <- all.vars(formula)[-1L]
        for (centered in list("none", variables)) {
            for (residual_centering in c(FALSE, TRUE)) {
                # 'am' is a data column, but is not in the model formula.
                actual <- lmres(formula, data = mtcars, subset = am == 1,
                                centered = centered,
                                residual_centering = residual_centering)
                expected <- lmres(formula, data = selected,
                                  centered = centered,
                                  residual_centering = residual_centering)
                assert_subset_fit(actual, expected)
                stopifnot(nobs(actual$Stepfin) == 13L,
                          identical(actual$call$subset, quote(am == 1)))

                # Independent lm reference, centering only the selected rows.
                reference_data <- selected
                if (!identical(centered, "none")) {
                    for (name in centered) {
                        reference_data[[name]] <- selected[[name]] -
                            mean(selected[[name]])
                    }
                }
                reference <- lm(formula, data = reference_data)
                for (name in variables) {
                    stopifnot(isTRUE(all.equal(actual$Stepfin$model[[name]],
                                              reference_data[[name]])))
                }
                stopifnot(isTRUE(all.equal(fitted(actual$Stepfin),
                                          fitted(reference), tolerance = 1e-10)))
                if (!residual_centering) {
                    stopifnot(isTRUE(all.equal(unname(coef(actual$Stepfin)),
                                              unname(coef(reference)),
                                              tolerance = 1e-10)))
                }
            }
        }
    }

    formula <- mpg ~ wt * hp
    all_rows <- lmres(formula, mtcars, FALSE, c("wt", "hp"))
    for (rows in list(NULL, TRUE, mtcars$am == 1, which(mtcars$am == 1),
                     -which(mtcars$am == 0), rev(which(mtcars$am == 1)),
                     c(which(mtcars$am == 1), 1L), rownames(selected))) {
        actual <- lmres(formula, mtcars, FALSE, c("wt", "hp"), subset = rows)
        expected_data <- if (is.null(rows)) mtcars else mtcars[rows, , drop = FALSE]
        expected <- lmres(formula, expected_data, FALSE, c("wt", "hp"))
        assert_subset_fit(actual, expected)
        if (is.null(rows) || identical(rows, TRUE)) {
            assert_subset_fit(actual, all_rows)
        }
    }

    # Evaluate against original data, before mean centering, with data columns
    # taking precedence over same-named variables in the formula environment.
    wt <- rep(100, nrow(mtcars))
    cutoff <- 3
    expected <- lmres(formula, mtcars[mtcars$wt < cutoff, ],
                      centered = c("wt", "hp"))
    actual <- lmres(formula, mtcars, subset = wt < cutoff,
                    centered = c("wt", "hp"))
    assert_subset_fit(actual, expected)

    # A formula object keeps its own environment, even if the caller has a
    # different selector. String formulas use the calling environment.
    saved_formula <- local({
        rows <- mtcars$am == 0
        mpg ~ wt * hp
    })
    rows <- mtcars$am == 1
    actual <- lmres(saved_formula, mtcars, subset = rows)
    expected <- lmres(formula, mtcars[mtcars$am == 0, ])
    assert_subset_fit(actual, expected)
    actual <- local({
        local_cutoff <- 3
        lmres("mpg ~ wt * hp", mtcars, subset = wt < local_cutoff,
              centered = c("wt", "hp"))
    })
    expected <- lmres(formula, mtcars[mtcars$wt < 3, ], centered = c("wt", "hp"))
    assert_subset_fit(actual, expected)

    # Keep the existing missing-value behavior after selecting rows, including
    # NA entries in a selector and missing values in the response/predictors.
    incomplete <- mtcars
    incomplete$mpg[2] <- NA_real_
    incomplete$hp[18] <- NA_real_
    rows <- incomplete$am == 1
    rows[1] <- NA
    for (centered in list("none", c("wt", "hp", "qsec"))) {
        for (residual_centering in c(FALSE, TRUE)) {
            actual <- lmres(mpg ~ wt * hp * qsec, incomplete, subset = rows,
                            centered = centered,
                            residual_centering = residual_centering)
            expected <- lmres(mpg ~ wt * hp * qsec, incomplete[rows, , drop = FALSE],
                              centered = centered,
                              residual_centering = residual_centering)
            assert_subset_fit(actual, expected)
        }
    }

    for (rows in list(FALSE, integer(0), logical(0), rep(FALSE, nrow(mtcars)))) {
        error <- tryCatch(lmres(formula, mtcars, subset = rows), error = identity)
        stopifnot(inherits(error, "error"),
                  grepl("'subset' selects no observations", conditionMessage(error),
                        fixed = TRUE))
    }
    for (rows in list(c(-1L, 2L), list(1L, 2L))) {
        error <- tryCatch(lmres(formula, mtcars, subset = rows), error = identity)
        stopifnot(inherits(error, "error"))
    }
    error <- tryCatch(lmres(formula, mtcars, subset = missing_selector),
                      error = identity)
    stopifnot(inherits(error, "error"),
              grepl("missing_selector", conditionMessage(error), fixed = TRUE))
}

check_lmres_subset()
