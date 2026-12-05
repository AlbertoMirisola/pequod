library(pequod)

check_centering <- function(data, centered, residual_centering = FALSE) {
    formula <- y ~ x * x2 + x.extra + xXextra
    expected_data <- data
    if (!identical(centered, "none")) {
        for (name in centered) {
            expected_data[[name]] <- data[[name]] - mean(data[[name]], na.rm = TRUE)
        }
    }
    reference <- lm(formula, data = expected_data, na.action = na.omit)
    fit <- lmres(formula, data = data, centered = centered,
                 residual_centering = residual_centering)

    # Fitted values alone cannot detect an incorrect choice of centering:
    # compare all original predictors as well, including unselected ones.
    for (name in c("x", "x2", "x.extra", "xXextra")) {
        stopifnot(isTRUE(all.equal(fit$Stepfin$model[[name]],
                                  reference$model[[name]], tolerance = 1e-12)))
    }
    stopifnot(isTRUE(all.equal(fitted(fit$Stepfin), fitted(reference),
                              tolerance = 1e-12)))
    if (!residual_centering) {
        stopifnot(isTRUE(all.equal(unname(coef(fit$Stepfin)),
                                  unname(coef(reference)), tolerance = 1e-12)))
    }
}

check_centered_names <- function() {
    old_options <- options(warn = 2)
    on.exit(options(old_options))
    warning_option <- getOption("warn")
    data <- data.frame(y = mtcars$mpg, x2 = mtcars$hp,
                       xXextra = mtcars$disp, x.extra = mtcars$qsec,
                       x = mtcars$wt)
    orders <- list(names(data), rev(names(data)))
    requests <- list("x", "x2", "x.extra", c("x", "x2", "x.extra"), "none")
    for (order in orders) {
        for (centered in requests) {
            for (residual_centering in c(FALSE, TRUE)) {
                check_centering(data[, order], centered, residual_centering)
                stopifnot(identical(getOption("warn"), warning_option))
            }
        }
    }

    # Preserve the existing mean calculation and omission of incomplete rows.
    incomplete <- data
    incomplete$x[1] <- NA_real_
    check_centering(incomplete, c("x", "x.extra"))
    stopifnot(identical(getOption("warn"), warning_option))

    # A prefix or a regex-like request must not select a different column.
    for (requested in list("x.ex", "x.", "", NA_character_,
                           c("x", "missing_one", "missing_two"))) {
        error <- tryCatch({
            lmres(y ~ x * x2 + x.extra + xXextra, data = data,
                  centered = requested)
            NULL
        }, error = identity)
        stopifnot(inherits(error, "error"),
                  grepl("Variables in 'centered' not found in 'data':",
                        conditionMessage(error), fixed = TRUE),
                  identical(getOption("warn"), warning_option))
        absent <- requested[is.na(match(requested, names(data)))]
        for (name in absent[!is.na(absent)]) {
            stopifnot(grepl(encodeString(name, quote = "\""),
                            conditionMessage(error), fixed = TRUE))
        }
    }
}

check_centered_names()
